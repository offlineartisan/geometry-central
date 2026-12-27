#include "geometrycentral/surface/quadric_error_simplification.h"
#include "geometrycentral/surface/manifold_surface_mesh.h"
#include "geometrycentral/surface/vertex_position_geometry.h"
#include "geometrycentral/surface/meshio.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <vector>

using namespace geometrycentral;
using namespace geometrycentral::surface;

struct GoldenRow {
  double x, y, z, cost;
};

static uint64_t fnv1a_bytes(const void* data, size_t n, uint64_t h = 14695981039346656037ULL) {
  const uint8_t* p = static_cast<const uint8_t*>(data);
  for (size_t i = 0; i < n; ++i) {
    h ^= p[i];
    h *= 1099511628211ULL;
  }
  return h;
}

static uint64_t splitmix64(uint64_t& x) {
  uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

static double rand_unit(uint64_t& state) {
  return (splitmix64(state) >> 11) * (1.0 / 9007199254740992.0) * 2.0 - 1.0;
}

static Eigen::Vector3d rand_unit_vec(uint64_t& state) {
  Eigen::Vector3d n(rand_unit(state), rand_unit(state), rand_unit(state));
  double norm = n.norm();
  return norm > 1e-12 ? (n / norm).eval() : Eigen::Vector3d(1, 0, 0);
}

int main(int argc, char** argv) {
  std::string label = argc > 1 ? argv[1] : "arm";
  std::string assetDir = argc > 2 ? argv[2] : "test/assets";
  std::string outDigest = argc > 3 ? argv[3] : "";
  int rounds = argc > 4 ? std::atoi(argv[4]) : 25;

  // 1. Synthetic realistic quadrics (sum of 6-10 face planes per edge quadric)
  constexpr size_t N = 20000;
  std::vector<Quadric> qs;
  qs.reserve(N);
  std::vector<Eigen::Vector3d> pts;
  pts.reserve(N);
  uint64_t rng = 0x123456789abcdef0ULL;
  for (size_t i = 0; i < N; ++i) {
    Quadric q;
    Eigen::Vector3d center(rand_unit(rng) * 10.0, rand_unit(rng) * 10.0, rand_unit(rng) * 10.0);
    int kPlanes = 6 + static_cast<int>(splitmix64(rng) % 5);
    for (int p = 0; p < kPlanes; ++p) {
      Eigen::Vector3d n = rand_unit_vec(rng);
      Eigen::Vector3d pt = center + Eigen::Vector3d(rand_unit(rng), rand_unit(rng), rand_unit(rng)) * 0.1;
      double d = -n.dot(pt);
      q += Quadric(n * n.transpose(), d * n, d * d);
    }
    qs.push_back(q);
    pts.push_back(center);
  }

  // 2. Micro-benchmark optimalPoint() + cost()
  std::vector<double> opt_ns;
  std::vector<double> cost_ns;
  volatile double sink = 0.0;
  for (int r = -3; r < rounds; ++r) {
    double acc = 0.0;
    auto t0 = std::chrono::steady_clock::now();
    for (size_t i = 0; i < N; ++i) {
      Eigen::Vector3d p = qs[i].optimalPoint();
      acc += p.x() + p.y() + p.z();
    }
    auto t1 = std::chrono::steady_clock::now();
    sink += acc;
    if (r >= 0) {
      opt_ns.push_back(std::chrono::duration<double, std::nano>(t1 - t0).count() / double(N));
    }
  }
  for (int r = -3; r < rounds; ++r) {
    double acc = 0.0;
    auto t0 = std::chrono::steady_clock::now();
    for (size_t i = 0; i < N; ++i) {
      acc += qs[i].cost(pts[i]);
    }
    auto t1 = std::chrono::steady_clock::now();
    sink += acc;
    if (r >= 0) {
      cost_ns.push_back(std::chrono::duration<double, std::nano>(t1 - t0).count() / double(N));
    }
  }
  std::sort(opt_ns.begin(), opt_ns.end());
  std::sort(cost_ns.begin(), cost_ns.end());

  // 3. Full mesh simplification benchmark on test/assets/spot.ply and lego.ply
  struct MeshBench {
    std::string name;
    double tol;
    int reps;
  };
  std::vector<MeshBench> meshes = {
      {"spot.ply", 1e-4, 5},
      {"lego.ply", 1e-3, 5},
      {"bob_small.ply", 1e-3, 10},
      {"sphere_small.ply", 1e-3, 10},
  };

  std::cout << "LABEL=" << label << "\n";
  std::cout << std::fixed << std::setprecision(2);
  std::cout << "OPTIMAL_POINT_NS_MEDIAN=" << opt_ns[opt_ns.size() / 2]
            << " P10=" << opt_ns[opt_ns.size() / 10]
            << " P90=" << opt_ns[(opt_ns.size() * 9) / 10] << "\n";
  std::cout << "COST_NS_MEDIAN=" << cost_ns[cost_ns.size() / 2]
            << " P10=" << cost_ns[cost_ns.size() / 10]
            << " P90=" << cost_ns[(cost_ns.size() * 9) / 10] << "\n";

  uint64_t digest = 14695981039346656037ULL;
  for (size_t i = 0; i < 1000; ++i) {
    Eigen::Vector3d p = qs[i].optimalPoint();
    double cv = qs[i].cost(p);
    double row[4] = {p.x(), p.y(), p.z(), cv};
    digest = fnv1a_bytes(row, sizeof(row), digest);
  }
  std::cout << "SYNTH_DIGEST=" << std::hex << digest << std::dec << "\n";

  for (const auto& mb : meshes) {
    std::string path = assetDir + "/" + mb.name;
    std::unique_ptr<ManifoldSurfaceMesh> baseMesh;
    std::unique_ptr<VertexPositionGeometry> baseGeo;
    std::tie(baseMesh, baseGeo) = readManifoldSurfaceMesh(path);
    size_t origV = baseMesh->nVertices();
    size_t origF = baseMesh->nFaces();

    std::vector<double> ms_samples;
    size_t finalV = 0, finalF = 0;
    uint64_t meshDigest = 14695981039346656037ULL;
    for (int r = -1; r < rounds; ++r) {
      std::unique_ptr<ManifoldSurfaceMesh> mesh = baseMesh->copy();
      std::unique_ptr<VertexPositionGeometry> geo = baseGeo->reinterpretTo(*mesh);
      auto t0 = std::chrono::steady_clock::now();
      quadricErrorSimplify(*mesh, *geo, mb.tol);
      auto t1 = std::chrono::steady_clock::now();
      double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
      if (r == 0) {
        finalV = mesh->nVertices();
        finalF = mesh->nFaces();
        for (Vertex v : mesh->vertices()) {
          Vector3 p = geo->inputVertexPositions[v];
          double xyz[3] = {p.x, p.y, p.z};
          meshDigest = fnv1a_bytes(xyz, sizeof(xyz), meshDigest);
        }
      }
      if (r >= 0) ms_samples.push_back(ms);
    }
    std::sort(ms_samples.begin(), ms_samples.end());
    std::cout << "MESH=" << mb.name << " ORIG_VF=" << origV << "/" << origF
              << " FINAL_VF=" << finalV << "/" << finalF
              << " MS_MEDIAN=" << std::setprecision(4) << ms_samples[ms_samples.size() / 2]
              << " MS_P10=" << ms_samples[ms_samples.size() / 10]
              << " MS_P90=" << ms_samples[(ms_samples.size() * 9) / 10]
              << " DIGEST=" << std::hex << meshDigest << std::dec << "\n";
  }
  return sink == 123456789.123 ? 1 : 0;
}
