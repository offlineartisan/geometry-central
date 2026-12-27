// SPDX-License-Identifier: MIT
// Direct C++ FFI parity & benchmark harness comparing live libgeometry_central_rattle.so
// (`base` scalar vs `opt` AVX2 f64x4) against geometry-central's Quadric class.

#include "geometry_central_rattle.h"
#include "geometrycentral/surface/quadric_error_simplification.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <iostream>
#include <vector>

using namespace geometrycentral::surface;

static uint64_t splitmix64(uint64_t& x) {
  uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

static double rand_unit(uint64_t& state) {
  return (splitmix64(state) >> 11) * (1.0 / 9007199254740992.0) * 2.0 - 1.0;
}

static bool bits_equal(double a, double b) {
  if (std::isnan(a) && std::isnan(b)) return true;
  uint64_t ua, ub;
  std::memcpy(&ua, &a, sizeof(ua));
  std::memcpy(&ub, &b, sizeof(ub));
  return ua == ub;
}

int main() {
  const std::vector<size_t> sizes = {0, 1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 1023, 4096, 20000};
  uint64_t rng = 0xcafebabedeadbeefULL;
  int failures = 0;

  for (size_t n : sizes) {
    std::vector<double> a00(n), a01(n), a02(n), a11(n), a12(n), a22(n);
    std::vector<double> bx(n), by(n), bz(n), c(n), vx(n), vy(n), vz(n);
    for (size_t i = 0; i < n; ++i) {
      if (i % 17 == 0) {
        // Rank-1 singular planar quadric
        double nx = rand_unit(rng), ny = rand_unit(rng), nz = rand_unit(rng);
        double norm = std::sqrt(nx * nx + ny * ny + nz * nz);
        nx /= norm; ny /= norm; nz /= norm;
        a00[i] = nx * nx; a01[i] = nx * ny; a02[i] = nx * nz;
        a11[i] = ny * ny; a12[i] = ny * nz; a22[i] = nz * nz;
      } else {
        // Well-conditioned SPD quadric
        double d0 = 1.0 + std::abs(rand_unit(rng)) * 5.0;
        double d1 = 1.0 + std::abs(rand_unit(rng)) * 5.0;
        double d2 = 1.0 + std::abs(rand_unit(rng)) * 5.0;
        a00[i] = d0; a11[i] = d1; a22[i] = d2;
        a01[i] = rand_unit(rng) * 0.3;
        a02[i] = rand_unit(rng) * 0.3;
        a12[i] = rand_unit(rng) * 0.3;
      }
      bx[i] = rand_unit(rng) * 10.0;
      by[i] = rand_unit(rng) * 10.0;
      bz[i] = rand_unit(rng) * 10.0;
      c[i] = rand_unit(rng) * 50.0;
      vx[i] = rand_unit(rng) * 3.0;
      vy[i] = rand_unit(rng) * 3.0;
      vz[i] = rand_unit(rng) * 3.0;
    }

    std::vector<double> ox_b(n), oy_b(n), oz_b(n), od_b(n), oc_b(n);
    std::vector<double> ox_o(n), oy_o(n), oz_o(n), od_o(n), oc_o(n);

    int rc1 = gc_rattle_quadric_cramer_sym3_base(
        a00.data(), n, a01.data(), n, a02.data(), n,
        a11.data(), n, a12.data(), n, a22.data(), n,
        bx.data(), n, by.data(), n, bz.data(), n,
        ox_b.data(), n, oy_b.data(), n, oz_b.data(), n, od_b.data(), n);
    int rc2 = gc_rattle_quadric_cramer_sym3_opt(
        a00.data(), n, a01.data(), n, a02.data(), n,
        a11.data(), n, a12.data(), n, a22.data(), n,
        bx.data(), n, by.data(), n, bz.data(), n,
        ox_o.data(), n, oy_o.data(), n, oz_o.data(), n, od_o.data(), n);
    int rc3 = gc_rattle_quadric_cost_base(
        a00.data(), n, a01.data(), n, a02.data(), n,
        a11.data(), n, a12.data(), n, a22.data(), n,
        bx.data(), n, by.data(), n, bz.data(), n, c.data(), n,
        vx.data(), n, vy.data(), n, vz.data(), n, oc_b.data(), n);
    int rc4 = gc_rattle_quadric_cost_opt(
        a00.data(), n, a01.data(), n, a02.data(), n,
        a11.data(), n, a12.data(), n, a22.data(), n,
        bx.data(), n, by.data(), n, bz.data(), n, c.data(), n,
        vx.data(), n, vy.data(), n, vz.data(), n, oc_o.data(), n);

    if (rc1 || rc2 || rc3 || rc4) {
      std::cerr << "FAIL: non-zero rc for n=" << n << "\n";
      return 1;
    }

    double max_qr_err = 0.0;
    double max_cost_err = 0.0;
    for (size_t i = 0; i < n; ++i) {
      if (!bits_equal(ox_b[i], ox_o[i]) || !bits_equal(oy_b[i], oy_o[i]) ||
          !bits_equal(oz_b[i], oz_o[i]) || !bits_equal(od_b[i], od_o[i]) ||
          !bits_equal(oc_b[i], oc_o[i])) {
        std::cerr << "FAIL: base vs opt bit mismatch at n=" << n << " i=" << i << "\n";
        ++failures;
      }
      Eigen::Matrix3d A;
      A << a00[i], a01[i], a02[i], a01[i], a11[i], a12[i], a02[i], a12[i], a22[i];
      Eigen::Vector3d b(bx[i], by[i], bz[i]);
      Eigen::Vector3d v(vx[i], vy[i], vz[i]);
      Quadric q(A, b, c[i]);
      double ref_cost = q.cost(v);
      max_cost_err = std::max(max_cost_err, std::abs(oc_o[i] - ref_cost));
      if (i % 17 != 0) {
        Eigen::Vector3d ref_opt = q.optimalPoint();
        Eigen::Vector3d got(ox_o[i], oy_o[i], oz_o[i]);
        max_qr_err = std::max(max_qr_err, (got - ref_opt).norm() / std::max(1.0, ref_opt.norm()));
      }
    }
    if (n == 20000) {
      std::cout << "PARITY n=" << n << " base==opt: 0 ULP (exact bit equality)\n";
      std::cout << "  max_rel_err(cramer_opt vs Eigen QR) = " << max_qr_err << "\n";
      std::cout << "  max_abs_err(cost_opt vs Eigen)      = " << max_cost_err << "\n";
      if (max_qr_err > 1e-12 || max_cost_err > 1e-11) ++failures;

      // Batch benchmark: base vs opt on 20,000 quadrics
      std::vector<double> t_cb, t_co, t_xb, t_xo;
      for (int r = -3; r < 25; ++r) {
        auto t0 = std::chrono::steady_clock::now();
        gc_rattle_quadric_cramer_sym3_base(
            a00.data(), n, a01.data(), n, a02.data(), n,
            a11.data(), n, a12.data(), n, a22.data(), n,
            bx.data(), n, by.data(), n, bz.data(), n,
            ox_b.data(), n, oy_b.data(), n, oz_b.data(), n, od_b.data(), n);
        auto t1 = std::chrono::steady_clock::now();
        gc_rattle_quadric_cramer_sym3_opt(
            a00.data(), n, a01.data(), n, a02.data(), n,
            a11.data(), n, a12.data(), n, a22.data(), n,
            bx.data(), n, by.data(), n, bz.data(), n,
            ox_o.data(), n, oy_o.data(), n, oz_o.data(), n, od_o.data(), n);
        auto t2 = std::chrono::steady_clock::now();
        gc_rattle_quadric_cost_base(
            a00.data(), n, a01.data(), n, a02.data(), n,
            a11.data(), n, a12.data(), n, a22.data(), n,
            bx.data(), n, by.data(), n, bz.data(), n, c.data(), n,
            vx.data(), n, vy.data(), n, vz.data(), n, oc_b.data(), n);
        auto t3 = std::chrono::steady_clock::now();
        gc_rattle_quadric_cost_opt(
            a00.data(), n, a01.data(), n, a02.data(), n,
            a11.data(), n, a12.data(), n, a22.data(), n,
            bx.data(), n, by.data(), n, bz.data(), n, c.data(), n,
            vx.data(), n, vy.data(), n, vz.data(), n, oc_o.data(), n);
        auto t4 = std::chrono::steady_clock::now();
        if (r >= 0) {
          t_cb.push_back(std::chrono::duration<double, std::nano>(t1 - t0).count() / double(n));
          t_co.push_back(std::chrono::duration<double, std::nano>(t2 - t1).count() / double(n));
          t_xb.push_back(std::chrono::duration<double, std::nano>(t3 - t2).count() / double(n));
          t_xo.push_back(std::chrono::duration<double, std::nano>(t4 - t3).count() / double(n));
        }
      }
      std::sort(t_cb.begin(), t_cb.end());
      std::sort(t_co.begin(), t_co.end());
      std::sort(t_xb.begin(), t_xb.end());
      std::sort(t_xo.begin(), t_xo.end());
      std::cout << "RATTLE_CRAMER_BASE_NS=" << t_cb[t_cb.size() / 2] << "\n";
      std::cout << "RATTLE_CRAMER_OPT_NS=" << t_co[t_co.size() / 2] << "\n";
      std::cout << "RATTLE_COST_BASE_NS=" << t_xb[t_xb.size() / 2] << "\n";
      std::cout << "RATTLE_COST_OPT_NS=" << t_xo[t_xo.size() / 2] << "\n";
    }
  }
  // Check length-mismatch error return
  double d = 0.0;
  if (gc_rattle_quadric_cost_opt(&d, 1, &d, 0, &d, 1, &d, 1, &d, 1, &d, 1, &d, 1, &d, 1, &d, 1, &d, 1, &d, 1, &d, 1, &d, 1, &d, 1) != -1) {
    ++failures;
  }
  if (failures == 0) std::cout << "ALL_FFI_PARITY_PASSED\n";
  return failures == 0 ? 0 : 1;
}
