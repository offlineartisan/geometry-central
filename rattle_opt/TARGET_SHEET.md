# Target Sheet: `nmwsharp/geometry-central`

## Integration & Policy Rules
- **Repository:** `nmwsharp/geometry-central`
- **Default / PR base branch:** `master`
- **Root license:** `MIT` (`LICENSE`, Copyright (c) 2017-2019 Nicholas Sharp and the geometry-central contributors)
- **Target file license:** No separate header; covered by root `MIT` license (`src/surface/quadric_error_simplification.cpp`, `include/geometrycentral/surface/quadric_error_simplification.h`).
- **CLA / DCO:** None detected; no `CONTRIBUTING.md`, `AGENTS.md`, or `CLAUDE.md` present.
- **AI policy:** None stated in repository files or PR templates (no `.github/PULL_REQUEST_TEMPLATE*`).
- **Formatter:** `.clang-format` (Google-like, `ColumnLimit: 120`, `IndentWidth: 2`, `PointerAlignment: Left`, `Standard: Cpp11`, `UseTab: Never`).
- **CI workflows:** `.github/workflows/{linux,macOS,windows}.yml`. Linux CI configures `cd test && mkdir build && cd build && cmake -DCMAKE_BUILD_TYPE=Debug .. && make && ./bin/geometry-central-test`.
- **Open PRs checked:** Recent open PRs (#283-#262) do not touch `src/surface/quadric_error_simplification.cpp` or `include/geometrycentral/surface/quadric_error_simplification.h`.

## Target & Callers
- **Target file:** `src/surface/quadric_error_simplification.cpp` (lines 20-23)
- **Target symbols:**
  - `geometrycentral::surface::Quadric::cost(const Eigen::Vector3d& v)`
  - `geometrycentral::surface::Quadric::optimalPoint()`
- **Shipped callers:** `quadricErrorSimplify(ManifoldSurfaceMesh&, VertexPositionGeometry&, double, MutationManager&)` in `src/surface/quadric_error_simplification.cpp` (lines 70-71, 92, 96, 105-106).
- **ABI / header:** `include/geometrycentral/surface/quadric_error_simplification.h` left completely untouched (keeps `protected` `Eigen::Matrix3d A; Eigen::Vector3d b; double c;`).

## Execution Targets & Build Configurations
- **Standard:** C++11 library (`target_compile_features(geometry-central PUBLIC cxx_std_11)`), C++14 test executable (`test/CMakeLists.txt`).
- **Default Release flags:** `-O3 -march=native -DNDEBUG` (GCC 16.2.1 on AMD Ryzen 9 7900X3D, x86-64 Linux).
- **Debug / Sanitizer:** `-g3` and `-fsanitize=address,undefined` test build.
- **Dependencies:** Eigen 3.3+ (auto-downloaded by CMake into `test/build`), `deps/happly` submodule, `deps/nanoflann`, `deps/nanort`.

## Numerical Contract
- **Regime C:** Exact algebraic equivalence over `ℚ` for:
  - Symmetric 6-entry quadratic cost ≡ full 3×3 `v^T A v + 2 b^T v + c`.
  - Symmetric 3×3 matrix-adjugate identity `A * adj(A) = det(A) * I` (all 9 entries).
  - Cleared-denominator Cramer solution `A * (adj(A) * (-b)) = det(A) * (-b)`.
  - Garland-Heckbert optimality `Q(v) = Q(x) + (v - x)^T A (v - x)` whenever `A x = -b`.
- **Regime B (Rattle kernels):** `geometry_central_opt` AVX2 `f64x4` kernels match `geometry_central_base` scalar kernels bit-for-bit (`0 ULP`, canonicalized IEEE-754 binary64).
- **Native fallback policy:** Closed-form symmetric 3×3 cofactor/Cramer path runs only when `A` is symmetric (`A(0,1)==A(1,0) && A(0,2)==A(2,0) && A(1,2)==A(2,1)`), entry scale `s = max |A_ij|` lies in safe overflow/underflow range `(1e-90, 1e90)`, `|det| > kCondTol * s^3` (prevents ill-conditioned / rank-1 / rank-2 degradation), and the computed `(x, y, z)` are finite. Otherwise falls back to Eigen `A.colPivHouseholderQr().solve(b)`.

## Verification Coverage
- **Host native (x86-64 Linux, AMD Ryzen 9 7900X3D, GCC 16.2.1):** Full 201+ unit test suite (Release + Debug/ASan+UBSan), new Quadric parity/edge/singular/mesh-simplification tests, planted-bug checks, `-fstack-usage` check, `clang-format` check, pinned CPU-0 interleaved benchmark (`taskset -c 0`, >=20 rounds after warmup).
- **Rattle (`rattle_opt/`):** `bazel test //base/... //opt/...` + `bazel build //:geometry_central_bridge //:libgeometry_central_rattle.so` (`#![total]`, `proved = True`, 0 axioms, 0 `unsafe`, 0 `dsp_core` duplicates).
- **Not tested:** ARM64, macOS, Windows/MSVC.
