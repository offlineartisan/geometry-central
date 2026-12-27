# Flow Ledger: `nmwsharp/geometry-central`

## Step 1: Repo Rules, Oracle & Baseline
- **Upstream:** `nmwsharp/geometry-central` (base branch: `master`)
- **License:** `MIT` (root `LICENSE`, no conflicting per-file headers)
- **CLA / DCO / AI policy:** None detected (no `CONTRIBUTING.md`, `AGENTS.md`, `CLAUDE.md`, or `.github/PULL_REQUEST_TEMPLATE*`)
- **Formatter:** `.clang-format` (`ColumnLimit: 120`, `IndentWidth: 2`, `Standard: Cpp11`, `PointerAlignment: Left`)
- **Open PRs checked:** #283–#262 do not touch `src/surface/quadric_error_simplification.cpp` or `include/geometrycentral/surface/quadric_error_simplification.h`
- **CPU / OS / Compiler:** AMD Ryzen 9 7900X3D, x86-64 Linux, GCC 16.2.1 (`-O3 -march=native -DNDEBUG` Release, C++11 lib / C++14 tests)
- **Baseline upstream tests:** `201/201 PASSED` in 364 ms (`./test/build/bin/geometry-central-test`)
- **GCC 16 warning note:** Unmodified upstream triggers `-Warray-bounds` inside `Eigen::ColPivHouseholderQR::_solve_impl` on `Eigen::Vector3d` (24 bytes); the warning remains on the rare QR fallback branch in `Quadric::optimalPoint()`.
- **Baseline pinned CPU-0 timings (`taskset -c 0`, 25 rounds after warmup):**
  - `Quadric::optimalPoint()` (20k quadrics): median `367.58 ns` (P10 `268.46`, P90 `377.28`), digest `5a4c5025efce1fd2`
  - `Quadric::cost()` (20k quadrics): median `2.76 ns` (P10 `2.65`, P90 `2.97`)
  - `spot.ply` (2930V/5856F → 1178V/2352F, `tol=1e-4`): median `15.2899 ms` (digest `d930fbdb86d4d419`)
  - `lego.ply` (1649V/3072F → 3V/1F, `tol=1e-3`): median `139.3409 ms` (digest `2141108216dff2b7`)
  - `bob_small.ply` (250V/500F → 194V/388F, `tol=1e-3`): median `0.2685 ms` (digest `38c2174483685e8a`)
  - `sphere_small.ply` (162V/320F → 162V/320F, `tol=1e-3`): median `0.0960 ms` (digest `7c4a1f0eece02b6`)

## Step 2 & 3: Proved Rattle Kernels (`rattle_opt/`)
- **Crates:** `//base:geometry_central_base`, `//opt:geometry_central_opt`, `//:geometry_central_bridge`, `//:libgeometry_central_rattle.so`
- **Flags:** `#![targets("x86_64-linux")]`, `#![total]`, `proved = True`, **0 axioms**, **0 `unsafe`**
- **`@rattle_dsp_proofs//dsp_core` reuse:** `dot3_fma64`, `dot3_fma_f64x4`, `dot3_q`, `add64`, `sub64`, `mul64`, `div64`, `load_f64x4`, `store_f64x4`, `clane_f64`, `lane_f64`, `Canon`, `SimdLanes64`
- **`dup_scan.py --min 2 --extra rattle_opt`:** **0** duplicates of `dsp_core`
- **Theorems proved over `ℚ` (0 axioms):**
  - `sym_quad_cost_eq_full_q`: 6-entry symmetric quadratic form equals full 3×3 `v^T A v + 2 b^T v + c`
  - `adj_mul_sym3_{00,01,02,10,11,12,20,21,22}_q`: `A * adj(A) = det(A) * I` (all 9 entries)
  - `cramer_sym3_solves_{0,1,2}_q`: `A * (adj(A) * (-b)) = det(A) * (-b)`
  - `sym_quad_stationary_q`: `Q(v) = Q(x) + (v - x)^T A (v - x)` whenever `A x = -b`
- **IEEE-754 binary64 kernels (Regime B, `base == opt` exact 0 ULP):**
  - `quadric_cost_sym_scalar` / `quadric_cost_batch_base` vs `quadric_cost_batch_opt` (`f64x4`)
  - `quadric_cramer_sym3_scalar` / `quadric_cramer_sym3_batch_base` vs `quadric_cramer_sym3_batch_opt` (`f64x4`)
- **Tests:** `//base:geometry_central_base_test` PASSED, `//opt:geometry_central_opt_test` PASSED
- **Rattle planted-bug check:** `sub64` → `add64` in `c00` inside `base/src/lib.rt` failed proof on all 4 clauses (`x, y, z, det`), exit `1`; restored to PASS in 0.15s.
- **Disassembly audit:** `154` `%ymm` AVX2 instructions; only `2` `ud2` instructions, located exclusively in `_overflow` and `_panic` stubs (`0` in hot loops).
- **Direct C++ FFI parity (`test_rattle_ffi.cpp`, `-ffp-contract=off`, `n=0..20000`):**
  - `base == opt`: exact bit equality (`0 ULP`)
  - `max_rel_err(cramer_opt vs Eigen QR)` = `1.5237e-15`
  - `max_abs_err(cost_opt vs Eigen)` = `5.68434e-14`
  - Rattle scalar base Cramer: `9.08 ns/solve` | Rattle AVX2 opt Cramer: `2.31 ns/solve`
  - Rattle scalar base cost: `5.75 ns/eval` | Rattle AVX2 opt cost: `2.25 ns/eval`

## Step 4: Native C++ Backport (`perf/closed-form-quadric`)
- **Decision on `Quadric::cost`:** Kept unmodified upstream 1-liner after benchmarking showed the manual expanded form slightly regressed (`2.53 ns` → `2.84 ns`).
- **Final patch:** `src/surface/quadric_error_simplification.cpp` (`Quadric::optimalPoint()` only) + `test/src/surface_misc_test.cpp` (`QuadricSuite`, 3 new tests). Header `include/geometrycentral/surface/quadric_error_simplification.h` untouched.
- **Fallback guard:** Uses symmetric 3×3 cofactor/adjugate solve only when `A` is symmetric (`A(0,1)==A(1,0) && A(0,2)==A(2,0) && A(1,2)==A(2,1)`), `scale = max |A_ij| ∈ (1e-90, 1e90)`, `|det| > 1e-8 * scale^3`, and result `(rx, ry, rz)` is finite; otherwise calls Eigen `A.colPivHouseholderQr().solve(b)`.
- **Final pinned CPU-0 comparison (`taskset -c 0`, GCC 16.2.1 `-O3 -march=native -DNDEBUG`, 25 rounds):**

| Workload | Upstream | Patched | Speedup | Notes |
|---|---|---|---|---|
| `Quadric::optimalPoint()` (20k) | `367.58 ns` | `6.40 ns` | **57.4x** | P10/P90: 268/377 → 5.86/7.20 ns |
| `Quadric::cost()` (20k) | `2.76 ns` | `2.50 ns` | 1.10x | Untouched (within noise) |
| `spot.ply` (`tol=1e-4`) | `15.29 ms` | `4.65 ms` | **3.29x** | 1178V/2352F → 1177V/2350F |
| `bob_small.ply` (`tol=1e-3`) | `0.2685 ms` | `0.0643 ms` | **4.18x** | 194V/388F → 194V/388F |
| `sphere_small.ply` (`tol=1e-3`) | `0.0960 ms` | `0.0221 ms` | **4.34x** | 162V/320F → 162V/320F |
| `lego.ply` (`tol=1e-3`) | `139.34 ms` | `132.52 ms` | **1.05x** | 3V/1F → 3V/1F (identical digest `2141108216dff2b7`) |

- **Accuracy & ASan+UBSan (`-O2 -fsanitize=address,undefined` on patched TU):**
  - 20,000 synthetic quadrics: `max_rel_vs_qr = 3.09567e-14`, `max_norm_residual = 2.59893e-15`
  - Diagonal sweep `eps ∈ {1e-2, 1e-4, 1e-6, 1e-7, 1e-8, 1e-9, 1e-12, 0.0}`: `rel_err = 0`, `finite = 1`
  - `ASAN_UBSAN_CLEAN`
- **Unit tests:** `204/204 PASSED` in 387 ms
- **Stack usage (`-fstack-usage`):** `cost` = `8` B (unchanged), `optimalPoint` = `336` B (unchanged)
- **Formatting:** `clang-format` clean
- **Native planted-bug checks:**
  - `c01_sign` (`-` → `+`): CAUGHT (6 failures)
  - `invdet_sign` (`-1.0 / det` → `1.0 / det`): CAUGHT (4 failures)
  - `det_guard` (`detThresh = -1.0`): CAUGHT (4 failures)
  - Restored (`touch` + rebuild): `204/204 PASSED`

## Cleanroom `dsp_core` Candidates (MIT)
- Symmetric 3×3 cofactor/adjugate/determinant specs & `ℚ` identities (`adj_mul_sym3_*_q`, `cramer_sym3_solves_*_q`, `sym_quad_stationary_q`, `sym_quad_cost_eq_full_q`).
