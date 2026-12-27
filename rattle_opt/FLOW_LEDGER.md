# ArborX Rattlecage Flow Ledger (`rattle_opt/FLOW_LEDGER.md`)

- **Upstream:** `arborx/ArborX` (`4962aaf`, `BSD-3-Clause`, permissive)
- **Host:** AMD Ryzen 9 7900X3D (12-core Zen 4, AVX-512), GCC 16.2.1, Clang 23.1.5, Zig 0.17.1, Rattle + AnTT
- **Shared Proofs Reused (`@rattle_dsp_proofs` `3721009d4`, 2026-12-27):**
  - Removed byte-for-byte duplicate local `rattle_opt/arborx_kernels/` and depended directly on `@rattle_dsp_proofs//spatial_hpc/arborx:arborx_kernels`, `@rattle_dsp_proofs//dsp_core`, `@rattle_dsp_proofs//gpu_kernels/bvh/base:bvh_base`, and `@rattle_dsp_proofs//gpu_kernels/bvh/opt:bvh_opt` (all 3 upstream test targets verified `PASSED`).
  - Reused `dsp_core::{add32, sub32, mul32, load_f32x8, store_f32x8, load_u64x4, store_u64x4, store_u32x8, morton64_scalar}`, `bvh_base::{robust_min32, robust_max32}`, `bvh_opt::{robust_min_f32x8, robust_max_f32x8}`, and `dsp_core` lemma modules (`Morton`, `Geom`, `GeometryBounds`, `FloatMinMax`, `IntSimdLanes`, `SimdLanes`, `Canon`, `SqrtMono32`, `Estimate`, `ErrorLinear`, `Near`).
- **Proved Crates (`feature/rattle-opt`):**
  - `//arborx_opt:arborx_opt` (`#![total]`, `proved = True`, `//arborx_opt:arborx_opt_test` **PASSED**)
  - `//:arborx_bridge` + `//:libarborx_rattle.so` (`#![total]`, 14 exported `arborx_rattle_*` C ABI symbols across 7 kernels)
  - **Hard Invariants:** **0 axioms**, **0 `unproved`**, **0 `proved = False`**, **0 `unsafe { ... }`**, **0 `ud2`** in all exported symbols (`548` `%ymm` refs, `42` FMA insns), **0 `DUPLICATE`** from `dup_scan.py --min 2 --extra "$PWD"`.
- **Key Proved Theorems (`arborx_opt/proofs/Lib.antt`, 0 axioms):**
  - **Regime A (63-bit Morton fix):** `expand2_u64_stage1_eq` proves `((v << 32) & 0x001f_0000_0000_0000) | (v & 0xffff) ≡ ((v & 0x1fffff) | ((v & 0x1fffff) << 32)) & 0x001f_0000_0000_ffff` via `eq_of_test_bit-eq`, eliminating 24 split-load / `vpermq` / `vpshufd` / `vpunpckldq` shuffle instructions per 4 elements caused by LLVM narrowing of `v & 0x1fffff`.
  - **Regime B + SqrtMono32 + Regime C (`point_box_dist_sq_f32`):** `point_box_dist_sq_f32x8-returns`, `point_box_dist_eq_sqrt_sq`, `point_box_dist_sq_mono_le`, `point_box_dist_sq_lt_implies_lt`, `point_box_dist_sq_deferred_min`, and `point_box_dist_sq_fma_near` (`Near (3*s²) (6 * ulp binary32 * s²)`).
  - **Regime B + ℚ + Regime C (`box_box_dist_f32`):** `box_box_dist_f32x8-returns`, `box_box_dist_sq_nonneg_q`, `box_box_dist_sq_overlap_zero_q`, `box_box_dist_sq_near` (`Near (3*s²) (8 * ulp binary32 * s²)`).
  - **Regime B + GeometryBounds/FloatMinMax (`box_expand_f32`):** 6-pass 3-stream `slice_min_f32_opt`/`slice_max_f32_opt` eliminating 18-array L1D 8-way set-conflict thrashing (`53.6 -> 0.68 ns/el`), plus `box_expand_encloses_min`, `box_expand_encloses_max`, and `box_expand_packed_duality`.
  - **Regime A (`box_intersects_f32`):** `box_intersects_f32x8-returns` (exact `0/1` `u32` flag equivalence scalar≡`f32x8`).

## Planted-Bug Rejection Audits
- **Rattle (`//arborx_opt:arborx_opt_test`, 3/3 caught RED -> restored GREEN):**
  1. `expand_bits2_u64x4_fast` mask `0x001f_0000_0000_0000 -> 0x000f_0000_0000_0000` (theorem checker failed: `8725724278030336` vs `4222124650659840`).
  2. `point_box_dist_sq_f32` dropped `dz` FMA term (`dz.mul_add(dz, d2_1) -> d2_1`) (theorem checker failed on scalar & SIMD returns).
  3. `box_intersects_f32x8` flipped select polarity (`sep.select(u_zero, u_one) -> sep.select(u_one, u_zero)`) (theorem checker failed on `u_select_lane`).
- **Native C++ Backport (`perf/rattle-opt`, 3/3 caught RED -> restored GREEN):**
  1. `ArborX_Distance.hpp` swapped clamp order (`min(max(p, lo), hi)`): caught by `distance(Point, inverted Box) matches master lo-first clamp`.
  2. `ArborX_Intersects.hpp` dropped `r2 >= min_norm` subnormal guard in `sqrtLessEqual`: caught by `subnormal r^2 sphere-point parity` (`r=0x1a000001`, `p=0x1a3504f4`).
  3. `ArborX_MortonCode.hpp` dropped upper clamp `(scaled > hi) ? hi : scaled`: caught by `morton32 max`.

## Stage 1 — Pinned CPU-0 Interleaved Rattle FFI Benchmarks (`N = 65536`, 15 rounds, `ns/elem`, lower is better)
> Note: Shared 12-core Zen 4 host under concurrent load (`load avg ~11–18`). `libarborx_rattle.so` targets 256-bit AVX2 (`x86-64-v3`); both same-ISA (`g++ -O3 -march=x86-64-v3`) and native 512-bit (`g++ -O3 -march=znver4`) C++ baselines are shown. All 7 kernels have **0 bit diffs** against locked SHA-256 oracle fixtures + edge cases.

| Kernel | C++ (`-march=x86-64-v3`) | C++ (`-march=znver4`) | Rattle-Base FFI | Rattle-Opt FFI (`libarborx_rattle.so`) | `v3/opt` | `base/opt` | Parity |
|---|---:|---:|---:|---:|---:|---:|---|
| `morton32` | 0.4163 | 0.3207 | 0.4071 | **0.4097** (0.3778 znver4 run) | **1.02×** | 0.99× | **0 bit diff** |
| `morton64` | 0.8541 | 0.7723 | 1.1998 | **0.8638** (down from 1.0915) | **0.99×** | **1.39×** | **0 bit diff** |
| `point_box_dist_f32` | 11.6481 | 12.0079 | 0.4776 | **0.4811** | **24.21×** | 0.99× | **0 bit diff** |
| `point_box_dist_sq_f32` | 11.6002 | 11.4532 | 0.4444 | **0.4589** | **25.28×** | 0.97× | **0 bit diff** |
| `box_box_dist_f32` | 48.2249 | 0.8705 | 4.5343 | **0.9140** | **52.76×** | **4.96×** | **0 bit diff** |
| `box_expand_f32` | 54.0479 | 53.6486 | 37.6486 | **0.6838** | **79.04×** | **55.06×** | **0 bit diff** |
| `box_intersects_f32` | 10.9357 | 10.8920 | 7.0028 | **0.8593** | **12.73×** | **8.15×** | **0 bit diff** |

## Stage 2 — Native C++20 Backport (`perf/rattle-opt` `0d48eaf43` off `master` `4962aaf`)
- **Scope:** 6 headers (`+215 / -34` lines), **0 Rattle files/dependencies** (`git diff --name-only master...perf/rattle-opt` audited clean): `ArborX_KokkosExtArithmeticTraits.hpp`, `ArborX_ClosestPoint.hpp`, `ArborX_Distance.hpp`, `ArborX_Intersects.hpp`, `ArborX_MortonCode.hpp`, `ArborX_TreeTraversal.hpp`.
- **Verification (non-formal empirical testing):**
  - All 9/9 ArborX examples built & passed CTest against Kokkos `5.3.99` (Boost.Test headers absent on host; supplemented by zero-Boost unit/MST-golden/compatibility harness).
  - GCC 16.2.1 `-O3 -Wall -Wextra` (**0 warnings**) & Clang 23.1.5 `-O3 -Wall -Wextra` (**0 warnings**): **0 bit diffs** across all 11 compatibility checks (`projectOntoSFC_{M32,M32d,M64}`, `distance_{PointBox,BoxBox}`, `closestPoint_PB`, `intersects_{BoxBox,PointBox,SphereBox,SpherePt}`, `BVH_queries_4x`) and MST golden test (`k=1` 999 exact edges `0` diffs; `k=5/10/15` diffs `<= 9.86e-7`).
  - Independent `long double` reference: `max_abs_err point_box=7.929e-6`, `box_box=7.039e-6` (`5.731e-6` at `-ffp-contract=off`), identical to `master`.
  - Exhaustive binary32 `sqrtLessEqual` check: **12,039,090,285 pairs checked, `0` diffs**.
  - GCC ASan + UBSan: **0 errors**, **0 bit diffs** vs `master` (`-ffp-contract=off`).
  - Cross-arch `zig c++ -target aarch64-linux-musl` + `qemu-aarch64-static`: `diffs=0 (PASS)` for both default FP-contraction and `-ffp-contract=off`.
  - Code size / stack / symbols (`unit_master_gcc` vs `unit_opt_gcc`): `.text` `+2,790 B` (`+0.32%`), `bss` unchanged; max stack `8256 B` unchanged (`LinearBVH::query` shrank `2208 B -> 2080 B`, `TreeTraversal<Nearest>::operator()` shrank `672 B -> 624 B`); `nm -u` diff empty; `clang-format --dry-run --Werror` clean.

### Pinned CPU-0 Native Benchmark (5-trial alternating medians, `taskset -c 0`, `OMP_NUM_THREADS=1`, host load avg ~18–23)
| Workload | GCC 16 `master` | GCC 16 `perf/rattle-opt` | GCC Speedup | Clang 23 `master` | Clang 23 `perf/rattle-opt` | Clang Speedup | Unit |
|---|---:|---:|---:|---:|---:|---:|---|
| `projectOntoSFC(Morton32)` | 4.3119 | 4.3149 | 1.00× | 0.5387 | **0.5216** | 1.03× | ns/el |
| `projectOntoSFC(Morton64)` | 5.1169 | 5.1527 | 0.99× | 0.9234 | **0.9110** | 1.01× | ns/el |
| `distance(Point, Box)` | 9.1513 | **1.5541** | **5.89×** | 1.0649 | **0.7149** | **1.49×** | ns/el |
| `distance(Box, Box)` | 9.0658 | **2.4003** | **3.78×** | 9.1097 | **0.9478** | **9.61×** | ns/el |
| `intersects(Sphere, Box)` | 9.2472 | **2.2746** | **4.07×** | 1.0943 | **0.9252** | **1.18×** | ns/el |
| `BVH build (65k, M64)` | 3.8720 | **3.8190** | 1.01× | 3.5130 | **3.5080** | 1.00× | ms |
| `BVH nearest k=1 (16k)` | 5.9090 | **4.6690** | **1.27×** | 8.0790 | **5.9650** | **1.35×** | ms |
| `BVH nearest k=5 (16k)` | 14.3100 | **11.0410** | **1.30×** | 17.0420 | **12.8030** | **1.33×** | ms |
| `BVH sphere query (16k)` | 13.3490 | **10.4080** | **1.28×** | 12.1460 | **9.6920** | **1.25×** | ms |
| `BVH box query (16k)` | 10.0470 | **9.7870** | 1.03× | 9.9830 | 10.1060 | 0.99× | ms |
