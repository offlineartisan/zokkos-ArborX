# ArborX Rattlecage Target Sheet (`rattle_opt/TARGET_SHEET.md`)

## 1. Repository & Upstream Policy
- **Upstream URL:** `https://github.com/arborx/ArborX` (commit `4962aaf`, branch `master`)
- **Root License:** `BSD-3-Clause` (`ArborX/LICENSE`)
- **Per-File License Audit:**
  - `src/kokkos_ext/ArborX_KokkosExtArithmeticTraits.hpp`: `SPDX-License-Identifier: BSD-3-Clause` (permissive)
  - `src/geometry/algorithms/ArborX_ClosestPoint.hpp`: `SPDX-License-Identifier: BSD-3-Clause` (permissive)
  - `src/geometry/algorithms/ArborX_Distance.hpp`: `SPDX-License-Identifier: BSD-3-Clause` (permissive)
  - `src/geometry/algorithms/ArborX_Expand.hpp`: `SPDX-License-Identifier: BSD-3-Clause` (permissive)
  - `src/geometry/algorithms/ArborX_Intersects.hpp`: `SPDX-License-Identifier: BSD-3-Clause` (permissive)
  - `src/spatial/detail/ArborX_MortonCode.hpp`: `SPDX-License-Identifier: BSD-3-Clause` (permissive)
  - `src/spatial/detail/ArborX_TreeTraversal.hpp`: `SPDX-License-Identifier: BSD-3-Clause` (permissive)
- **PR Base Branch:** `master` | **Formatter:** `clang-format` | **C++ Standard:** C++20 (`Kokkos >= 4.5`, tested with Kokkos `5.3.99`)
- **Shared Proof Library:** `@rattle_dsp_proofs` (`3721009d4`, 2026-12-27): `//dsp_core`, `//spatial_hpc/arborx:arborx_kernels`, `//gpu_kernels/bvh/base:bvh_base`, `//gpu_kernels/bvh/opt:bvh_opt`

## 2. Target Kernels & Numerical Contract
| Kernel | Upstream File | Regime | Contract | Workload (`N = 65536`) |
|---|---|---|---|---|
| `morton32` | `ArborX_MortonCode.hpp` (`expandBitsBy<2>` + `morton32`) | **Regime A** | Exact `u32` bit-identity (`0` LSB drift); delegates to `@rattle_dsp_proofs//spatial_hpc/arborx:arborx_kernels` | 65,536 3D points -> 30-bit Z-order `u32` |
| `morton64` | `ArborX_MortonCode.hpp` (`expandBitsBy<2>` + `morton64`) | **Regime A** | Exact `u64` bit-identity (`0` LSB drift); proved non-narrowing stage-1 `u64x4` identity (`expand2_u64_stage1_eq`) | 65,536 3D points -> 63-bit Z-order `u64` |
| `point_box_dist_f32` | `ArborX_Distance.hpp` (`distance(Point, Box)` with `Kokkos::fma`) | **Regime B + C** | Bit-exact `0 ULP` scalar≡`f32x8` FMA; delegates to `@rattle_dsp_proofs//spatial_hpc/arborx:arborx_kernels` | 65,536 3D point-to-AABB distances (`f32`) |
| `point_box_dist_sq_f32` | `ArborX_Distance.hpp` + `ArborX_TreeTraversal.hpp` (deferred-`sqrt` k-NN) | **Regime B + SqrtMono32 + C** | Bit-exact `0 ULP` scalar≡`f32x8` FMA; `point_box_dist_eq_sqrt_sq`; `SqrtMono32` ordering/min preservation; Regime C `6 * ulp binary32 * s²` | 65,536 3D point-to-AABB squared distances (`f32`) |
| `box_box_dist_f32` | `ArborX_Distance.hpp` (`distance(Box, Box)`) | **Regime B + ℚ + C** | Bit-exact `0 ULP` scalar≡`f32x8` branchless gap; ℚ nonneg/overlap-zero; Regime C `8 * ulp binary32 * s²` | 65,536 3D AABB-to-AABB distances (`f32`) |
| `box_expand_f32` | `ArborX_Expand.hpp` (`expand(Box, Box)`) | **Regime B + Geom** | Bit-exact `0 ULP` scalar≡`f32x8` (`robust_min/max_f32x8`); `box_expand_encloses_{min,max}` & packed duality; 6-pass 3-stream cache-friendly SoA | 65,536 3D AABB unions (`6 × f32` out) |
| `box_intersects_f32` | `ArborX_Intersects.hpp` (`intersects(Box, Box)`) | **Regime A** | Exact `0/1` `u32` bit-identity scalar≡`f32x8` branchless axis separation | 65,536 3D AABB intersection flags (`u32`) |

## 3. Execution Matrix & Stack Budget
- **Native:** x86-64 Linux (AMD Ryzen 9 7900X3D, Zen 4 AVX-512; GCC 16.2.1, Clang 23.1.5, Zig 0.17.1)
- **Cross-Arch Parity:** `zig c++ -target aarch64-linux-musl` + `qemu-aarch64-static` (both default FP-contraction and `-ffp-contract=off`; functional parity only, no QEMU timing)
- **Role of Rattle (`feature/rattle-opt`):** 0-axiom `#![total]` proved x86-64 AVX2 crates (`//arborx_opt:arborx_opt`, `//:arborx_bridge`, `libarborx_rattle.so`, 14 exported C ABI functions) verifying bit-exact Morton interleaving and branchless BVH geometry kernels.
- **Role of Native Backport (`perf/rattle-opt`):** Clean, zero-Rattle, portable Bucket-A C++20 optimizations in 6 `src/` headers off `master` (`4962aaf`).
- **Stack Budget:** Rattle kernels `<= 256 B` static frame (`0` dynamic stack allocations; max `216 B` in `box_expand_f32_batch_opt`, red-zone only in `morton64_batch_fast` & `box_box_dist_f32_batch_opt`); native backport `0 B` max-stack growth (`8256 B` unchanged; `LinearBVH::query` shrank `2208 B -> 2080 B`, `TreeTraversal<Nearest>::operator()` shrank `672 B -> 624 B`).
