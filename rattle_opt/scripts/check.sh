#!/usr/bin/env bash
# SPDX-License-Identifier: BSD-3-Clause
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CACHE="${RATTLE_BAZEL_DISK_CACHE:-$HOME/.cache/rattle-bazel-disk-cache}"
RATTLE_DSP="${RATTLE_DSP:-$HOME/rattle}"
JOBS="${RATTLE_BAZEL_JOBS:-4}"
cd "$ROOT"
mkdir -p "$ROOT/build"

if [ -f "$ROOT/oracle/gen_oracle.cpp" ] && [ -f "$ROOT/oracle/SHA256SUMS.txt" ]; then
  MISSING_ORACLE=0
  while read -r _ fname; do
    if [ -n "$fname" ] && [ ! -f "$ROOT/oracle/$fname" ]; then
      MISSING_ORACLE=1
      break
    fi
  done < "$ROOT/oracle/SHA256SUMS.txt"
  if [ "$MISSING_ORACLE" -eq 1 ]; then
    echo "Generating missing oracle fixtures from oracle/gen_oracle.cpp..."
    g++ -O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off \
        "$ROOT/oracle/gen_oracle.cpp" -lm -o "$ROOT/build/gen_oracle"
    (cd "$ROOT/oracle" && "$ROOT/build/gen_oracle")
  fi
  (cd "$ROOT/oracle" && sha256sum -c SHA256SUMS.txt >/dev/null)
fi

bazel test --jobs="$JOBS" \
    --override_module=rattle="$RATTLE_DSP/rattle" \
    --override_module=rattle_dsp_proofs="$RATTLE_DSP/proofs" \
    --disk_cache="$CACHE" --nocache_test_results \
    @rattle_dsp_proofs//dsp_core:dsp_core_test \
    @rattle_dsp_proofs//spatial_hpc/arborx:all \
    @rattle_dsp_proofs//spatial_hpc/arborx_opt:all

bazel build --jobs="$JOBS" \
    --override_module=rattle="$RATTLE_DSP/rattle" \
    --override_module=rattle_dsp_proofs="$RATTLE_DSP/proofs" \
    --disk_cache="$CACHE" \
    //:arborx_bridge //:libarborx_rattle.so

cp -f bazel-bin/libarborx_rattle.so build/libarborx_rattle.so

# Zero-axiom, zero-unproved, zero-unsafe audit on proved crates
if rg -n '^\s*axiom\b|\bunproved\b|proved\s*=\s*False|\bunsafe\s*\{' src proofs BUILD.bazel "$RATTLE_DSP/proofs/spatial_hpc/arborx" "$RATTLE_DSP/proofs/spatial_hpc/arborx_opt"; then
  echo "ERROR: Forbidden axiom/unproved/unsafe token found" >&2
  exit 1
fi

# Zero-ud2 audit on exported symbols in libarborx_rattle.so
if objdump -d build/libarborx_rattle.so | awk '/<(arborx_rattle_|arborx_opt::|arborx_kernels::)/{p=1} p && /\bud2\b/{print; found=1} p && /^$/{p=0} END{exit found}'; then
  :
else
  echo "ERROR: ud2 trap found in exported ArborX Rattle symbol" >&2
  exit 1
fi

# Zero-duplicate audit against @rattle_dsp_proofs//dsp_core
if python3 "$RATTLE_DSP/docs/dsp/tools/dup_scan.py" --min 2 --extra "$ROOT" | grep -q "DUPLICATE"; then
  python3 "$RATTLE_DSP/docs/dsp/tools/dup_scan.py" --min 2 --extra "$ROOT"
  echo "ERROR: Duplicate lemma/spec found vs dsp_core" >&2
  exit 1
fi

g++ -O3 -std=c++20 -march=znver4 -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror \
    -Iinclude c_harness/test_rattle_ffi.cpp -Lbuild -Wl,-rpath,"$ROOT/build" -larborx_rattle -lm \
    -o build/test_rattle_ffi
taskset -c 0 ./build/test_rattle_ffi --oracle-dir oracle --rounds 15
echo "ARBORX RATTLECAGE ALL GATES PASSED"
