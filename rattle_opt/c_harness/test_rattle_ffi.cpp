// SPDX-License-Identifier: BSD-3-Clause
// Direct C++ FFI parity & interleaved pinned CPU-0 benchmark harness for libarborx_rattle.so

#include "arborx_rattle.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

#ifdef __linux__
#include <sched.h>
#endif

namespace {

void pin_cpu0() {
#ifdef __linux__
  cpu_set_t cpuset;
  CPU_ZERO(&cpuset);
  CPU_SET(0, &cpuset);
  if (sched_setaffinity(0, sizeof(cpuset), &cpuset) != 0) {
    std::fprintf(stderr, "WARNING: sched_setaffinity(CPU0) failed\n");
  }
#endif
}

// Shipped C++ upstream reference kernels (for apples-to-apples interleaved benchmarking)
static inline uint32_t cpp_expand2_u32(uint32_t x) {
  x &= 0x000003ffu;
  x = (x ^ (x << 16)) & 0xff0000ffu;
  x = (x ^ (x << 8)) & 0x0300f00fu;
  x = (x ^ (x << 4)) & 0x030c30c3u;
  x = (x ^ (x << 2)) & 0x09249249u;
  return x;
}

static inline uint64_t cpp_expand2_u64(uint64_t x) {
  x &= 0x1fffffllu;
  x = (x | (x << 32)) & 0x1f00000000ffffllu;
  x = (x | (x << 16)) & 0x1f0000ff0000ffllu;
  x = (x | (x << 8)) & 0x100f00f00f00f00fllu;
  x = (x | (x << 4)) & 0x10c30c30c30c30c3llu;
  x = (x | (x << 2)) & 0x1249249249249249llu;
  return x;
}

__attribute__((noinline))
void cpp_morton32(const uint32_t* x, const uint32_t* y, const uint32_t* z, uint32_t* out, size_t n) {
  for (size_t i = 0; i < n; ++i) {
    out[i] = (cpp_expand2_u32(x[i]) << 2) | (cpp_expand2_u32(y[i]) << 1) | cpp_expand2_u32(z[i]);
  }
}

__attribute__((noinline))
void cpp_morton64(const uint64_t* x, const uint64_t* y, const uint64_t* z, uint64_t* out, size_t n) {
  for (size_t i = 0; i < n; ++i) {
    out[i] = (cpp_expand2_u64(x[i]) << 2) | (cpp_expand2_u64(y[i]) << 1) | cpp_expand2_u64(z[i]);
  }
}

__attribute__((noinline))
void cpp_point_box_dist_f32(const float* px, const float* py, const float* pz,
                            const float* bmin_x, const float* bmin_y, const float* bmin_z,
                            const float* bmax_x, const float* bmax_y, const float* bmax_z,
                            float* out, size_t n) {
  for (size_t i = 0; i < n; ++i) {
    float cx = (px[i] < bmin_x[i]) ? bmin_x[i] : ((px[i] > bmax_x[i]) ? bmax_x[i] : px[i]);
    float cy = (py[i] < bmin_y[i]) ? bmin_y[i] : ((py[i] > bmax_y[i]) ? bmax_y[i] : py[i]);
    float cz = (pz[i] < bmin_z[i]) ? bmin_z[i] : ((pz[i] > bmax_z[i]) ? bmax_z[i] : pz[i]);
    float dx = cx - px[i], dy = cy - py[i], dz = cz - pz[i];
    float d2 = std::fma(dx, dx, 0.0f);
    d2 = std::fma(dy, dy, d2);
    d2 = std::fma(dz, dz, d2);
    out[i] = std::sqrt(d2);
  }
}

__attribute__((noinline))
void cpp_point_box_dist_sq_f32(const float* px, const float* py, const float* pz,
                               const float* bmin_x, const float* bmin_y, const float* bmin_z,
                               const float* bmax_x, const float* bmax_y, const float* bmax_z,
                               float* out, size_t n) {
  for (size_t i = 0; i < n; ++i) {
    float cx = (px[i] < bmin_x[i]) ? bmin_x[i] : ((px[i] > bmax_x[i]) ? bmax_x[i] : px[i]);
    float cy = (py[i] < bmin_y[i]) ? bmin_y[i] : ((py[i] > bmax_y[i]) ? bmax_y[i] : py[i]);
    float cz = (pz[i] < bmin_z[i]) ? bmin_z[i] : ((pz[i] > bmax_z[i]) ? bmax_z[i] : pz[i]);
    float dx = cx - px[i], dy = cy - py[i], dz = cz - pz[i];
    float d2 = std::fma(dx, dx, 0.0f);
    d2 = std::fma(dy, dy, d2);
    d2 = std::fma(dz, dz, d2);
    out[i] = d2;
  }
}

__attribute__((noinline))
void cpp_box_box_dist_f32(const float* ax0, const float* ay0, const float* az0,
                          const float* ax1, const float* ay1, const float* az1,
                          const float* bx0, const float* by0, const float* bz0,
                          const float* bx1, const float* by1, const float* bz1,
                          float* out, size_t n) {
  for (size_t i = 0; i < n; ++i) {
    float d2 = 0.0f;
    if (ax0[i] > bx1[i]) { float d = ax0[i] - bx1[i]; d2 += d * d; }
    else if (bx0[i] > ax1[i]) { float d = bx0[i] - ax1[i]; d2 += d * d; }
    if (ay0[i] > by1[i]) { float d = ay0[i] - by1[i]; d2 += d * d; }
    else if (by0[i] > ay1[i]) { float d = by0[i] - ay1[i]; d2 += d * d; }
    if (az0[i] > bz1[i]) { float d = az0[i] - bz1[i]; d2 += d * d; }
    else if (bz0[i] > az1[i]) { float d = bz0[i] - az1[i]; d2 += d * d; }
    out[i] = std::sqrt(d2);
  }
}

__attribute__((noinline))
void cpp_box_expand_f32(const float* ax0, const float* ay0, const float* az0,
                        const float* ax1, const float* ay1, const float* az1,
                        const float* bx0, const float* by0, const float* bz0,
                        const float* bx1, const float* by1, const float* bz1,
                        float* ox0, float* oy0, float* oz0,
                        float* ox1, float* oy1, float* oz1, size_t n) {
  for (size_t i = 0; i < n; ++i) {
    ox0[i] = std::min(ax0[i], bx0[i]);
    oy0[i] = std::min(ay0[i], by0[i]);
    oz0[i] = std::min(az0[i], bz0[i]);
    ox1[i] = std::max(ax1[i], bx1[i]);
    oy1[i] = std::max(ay1[i], by1[i]);
    oz1[i] = std::max(az1[i], bz1[i]);
  }
}

__attribute__((noinline))
void cpp_box_intersects_f32(const float* ax0, const float* ay0, const float* az0,
                            const float* ax1, const float* ay1, const float* az1,
                            const float* bx0, const float* by0, const float* bz0,
                            const float* bx1, const float* by1, const float* bz1,
                            uint32_t* out, size_t n) {
  for (size_t i = 0; i < n; ++i) {
    bool hit = true;
    if (ax0[i] > bx1[i] || ax1[i] < bx0[i]) hit = false;
    else if (ay0[i] > by1[i] || ay1[i] < by0[i]) hit = false;
    else if (az0[i] > bz1[i] || az1[i] < bz0[i]) hit = false;
    out[i] = hit ? 1u : 0u;
  }
}

template <typename T>
std::vector<T> load_bin(const std::string& path) {
  std::ifstream f(path, std::ios::binary | std::ios::ate);
  if (!f) {
    std::fprintf(stderr, "Failed to open %s\n", path.c_str());
    std::exit(1);
  }
  const std::streamoff pos = f.tellg();
  if (pos < 0) {
    std::fprintf(stderr, "Failed to stat %s\n", path.c_str());
    std::exit(1);
  }
  const size_t sz = static_cast<size_t>(pos);
  if (sz % sizeof(T) != 0) {
    std::fprintf(stderr, "File %s size %zu not a multiple of %zu\n", path.c_str(), sz, sizeof(T));
    std::exit(1);
  }
  f.seekg(0);
  std::vector<T> v(sz / sizeof(T));
  if (sz > 0 && !f.read(reinterpret_cast<char*>(v.data()), static_cast<std::streamsize>(sz))) {
    std::fprintf(stderr, "Failed to read %s\n", path.c_str());
    std::exit(1);
  }
  return v;
}

template <typename T>
size_t count_bit_diffs_int(const std::vector<T>& a, const std::vector<T>& b) {
  if (a.size() != b.size()) return std::max(a.size(), b.size());
  size_t diffs = 0;
  for (size_t i = 0; i < a.size(); ++i) {
    if (a[i] != b[i]) ++diffs;
  }
  return diffs;
}

struct FpStats {
  size_t bit_diffs;
  double max_abs;
};

FpStats compare_f32(const std::vector<float>& a, const std::vector<float>& b) {
  if (a.size() != b.size()) return {std::max(a.size(), b.size()), INFINITY};
  size_t diffs = 0;
  double max_abs = 0.0;
  for (size_t i = 0; i < a.size(); ++i) {
    uint32_t ua = 0, ub = 0;
    std::memcpy(&ua, &a[i], sizeof(ua));
    std::memcpy(&ub, &b[i], sizeof(ub));
    if (ua != ub) ++diffs;
    const double d = std::fabs(static_cast<double>(a[i]) - static_cast<double>(b[i]));
    if (d > max_abs || std::isnan(d)) max_abs = d;
  }
  return {diffs, max_abs};
}

struct BenchTriplet {
  double cpp_med;
  double base_med;
  double opt_med;
};

// Interleaved round timing so CPU frequency/load affects all 3 arms equally.
template <typename FnC, typename FnB, typename FnO>
BenchTriplet bench_interleaved(FnC&& fn_c, FnB&& fn_b, FnO&& fn_o, size_t n, int warmup, int rounds) {
  for (int w = 0; w < warmup; ++w) { fn_c(); fn_b(); fn_o(); }
  std::vector<double> tc(rounds), tb(rounds), to(rounds);
  for (int r = 0; r < rounds; ++r) {
    auto t0 = std::chrono::steady_clock::now();
    fn_c();
    auto t1 = std::chrono::steady_clock::now();
    fn_b();
    auto t2 = std::chrono::steady_clock::now();
    fn_o();
    auto t3 = std::chrono::steady_clock::now();
    tc[r] = std::chrono::duration<double, std::nano>(t1 - t0).count() / static_cast<double>(n);
    tb[r] = std::chrono::duration<double, std::nano>(t2 - t1).count() / static_cast<double>(n);
    to[r] = std::chrono::duration<double, std::nano>(t3 - t2).count() / static_cast<double>(n);
  }
  std::sort(tc.begin(), tc.end());
  std::sort(tb.begin(), tb.end());
  std::sort(to.begin(), to.end());
  return {tc[rounds / 2], tb[rounds / 2], to[rounds / 2]};
}

int test_edge_cases() {
  int fails = 0;
  // Non-multiple-of-8 tail (N=13) with high garbage bits on u64/u32 and empty boxes / ±0.0f
  constexpr size_t M = 13;
  std::vector<uint64_t> x64(M), y64(M), z64(M), rc64(M), rb64(M), ro64(M);
  for (size_t i = 0; i < M; ++i) {
    x64[i] = 0xfeedface00000000ull | (i * 0x12345ull);
    y64[i] = 0xdeadbeef00000000ull | (i * 0x54321ull);
    z64[i] = 0xcafebabe00000000ull | (i * 0x1fffffull);
  }
  x64[0] = 0; y64[0] = 0; z64[0] = 0;
  x64[1] = ~0ull; y64[1] = ~0ull; z64[1] = ~0ull;
  cpp_morton64(x64.data(), y64.data(), z64.data(), rc64.data(), M);
  arborx_rattle_morton64_base(x64.data(), M, y64.data(), M, z64.data(), M, rb64.data(), M);
  arborx_rattle_morton64_opt(x64.data(), M, y64.data(), M, z64.data(), M, ro64.data(), M);
  if (count_bit_diffs_int(rc64, rb64) || count_bit_diffs_int(rc64, ro64)) {
    std::fprintf(stderr, "EDGE FAIL: morton64 high-bit / tail parity\n");
    ++fails;
  }

  const float fmax = std::numeric_limits<float>::max();
  std::vector<float> ax0(M, 0.0f), ay0(M, 0.0f), az0(M, 0.0f), ax1(M, 1.0f), ay1(M, 1.0f), az1(M, 1.0f);
  std::vector<float> bx0(M, 0.5f), by0(M, 0.5f), bz0(M, 0.5f), bx1(M, 2.0f), by1(M, 2.0f), bz1(M, 2.0f);
  // Empty box, touching face, ±0.0f
  ax0[1] = fmax; ay0[1] = fmax; az0[1] = fmax; ax1[1] = -fmax; ay1[1] = -fmax; az1[1] = -fmax;
  bx0[2] = 1.0f; bx1[2] = 2.0f; // touching at x=1
  ax0[3] = -0.0f; bx0[3] = +0.0f; ax1[3] = +0.0f; bx1[3] = -0.0f;
  bx0[12] = 5.0f; bx1[12] = 6.0f; // tail disjoint
  std::vector<float> c_bb(M), b_bb(M), o_bb(M);
  cpp_box_box_dist_f32(ax0.data(), ay0.data(), az0.data(), ax1.data(), ay1.data(), az1.data(),
                       bx0.data(), by0.data(), bz0.data(), bx1.data(), by1.data(), bz1.data(), c_bb.data(), M);
  arborx_rattle_box_box_dist_f32_base(ax0.data(), M, ay0.data(), M, az0.data(), M, ax1.data(), M, ay1.data(), M, az1.data(), M,
                                      bx0.data(), M, by0.data(), M, bz0.data(), M, bx1.data(), M, by1.data(), M, bz1.data(), M, b_bb.data(), M);
  arborx_rattle_box_box_dist_f32_opt(ax0.data(), M, ay0.data(), M, az0.data(), M, ax1.data(), M, ay1.data(), M, az1.data(), M,
                                     bx0.data(), M, by0.data(), M, bz0.data(), M, bx1.data(), M, by1.data(), M, bz1.data(), M, o_bb.data(), M);
  if (compare_f32(c_bb, b_bb).bit_diffs || compare_f32(c_bb, o_bb).bit_diffs) {
    std::fprintf(stderr, "EDGE FAIL: box_box_dist_f32 empty/touching/tail parity\n");
    ++fails;
  }

  std::vector<uint32_t> c_ix(M), b_ix(M), o_ix(M);
  cpp_box_intersects_f32(ax0.data(), ay0.data(), az0.data(), ax1.data(), ay1.data(), az1.data(),
                         bx0.data(), by0.data(), bz0.data(), bx1.data(), by1.data(), bz1.data(), c_ix.data(), M);
  arborx_rattle_box_intersects_f32_base(ax0.data(), M, ay0.data(), M, az0.data(), M, ax1.data(), M, ay1.data(), M, az1.data(), M,
                                        bx0.data(), M, by0.data(), M, bz0.data(), M, bx1.data(), M, by1.data(), M, bz1.data(), M, b_ix.data(), M);
  arborx_rattle_box_intersects_f32_opt(ax0.data(), M, ay0.data(), M, az0.data(), M, ax1.data(), M, ay1.data(), M, az1.data(), M,
                                       bx0.data(), M, by0.data(), M, bz0.data(), M, bx1.data(), M, by1.data(), M, bz1.data(), M, o_ix.data(), M);
  if (count_bit_diffs_int(c_ix, b_ix) || count_bit_diffs_int(c_ix, o_ix)) {
    std::fprintf(stderr, "EDGE FAIL: box_intersects_f32 empty/touching/tail parity\n");
    ++fails;
  }
  return fails;
}

}  // namespace

int main(int argc, char** argv) {
  std::string oracle_dir = "oracle";
  int rounds = 25;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--oracle-dir") == 0 && i + 1 < argc) {
      oracle_dir = argv[++i];
    } else if (std::strcmp(argv[i], "--rounds") == 0 && i + 1 < argc) {
      rounds = std::atoi(argv[++i]);
      if (rounds < 1) rounds = 1;
    }
  }

  pin_cpu0();

  const auto x32 = load_bin<uint32_t>(oracle_dir + "/in_x32.bin");
  const auto y32 = load_bin<uint32_t>(oracle_dir + "/in_y32.bin");
  const auto z32 = load_bin<uint32_t>(oracle_dir + "/in_z32.bin");
  const auto ref_m32 = load_bin<uint32_t>(oracle_dir + "/ref_morton32.bin");

  const auto x64 = load_bin<uint64_t>(oracle_dir + "/in_x64.bin");
  const auto y64 = load_bin<uint64_t>(oracle_dir + "/in_y64.bin");
  const auto z64 = load_bin<uint64_t>(oracle_dir + "/in_z64.bin");
  const auto ref_m64 = load_bin<uint64_t>(oracle_dir + "/ref_morton64.bin");

  const auto px = load_bin<float>(oracle_dir + "/in_px.bin");
  const auto py = load_bin<float>(oracle_dir + "/in_py.bin");
  const auto pz = load_bin<float>(oracle_dir + "/in_pz.bin");
  const auto bmin_x = load_bin<float>(oracle_dir + "/in_bmin_x.bin");
  const auto bmin_y = load_bin<float>(oracle_dir + "/in_bmin_y.bin");
  const auto bmin_z = load_bin<float>(oracle_dir + "/in_bmin_z.bin");
  const auto bmax_x = load_bin<float>(oracle_dir + "/in_bmax_x.bin");
  const auto bmax_y = load_bin<float>(oracle_dir + "/in_bmax_y.bin");
  const auto bmax_z = load_bin<float>(oracle_dir + "/in_bmax_z.bin");
  const auto ref_dist = load_bin<float>(oracle_dir + "/ref_point_box_dist_f32.bin");
  const auto ref_dist_sq = load_bin<float>(oracle_dir + "/ref_point_box_dist_sq_f32.bin");

  const auto b2min_x = load_bin<float>(oracle_dir + "/in_b2min_x.bin");
  const auto b2min_y = load_bin<float>(oracle_dir + "/in_b2min_y.bin");
  const auto b2min_z = load_bin<float>(oracle_dir + "/in_b2min_z.bin");
  const auto b2max_x = load_bin<float>(oracle_dir + "/in_b2max_x.bin");
  const auto b2max_y = load_bin<float>(oracle_dir + "/in_b2max_y.bin");
  const auto b2max_z = load_bin<float>(oracle_dir + "/in_b2max_z.bin");
  const auto ref_bb_dist = load_bin<float>(oracle_dir + "/ref_box_box_dist_f32.bin");
  const auto ref_exp_x0 = load_bin<float>(oracle_dir + "/ref_box_expand_ox0.bin");
  const auto ref_exp_y0 = load_bin<float>(oracle_dir + "/ref_box_expand_oy0.bin");
  const auto ref_exp_z0 = load_bin<float>(oracle_dir + "/ref_box_expand_oz0.bin");
  const auto ref_exp_x1 = load_bin<float>(oracle_dir + "/ref_box_expand_ox1.bin");
  const auto ref_exp_y1 = load_bin<float>(oracle_dir + "/ref_box_expand_oy1.bin");
  const auto ref_exp_z1 = load_bin<float>(oracle_dir + "/ref_box_expand_oz1.bin");
  const auto ref_bb_isect = load_bin<uint32_t>(oracle_dir + "/ref_box_intersects_f32.bin");

  const size_t N = ref_m32.size();
  int fails = test_edge_cases();

  // 1. morton32
  std::vector<uint32_t> c_m32(N), b_m32(N), o_m32(N);
  arborx_rattle_morton32_base(x32.data(), N, y32.data(), N, z32.data(), N, b_m32.data(), N);
  arborx_rattle_morton32_opt(x32.data(), N, y32.data(), N, z32.data(), N, o_m32.data(), N);
  {
    const size_t db = count_bit_diffs_int(b_m32, ref_m32);
    const size_t do_ = count_bit_diffs_int(o_m32, ref_m32);
    const size_t dbo = count_bit_diffs_int(b_m32, o_m32);
    const bool ok = (db == 0 && do_ == 0 && dbo == 0);
    std::printf("PARITY %-24s : %s (bit_diffs: base=%zu opt=%zu base_vs_opt=%zu)\n",
                "morton32", ok ? "PASS" : "FAIL", db, do_, dbo);
    if (!ok) ++fails;
  }

  // 2. morton64
  std::vector<uint64_t> c_m64(N), b_m64(N), o_m64(N);
  arborx_rattle_morton64_base(x64.data(), N, y64.data(), N, z64.data(), N, b_m64.data(), N);
  arborx_rattle_morton64_opt(x64.data(), N, y64.data(), N, z64.data(), N, o_m64.data(), N);
  {
    const size_t db = count_bit_diffs_int(b_m64, ref_m64);
    const size_t do_ = count_bit_diffs_int(o_m64, ref_m64);
    const size_t dbo = count_bit_diffs_int(b_m64, o_m64);
    const bool ok = (db == 0 && do_ == 0 && dbo == 0);
    std::printf("PARITY %-24s : %s (bit_diffs: base=%zu opt=%zu base_vs_opt=%zu)\n",
                "morton64", ok ? "PASS" : "FAIL", db, do_, dbo);
    if (!ok) ++fails;
  }

  // 3. point_box_dist_f32
  std::vector<float> c_dist(N), b_dist(N), o_dist(N);
  arborx_rattle_point_box_dist_f32_base(
      px.data(), N, py.data(), N, pz.data(), N,
      bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N,
      bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N, b_dist.data(), N);
  arborx_rattle_point_box_dist_f32_opt(
      px.data(), N, py.data(), N, pz.data(), N,
      bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N,
      bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N, o_dist.data(), N);
  {
    const auto sb = compare_f32(b_dist, ref_dist);
    const auto so = compare_f32(o_dist, ref_dist);
    const auto sbo = compare_f32(b_dist, o_dist);
    const bool ok = (sb.bit_diffs == 0 && so.bit_diffs == 0 && sbo.bit_diffs == 0);
    std::printf("PARITY %-24s : %s (bit_diffs: base=%zu opt=%zu base_vs_opt=%zu; max_abs=%.3e)\n",
                "point_box_dist_f32", ok ? "PASS" : "FAIL", sb.bit_diffs, so.bit_diffs, sbo.bit_diffs, so.max_abs);
    if (!ok) ++fails;
  }

  // 4. point_box_dist_sq_f32
  std::vector<float> c_dsq(N), b_dsq(N), o_dsq(N);
  arborx_rattle_point_box_dist_sq_f32_base(
      px.data(), N, py.data(), N, pz.data(), N,
      bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N,
      bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N, b_dsq.data(), N);
  arborx_rattle_point_box_dist_sq_f32_opt(
      px.data(), N, py.data(), N, pz.data(), N,
      bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N,
      bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N, o_dsq.data(), N);
  {
    const auto sb = compare_f32(b_dsq, ref_dist_sq);
    const auto so = compare_f32(o_dsq, ref_dist_sq);
    const auto sbo = compare_f32(b_dsq, o_dsq);
    const bool ok = (sb.bit_diffs == 0 && so.bit_diffs == 0 && sbo.bit_diffs == 0);
    std::printf("PARITY %-24s : %s (bit_diffs: base=%zu opt=%zu base_vs_opt=%zu; max_abs=%.3e)\n",
                "point_box_dist_sq_f32", ok ? "PASS" : "FAIL", sb.bit_diffs, so.bit_diffs, sbo.bit_diffs, so.max_abs);
    if (!ok) ++fails;
  }

  // 5. box_box_dist_f32
  std::vector<float> c_bb(N), b_bb(N), o_bb(N);
  arborx_rattle_box_box_dist_f32_base(
      bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N,
      bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N,
      b2min_x.data(), N, b2min_y.data(), N, b2min_z.data(), N,
      b2max_x.data(), N, b2max_y.data(), N, b2max_z.data(), N, b_bb.data(), N);
  arborx_rattle_box_box_dist_f32_opt(
      bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N,
      bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N,
      b2min_x.data(), N, b2min_y.data(), N, b2min_z.data(), N,
      b2max_x.data(), N, b2max_y.data(), N, b2max_z.data(), N, o_bb.data(), N);
  {
    const auto sb = compare_f32(b_bb, ref_bb_dist);
    const auto so = compare_f32(o_bb, ref_bb_dist);
    const auto sbo = compare_f32(b_bb, o_bb);
    const bool ok = (sb.bit_diffs == 0 && so.bit_diffs == 0 && sbo.bit_diffs == 0);
    std::printf("PARITY %-24s : %s (bit_diffs: base=%zu opt=%zu base_vs_opt=%zu; max_abs=%.3e)\n",
                "box_box_dist_f32", ok ? "PASS" : "FAIL", sb.bit_diffs, so.bit_diffs, sbo.bit_diffs, so.max_abs);
    if (!ok) ++fails;
  }

  // 6. box_expand_f32
  std::vector<float> cx0(N), cy0(N), cz0(N), cx1(N), cy1(N), cz1(N);
  std::vector<float> bx0_o(N), by0_o(N), bz0_o(N), bx1_o(N), by1_o(N), bz1_o(N);
  std::vector<float> ox0(N), oy0(N), oz0(N), ox1(N), oy1(N), oz1(N);
  arborx_rattle_box_expand_f32_base(
      bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N,
      bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N,
      b2min_x.data(), N, b2min_y.data(), N, b2min_z.data(), N,
      b2max_x.data(), N, b2max_y.data(), N, b2max_z.data(), N,
      bx0_o.data(), N, by0_o.data(), N, bz0_o.data(), N,
      bx1_o.data(), N, by1_o.data(), N, bz1_o.data(), N);
  arborx_rattle_box_expand_f32_opt(
      bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N,
      bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N,
      b2min_x.data(), N, b2min_y.data(), N, b2min_z.data(), N,
      b2max_x.data(), N, b2max_y.data(), N, b2max_z.data(), N,
      ox0.data(), N, oy0.data(), N, oz0.data(), N,
      ox1.data(), N, oy1.data(), N, oz1.data(), N);
  {
    const size_t db = compare_f32(bx0_o, ref_exp_x0).bit_diffs + compare_f32(by0_o, ref_exp_y0).bit_diffs +
                      compare_f32(bz0_o, ref_exp_z0).bit_diffs + compare_f32(bx1_o, ref_exp_x1).bit_diffs +
                      compare_f32(by1_o, ref_exp_y1).bit_diffs + compare_f32(bz1_o, ref_exp_z1).bit_diffs;
    const size_t do_ = compare_f32(ox0, ref_exp_x0).bit_diffs + compare_f32(oy0, ref_exp_y0).bit_diffs +
                       compare_f32(oz0, ref_exp_z0).bit_diffs + compare_f32(ox1, ref_exp_x1).bit_diffs +
                       compare_f32(oy1, ref_exp_y1).bit_diffs + compare_f32(oz1, ref_exp_z1).bit_diffs;
    const bool ok = (db == 0 && do_ == 0);
    std::printf("PARITY %-24s : %s (bit_diffs: base=%zu opt=%zu)\n",
                "box_expand_f32", ok ? "PASS" : "FAIL", db, do_);
    if (!ok) ++fails;
  }

  // 7. box_intersects_f32
  std::vector<uint32_t> c_ix(N), b_ix(N), o_ix(N);
  arborx_rattle_box_intersects_f32_base(
      bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N,
      bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N,
      b2min_x.data(), N, b2min_y.data(), N, b2min_z.data(), N,
      b2max_x.data(), N, b2max_y.data(), N, b2max_z.data(), N, b_ix.data(), N);
  arborx_rattle_box_intersects_f32_opt(
      bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N,
      bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N,
      b2min_x.data(), N, b2min_y.data(), N, b2min_z.data(), N,
      b2max_x.data(), N, b2max_y.data(), N, b2max_z.data(), N, o_ix.data(), N);
  {
    const size_t db = count_bit_diffs_int(b_ix, ref_bb_isect);
    const size_t do_ = count_bit_diffs_int(o_ix, ref_bb_isect);
    const size_t dbo = count_bit_diffs_int(b_ix, o_ix);
    const bool ok = (db == 0 && do_ == 0 && dbo == 0);
    std::printf("PARITY %-24s : %s (bit_diffs: base=%zu opt=%zu base_vs_opt=%zu)\n",
                "box_intersects_f32", ok ? "PASS" : "FAIL", db, do_, dbo);
    if (!ok) ++fails;
  }

  if (fails != 0) {
    std::fprintf(stderr, "FAILED %d parity checks!\n", fails);
    return 1;
  }

  std::printf("\n=== ArborX Rattle FFI Interleaved Pinned Benchmarks (CPU0, rounds=%d) ===\n", rounds);
  auto report = [](const char* name, size_t n, BenchTriplet t) {
    std::printf("BENCH  %-24s : N=%zu  cpp=%7.4f  base=%7.4f  opt=%7.4f ns/el  (cpp/opt=%5.2fx  base/opt=%5.2fx)\n",
                name, n, t.cpp_med, t.base_med, t.opt_med, t.cpp_med / t.opt_med, t.base_med / t.opt_med);
  };

  report("morton32", N, bench_interleaved(
      [&]() { cpp_morton32(x32.data(), y32.data(), z32.data(), c_m32.data(), N); },
      [&]() { arborx_rattle_morton32_base(x32.data(), N, y32.data(), N, z32.data(), N, b_m32.data(), N); },
      [&]() { arborx_rattle_morton32_opt(x32.data(), N, y32.data(), N, z32.data(), N, o_m32.data(), N); },
      N, 5, rounds));

  report("morton64", N, bench_interleaved(
      [&]() { cpp_morton64(x64.data(), y64.data(), z64.data(), c_m64.data(), N); },
      [&]() { arborx_rattle_morton64_base(x64.data(), N, y64.data(), N, z64.data(), N, b_m64.data(), N); },
      [&]() { arborx_rattle_morton64_opt(x64.data(), N, y64.data(), N, z64.data(), N, o_m64.data(), N); },
      N, 5, rounds));

  report("point_box_dist_f32", N, bench_interleaved(
      [&]() { cpp_point_box_dist_f32(px.data(), py.data(), pz.data(), bmin_x.data(), bmin_y.data(), bmin_z.data(), bmax_x.data(), bmax_y.data(), bmax_z.data(), c_dist.data(), N); },
      [&]() { arborx_rattle_point_box_dist_f32_base(px.data(), N, py.data(), N, pz.data(), N, bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N, bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N, b_dist.data(), N); },
      [&]() { arborx_rattle_point_box_dist_f32_opt(px.data(), N, py.data(), N, pz.data(), N, bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N, bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N, o_dist.data(), N); },
      N, 5, rounds));

  report("point_box_dist_sq_f32", N, bench_interleaved(
      [&]() { cpp_point_box_dist_sq_f32(px.data(), py.data(), pz.data(), bmin_x.data(), bmin_y.data(), bmin_z.data(), bmax_x.data(), bmax_y.data(), bmax_z.data(), c_dsq.data(), N); },
      [&]() { arborx_rattle_point_box_dist_sq_f32_base(px.data(), N, py.data(), N, pz.data(), N, bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N, bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N, b_dsq.data(), N); },
      [&]() { arborx_rattle_point_box_dist_sq_f32_opt(px.data(), N, py.data(), N, pz.data(), N, bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N, bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N, o_dsq.data(), N); },
      N, 5, rounds));

  report("box_box_dist_f32", N, bench_interleaved(
      [&]() { cpp_box_box_dist_f32(bmin_x.data(), bmin_y.data(), bmin_z.data(), bmax_x.data(), bmax_y.data(), bmax_z.data(), b2min_x.data(), b2min_y.data(), b2min_z.data(), b2max_x.data(), b2max_y.data(), b2max_z.data(), c_bb.data(), N); },
      [&]() { arborx_rattle_box_box_dist_f32_base(bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N, bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N, b2min_x.data(), N, b2min_y.data(), N, b2min_z.data(), N, b2max_x.data(), N, b2max_y.data(), N, b2max_z.data(), N, b_bb.data(), N); },
      [&]() { arborx_rattle_box_box_dist_f32_opt(bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N, bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N, b2min_x.data(), N, b2min_y.data(), N, b2min_z.data(), N, b2max_x.data(), N, b2max_y.data(), N, b2max_z.data(), N, o_bb.data(), N); },
      N, 5, rounds));

  report("box_expand_f32", N, bench_interleaved(
      [&]() { cpp_box_expand_f32(bmin_x.data(), bmin_y.data(), bmin_z.data(), bmax_x.data(), bmax_y.data(), bmax_z.data(), b2min_x.data(), b2min_y.data(), b2min_z.data(), b2max_x.data(), b2max_y.data(), b2max_z.data(), cx0.data(), cy0.data(), cz0.data(), cx1.data(), cy1.data(), cz1.data(), N); },
      [&]() { arborx_rattle_box_expand_f32_base(bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N, bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N, b2min_x.data(), N, b2min_y.data(), N, b2min_z.data(), N, b2max_x.data(), N, b2max_y.data(), N, b2max_z.data(), N, bx0_o.data(), N, by0_o.data(), N, bz0_o.data(), N, bx1_o.data(), N, by1_o.data(), N, bz1_o.data(), N); },
      [&]() { arborx_rattle_box_expand_f32_opt(bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N, bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N, b2min_x.data(), N, b2min_y.data(), N, b2min_z.data(), N, b2max_x.data(), N, b2max_y.data(), N, b2max_z.data(), N, ox0.data(), N, oy0.data(), N, oz0.data(), N, ox1.data(), N, oy1.data(), N, oz1.data(), N); },
      N, 5, rounds));

  report("box_intersects_f32", N, bench_interleaved(
      [&]() { cpp_box_intersects_f32(bmin_x.data(), bmin_y.data(), bmin_z.data(), bmax_x.data(), bmax_y.data(), bmax_z.data(), b2min_x.data(), b2min_y.data(), b2min_z.data(), b2max_x.data(), b2max_y.data(), b2max_z.data(), c_ix.data(), N); },
      [&]() { arborx_rattle_box_intersects_f32_base(bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N, bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N, b2min_x.data(), N, b2min_y.data(), N, b2min_z.data(), N, b2max_x.data(), N, b2max_y.data(), N, b2max_z.data(), N, b_ix.data(), N); },
      [&]() { arborx_rattle_box_intersects_f32_opt(bmin_x.data(), N, bmin_y.data(), N, bmin_z.data(), N, bmax_x.data(), N, bmax_y.data(), N, bmax_z.data(), N, b2min_x.data(), N, b2min_y.data(), N, b2min_z.data(), N, b2max_x.data(), N, b2max_y.data(), N, b2max_z.data(), N, o_ix.data(), N); },
      N, 5, rounds));

  std::printf("ALL 7 ARBORX RATTLE FFI PARITY CHECKS PASSED (0 bit diffs + edge cases)\n");
  return 0;
}
