// SPDX-License-Identifier: BSD-3-Clause
// Upstream ArborX oracle generator matching:
// - src/spatial/detail/ArborX_MortonCode.hpp (morton32, morton64)
// - src/geometry/algorithms/ArborX_Distance.hpp (point-box dist & dist_sq, box-box dist)
// - src/geometry/algorithms/ArborX_Expand.hpp (box-box expand)
// - src/geometry/algorithms/ArborX_Intersects.hpp (box-box intersects)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

static inline uint32_t expandBitsBy2_u32(uint32_t x) {
  x &= 0x000003ffu;
  x = (x ^ (x << 16)) & 0xff0000ffu;
  x = (x ^ (x << 8)) & 0x0300f00fu;
  x = (x ^ (x << 4)) & 0x030c30c3u;
  x = (x ^ (x << 2)) & 0x09249249u;
  return x;
}

static inline uint64_t expandBitsBy2_u64(uint64_t x) {
  x &= 0x1fffffllu;
  x = (x | (x << 32)) & 0x1f00000000ffffllu;
  x = (x | (x << 16)) & 0x1f0000ff0000ffllu;
  x = (x | (x << 8)) & 0x100f00f00f00f00fllu;
  x = (x | (x << 4)) & 0x10c30c30c30c30c3llu;
  x = (x | (x << 2)) & 0x1249249249249249llu;
  return x;
}

__attribute__((noinline))
static void arborx_morton32_batch(const uint32_t* x, const uint32_t* y, const uint32_t* z,
                                  uint32_t* out, size_t n) {
  for (size_t i = 0; i < n; ++i) {
    out[i] = (expandBitsBy2_u32(x[i]) << 2) | (expandBitsBy2_u32(y[i]) << 1) |
             expandBitsBy2_u32(z[i]);
  }
}

__attribute__((noinline))
static void arborx_morton64_batch(const uint64_t* x, const uint64_t* y, const uint64_t* z,
                                  uint64_t* out, size_t n) {
  for (size_t i = 0; i < n; ++i) {
    out[i] = (expandBitsBy2_u64(x[i]) << 2) | (expandBitsBy2_u64(y[i]) << 1) |
             expandBitsBy2_u64(z[i]);
  }
}

__attribute__((noinline))
static void arborx_point_box_dist_f32_batch(const float* px, const float* py, const float* pz,
                                            const float* bmin_x, const float* bmin_y, const float* bmin_z,
                                            const float* bmax_x, const float* bmax_y, const float* bmax_z,
                                            float* out, size_t n) {
  for (size_t i = 0; i < n; ++i) {
    float cx = std::clamp(px[i], bmin_x[i], bmax_x[i]);
    float cy = std::clamp(py[i], bmin_y[i], bmax_y[i]);
    float cz = std::clamp(pz[i], bmin_z[i], bmax_z[i]);
    float dx = cx - px[i];
    float dy = cy - py[i];
    float dz = cz - pz[i];
    float d2 = std::fma(dx, dx, 0.0f);
    d2 = std::fma(dy, dy, d2);
    d2 = std::fma(dz, dz, d2);
    out[i] = std::sqrt(d2);
  }
}

__attribute__((noinline))
static void arborx_point_box_dist_sq_f32_batch(const float* px, const float* py, const float* pz,
                                               const float* bmin_x, const float* bmin_y, const float* bmin_z,
                                               const float* bmax_x, const float* bmax_y, const float* bmax_z,
                                               float* out, size_t n) {
  for (size_t i = 0; i < n; ++i) {
    float cx = std::clamp(px[i], bmin_x[i], bmax_x[i]);
    float cy = std::clamp(py[i], bmin_y[i], bmax_y[i]);
    float cz = std::clamp(pz[i], bmin_z[i], bmax_z[i]);
    float dx = cx - px[i];
    float dy = cy - py[i];
    float dz = cz - pz[i];
    float d2 = std::fma(dx, dx, 0.0f);
    d2 = std::fma(dy, dy, d2);
    d2 = std::fma(dz, dz, d2);
    out[i] = d2;
  }
}

__attribute__((noinline))
static void arborx_box_box_dist_f32_batch(
    const float* ax0, const float* ay0, const float* az0,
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
static void arborx_box_expand_f32_batch(
    const float* ax0, const float* ay0, const float* az0,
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
static void arborx_box_intersects_f32_batch(
    const float* ax0, const float* ay0, const float* az0,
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

static uint64_t fnv1a(const void* data, size_t bytes) {
  const auto* p = static_cast<const uint8_t*>(data);
  uint64_t h = 14695981039346656037ull;
  for (size_t i = 0; i < bytes; ++i) {
    h ^= p[i];
    h *= 1099511628211ull;
  }
  return h;
}

template <typename T>
static void dump_bin(const std::string& path, const std::vector<T>& v) {
  std::ofstream f(path, std::ios::binary);
  f.write(reinterpret_cast<const char*>(v.data()), v.size() * sizeof(T));
}

template <typename Fn>
static double bench_median_ns(Fn&& fn, size_t n, int rounds = 25) {
  for (int w = 0; w < 5; ++w) fn();
  std::vector<double> t(rounds);
  for (int r = 0; r < rounds; ++r) {
    auto t0 = std::chrono::steady_clock::now();
    fn();
    auto t1 = std::chrono::steady_clock::now();
    t[r] = std::chrono::duration<double, std::nano>(t1 - t0).count() / double(n);
  }
  std::sort(t.begin(), t.end());
  return t[rounds / 2];
}

int main() {
  constexpr size_t N = 65536;
  std::vector<uint32_t> x32(N), y32(N), z32(N), m32(N);
  std::vector<uint64_t> x64(N), y64(N), z64(N), m64(N);
  std::vector<float> px(N), py(N), pz(N), bmin_x(N), bmin_y(N), bmin_z(N), bmax_x(N), bmax_y(N), bmax_z(N);
  std::vector<float> dist(N), dist_sq(N);

  uint64_t s = 0x9e3779b97f4a7c15ull;
  auto next_u64 = [&]() {
    s ^= s << 13;
    s ^= s >> 7;
    s ^= s << 17;
    return s;
  };
  auto rf = [&]() { return float(int32_t(next_u64() & 0xffffu) - 32768) * 0.001f; };
  for (size_t i = 0; i < N; ++i) {
    x32[i] = static_cast<uint32_t>(next_u64() & 0x3ffu);
    y32[i] = static_cast<uint32_t>(next_u64() & 0x3ffu);
    z32[i] = static_cast<uint32_t>(next_u64() & 0x3ffu);
    x64[i] = next_u64() & 0x1fffffull;
    y64[i] = next_u64() & 0x1fffffull;
    z64[i] = next_u64() & 0x1fffffull;
    px[i] = rf(); py[i] = rf(); pz[i] = rf();
    float ax = rf(), ay = rf(), az = rf();
    float bx = rf(), by = rf(), bz = rf();
    bmin_x[i] = std::min(ax, bx); bmax_x[i] = std::max(ax, bx);
    bmin_y[i] = std::min(ay, by); bmax_y[i] = std::max(ay, by);
    bmin_z[i] = std::min(az, bz); bmax_z[i] = std::max(az, bz);
  }

  // Second box array for box-box distance, expand, and intersects (mix of overlapping & disjoint)
  std::vector<float> b2min_x(N), b2min_y(N), b2min_z(N), b2max_x(N), b2max_y(N), b2max_z(N);
  std::vector<float> bb_dist(N);
  std::vector<float> exp_x0(N), exp_y0(N), exp_z0(N), exp_x1(N), exp_y1(N), exp_z1(N);
  std::vector<uint32_t> bb_isect(N);
  for (size_t i = 0; i < N; ++i) {
    float cx = rf(), cy = rf(), cz = rf();
    float dx = rf(), dy = rf(), dz = rf();
    b2min_x[i] = std::min(cx, dx); b2max_x[i] = std::max(cx, dx);
    b2min_y[i] = std::min(cy, dy); b2max_y[i] = std::max(cy, dy);
    b2min_z[i] = std::min(cz, dz); b2max_z[i] = std::max(cz, dz);
  }

  double ns_m32 = bench_median_ns([&]() { arborx_morton32_batch(x32.data(), y32.data(), z32.data(), m32.data(), N); }, N);
  double ns_m64 = bench_median_ns([&]() { arborx_morton64_batch(x64.data(), y64.data(), z64.data(), m64.data(), N); }, N);
  double ns_dist = bench_median_ns([&]() {
    arborx_point_box_dist_f32_batch(px.data(), py.data(), pz.data(),
                                    bmin_x.data(), bmin_y.data(), bmin_z.data(),
                                    bmax_x.data(), bmax_y.data(), bmax_z.data(), dist.data(), N);
  }, N);
  double ns_dist_sq = bench_median_ns([&]() {
    arborx_point_box_dist_sq_f32_batch(px.data(), py.data(), pz.data(),
                                       bmin_x.data(), bmin_y.data(), bmin_z.data(),
                                       bmax_x.data(), bmax_y.data(), bmax_z.data(), dist_sq.data(), N);
  }, N);
  double ns_bb_dist = bench_median_ns([&]() {
    arborx_box_box_dist_f32_batch(bmin_x.data(), bmin_y.data(), bmin_z.data(),
                                  bmax_x.data(), bmax_y.data(), bmax_z.data(),
                                  b2min_x.data(), b2min_y.data(), b2min_z.data(),
                                  b2max_x.data(), b2max_y.data(), b2max_z.data(), bb_dist.data(), N);
  }, N);
  double ns_exp = bench_median_ns([&]() {
    arborx_box_expand_f32_batch(bmin_x.data(), bmin_y.data(), bmin_z.data(),
                                bmax_x.data(), bmax_y.data(), bmax_z.data(),
                                b2min_x.data(), b2min_y.data(), b2min_z.data(),
                                b2max_x.data(), b2max_y.data(), b2max_z.data(),
                                exp_x0.data(), exp_y0.data(), exp_z0.data(),
                                exp_x1.data(), exp_y1.data(), exp_z1.data(), N);
  }, N);
  double ns_isect = bench_median_ns([&]() {
    arborx_box_intersects_f32_batch(bmin_x.data(), bmin_y.data(), bmin_z.data(),
                                    bmax_x.data(), bmax_y.data(), bmax_z.data(),
                                    b2min_x.data(), b2min_y.data(), b2min_z.data(),
                                    b2max_x.data(), b2max_y.data(), b2max_z.data(), bb_isect.data(), N);
  }, N);

  dump_bin("in_x32.bin", x32); dump_bin("in_y32.bin", y32); dump_bin("in_z32.bin", z32);
  dump_bin("ref_morton32.bin", m32);
  dump_bin("in_x64.bin", x64); dump_bin("in_y64.bin", y64); dump_bin("in_z64.bin", z64);
  dump_bin("ref_morton64.bin", m64);
  dump_bin("in_px.bin", px); dump_bin("in_py.bin", py); dump_bin("in_pz.bin", pz);
  dump_bin("in_bmin_x.bin", bmin_x); dump_bin("in_bmin_y.bin", bmin_y); dump_bin("in_bmin_z.bin", bmin_z);
  dump_bin("in_bmax_x.bin", bmax_x); dump_bin("in_bmax_y.bin", bmax_y); dump_bin("in_bmax_z.bin", bmax_z);
  dump_bin("ref_point_box_dist_f32.bin", dist);
  dump_bin("ref_point_box_dist_sq_f32.bin", dist_sq);
  dump_bin("in_b2min_x.bin", b2min_x); dump_bin("in_b2min_y.bin", b2min_y); dump_bin("in_b2min_z.bin", b2min_z);
  dump_bin("in_b2max_x.bin", b2max_x); dump_bin("in_b2max_y.bin", b2max_y); dump_bin("in_b2max_z.bin", b2max_z);
  dump_bin("ref_box_box_dist_f32.bin", bb_dist);
  dump_bin("ref_box_expand_ox0.bin", exp_x0); dump_bin("ref_box_expand_oy0.bin", exp_y0); dump_bin("ref_box_expand_oz0.bin", exp_z0);
  dump_bin("ref_box_expand_ox1.bin", exp_x1); dump_bin("ref_box_expand_oy1.bin", exp_y1); dump_bin("ref_box_expand_oz1.bin", exp_z1);
  dump_bin("ref_box_intersects_f32.bin", bb_isect);

  std::printf("ArborX oracle (N=%zu, CPU0):\n", N);
  std::printf("  morton32:              %.4f ns/elem  fnv=%016llx\n", ns_m32, (unsigned long long)fnv1a(m32.data(), m32.size()*4));
  std::printf("  morton64:              %.4f ns/elem  fnv=%016llx\n", ns_m64, (unsigned long long)fnv1a(m64.data(), m64.size()*8));
  std::printf("  point_box_dist_f32:    %.4f ns/elem  fnv=%016llx\n", ns_dist, (unsigned long long)fnv1a(dist.data(), dist.size()*4));
  std::printf("  point_box_dist_sq_f32: %.4f ns/elem  fnv=%016llx\n", ns_dist_sq, (unsigned long long)fnv1a(dist_sq.data(), dist_sq.size()*4));
  std::printf("  box_box_dist_f32:      %.4f ns/elem  fnv=%016llx\n", ns_bb_dist, (unsigned long long)fnv1a(bb_dist.data(), bb_dist.size()*4));
  std::printf("  box_expand_f32:        %.4f ns/elem  fnv=%016llx\n", ns_exp, (unsigned long long)fnv1a(exp_x0.data(), exp_x0.size()*4));
  std::printf("  box_intersects_f32:    %.4f ns/elem  fnv=%016llx\n", ns_isect, (unsigned long long)fnv1a(bb_isect.data(), bb_isect.size()*4));
  return 0;
}
