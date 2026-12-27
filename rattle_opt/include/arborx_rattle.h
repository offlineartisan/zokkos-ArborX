// SPDX-License-Identifier: BSD-3-Clause
#ifndef ARBORX_RATTLE_H
#define ARBORX_RATTLE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

void arborx_rattle_morton32_base(const uint32_t* x, size_t x_len,
                                 const uint32_t* y, size_t y_len,
                                 const uint32_t* z, size_t z_len,
                                 uint32_t* out, size_t out_len);
void arborx_rattle_morton32_opt(const uint32_t* x, size_t x_len,
                                const uint32_t* y, size_t y_len,
                                const uint32_t* z, size_t z_len,
                                uint32_t* out, size_t out_len);

void arborx_rattle_morton64_base(const uint64_t* x, size_t x_len,
                                 const uint64_t* y, size_t y_len,
                                 const uint64_t* z, size_t z_len,
                                 uint64_t* out, size_t out_len);
void arborx_rattle_morton64_opt(const uint64_t* x, size_t x_len,
                                const uint64_t* y, size_t y_len,
                                const uint64_t* z, size_t z_len,
                                uint64_t* out, size_t out_len);

void arborx_rattle_point_box_dist_f32_base(
    const float* px, size_t px_len, const float* py, size_t py_len, const float* pz, size_t pz_len,
    const float* bmin_x, size_t bmin_x_len, const float* bmin_y, size_t bmin_y_len, const float* bmin_z, size_t bmin_z_len,
    const float* bmax_x, size_t bmax_x_len, const float* bmax_y, size_t bmax_y_len, const float* bmax_z, size_t bmax_z_len,
    float* out, size_t out_len);
void arborx_rattle_point_box_dist_f32_opt(
    const float* px, size_t px_len, const float* py, size_t py_len, const float* pz, size_t pz_len,
    const float* bmin_x, size_t bmin_x_len, const float* bmin_y, size_t bmin_y_len, const float* bmin_z, size_t bmin_z_len,
    const float* bmax_x, size_t bmax_x_len, const float* bmax_y, size_t bmax_y_len, const float* bmax_z, size_t bmax_z_len,
    float* out, size_t out_len);

void arborx_rattle_point_box_dist_sq_f32_base(
    const float* px, size_t px_len, const float* py, size_t py_len, const float* pz, size_t pz_len,
    const float* bmin_x, size_t bmin_x_len, const float* bmin_y, size_t bmin_y_len, const float* bmin_z, size_t bmin_z_len,
    const float* bmax_x, size_t bmax_x_len, const float* bmax_y, size_t bmax_y_len, const float* bmax_z, size_t bmax_z_len,
    float* out, size_t out_len);
void arborx_rattle_point_box_dist_sq_f32_opt(
    const float* px, size_t px_len, const float* py, size_t py_len, const float* pz, size_t pz_len,
    const float* bmin_x, size_t bmin_x_len, const float* bmin_y, size_t bmin_y_len, const float* bmin_z, size_t bmin_z_len,
    const float* bmax_x, size_t bmax_x_len, const float* bmax_y, size_t bmax_y_len, const float* bmax_z, size_t bmax_z_len,
    float* out, size_t out_len);

void arborx_rattle_box_box_dist_f32_base(
    const float* ax0, size_t ax0_len, const float* ay0, size_t ay0_len, const float* az0, size_t az0_len,
    const float* ax1, size_t ax1_len, const float* ay1, size_t ay1_len, const float* az1, size_t az1_len,
    const float* bx0, size_t bx0_len, const float* by0, size_t by0_len, const float* bz0, size_t bz0_len,
    const float* bx1, size_t bx1_len, const float* by1, size_t by1_len, const float* bz1, size_t bz1_len,
    float* out, size_t out_len);
void arborx_rattle_box_box_dist_f32_opt(
    const float* ax0, size_t ax0_len, const float* ay0, size_t ay0_len, const float* az0, size_t az0_len,
    const float* ax1, size_t ax1_len, const float* ay1, size_t ay1_len, const float* az1, size_t az1_len,
    const float* bx0, size_t bx0_len, const float* by0, size_t by0_len, const float* bz0, size_t bz0_len,
    const float* bx1, size_t bx1_len, const float* by1, size_t by1_len, const float* bz1, size_t bz1_len,
    float* out, size_t out_len);

void arborx_rattle_box_expand_f32_base(
    const float* ax0, size_t ax0_len, const float* ay0, size_t ay0_len, const float* az0, size_t az0_len,
    const float* ax1, size_t ax1_len, const float* ay1, size_t ay1_len, const float* az1, size_t az1_len,
    const float* bx0, size_t bx0_len, const float* by0, size_t by0_len, const float* bz0, size_t bz0_len,
    const float* bx1, size_t bx1_len, const float* by1, size_t by1_len, const float* bz1, size_t bz1_len,
    float* ox0, size_t ox0_len, float* oy0, size_t oy0_len, float* oz0, size_t oz0_len,
    float* ox1, size_t ox1_len, float* oy1, size_t oy1_len, float* oz1, size_t oz1_len);
void arborx_rattle_box_expand_f32_opt(
    const float* ax0, size_t ax0_len, const float* ay0, size_t ay0_len, const float* az0, size_t az0_len,
    const float* ax1, size_t ax1_len, const float* ay1, size_t ay1_len, const float* az1, size_t az1_len,
    const float* bx0, size_t bx0_len, const float* by0, size_t by0_len, const float* bz0, size_t bz0_len,
    const float* bx1, size_t bx1_len, const float* by1, size_t by1_len, const float* bz1, size_t bz1_len,
    float* ox0, size_t ox0_len, float* oy0, size_t oy0_len, float* oz0, size_t oz0_len,
    float* ox1, size_t ox1_len, float* oy1, size_t oy1_len, float* oz1, size_t oz1_len);

void arborx_rattle_box_intersects_f32_base(
    const float* ax0, size_t ax0_len, const float* ay0, size_t ay0_len, const float* az0, size_t az0_len,
    const float* ax1, size_t ax1_len, const float* ay1, size_t ay1_len, const float* az1, size_t az1_len,
    const float* bx0, size_t bx0_len, const float* by0, size_t by0_len, const float* bz0, size_t bz0_len,
    const float* bx1, size_t bx1_len, const float* by1, size_t by1_len, const float* bz1, size_t bz1_len,
    uint32_t* out, size_t out_len);
void arborx_rattle_box_intersects_f32_opt(
    const float* ax0, size_t ax0_len, const float* ay0, size_t ay0_len, const float* az0, size_t az0_len,
    const float* ax1, size_t ax1_len, const float* ay1, size_t ay1_len, const float* az1, size_t az1_len,
    const float* bx0, size_t bx0_len, const float* by0, size_t by0_len, const float* bz0, size_t bz0_len,
    const float* bx1, size_t bx1_len, const float* by1, size_t by1_len, const float* bz1, size_t bz1_len,
    uint32_t* out, size_t out_len);

#ifdef __cplusplus
}
#endif

#endif
