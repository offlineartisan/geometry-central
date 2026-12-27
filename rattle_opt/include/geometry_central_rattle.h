/* SPDX-License-Identifier: MIT */
#ifndef GEOMETRY_CENTRAL_RATTLE_H
#define GEOMETRY_CENTRAL_RATTLE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * All input and output slices must be non-NULL (when length > 0), non-aliasing
 * between inputs and mutable outputs, and have identical lengths.
 * Returns 0 on success, -1 if slice lengths differ.
 */

int32_t gc_rattle_quadric_cost_base(
    const double *a00_ptr, size_t a00_len,
    const double *a01_ptr, size_t a01_len,
    const double *a02_ptr, size_t a02_len,
    const double *a11_ptr, size_t a11_len,
    const double *a12_ptr, size_t a12_len,
    const double *a22_ptr, size_t a22_len,
    const double *bx_ptr, size_t bx_len,
    const double *by_ptr, size_t by_len,
    const double *bz_ptr, size_t bz_len,
    const double *c_ptr, size_t c_len,
    const double *vx_ptr, size_t vx_len,
    const double *vy_ptr, size_t vy_len,
    const double *vz_ptr, size_t vz_len,
    double *out_ptr, size_t out_len);

int32_t gc_rattle_quadric_cost_opt(
    const double *a00_ptr, size_t a00_len,
    const double *a01_ptr, size_t a01_len,
    const double *a02_ptr, size_t a02_len,
    const double *a11_ptr, size_t a11_len,
    const double *a12_ptr, size_t a12_len,
    const double *a22_ptr, size_t a22_len,
    const double *bx_ptr, size_t bx_len,
    const double *by_ptr, size_t by_len,
    const double *bz_ptr, size_t bz_len,
    const double *c_ptr, size_t c_len,
    const double *vx_ptr, size_t vx_len,
    const double *vy_ptr, size_t vy_len,
    const double *vz_ptr, size_t vz_len,
    double *out_ptr, size_t out_len);

int32_t gc_rattle_quadric_cramer_sym3_base(
    const double *a00_ptr, size_t a00_len,
    const double *a01_ptr, size_t a01_len,
    const double *a02_ptr, size_t a02_len,
    const double *a11_ptr, size_t a11_len,
    const double *a12_ptr, size_t a12_len,
    const double *a22_ptr, size_t a22_len,
    const double *bx_ptr, size_t bx_len,
    const double *by_ptr, size_t by_len,
    const double *bz_ptr, size_t bz_len,
    double *out_x_ptr, size_t out_x_len,
    double *out_y_ptr, size_t out_y_len,
    double *out_z_ptr, size_t out_z_len,
    double *out_det_ptr, size_t out_det_len);

int32_t gc_rattle_quadric_cramer_sym3_opt(
    const double *a00_ptr, size_t a00_len,
    const double *a01_ptr, size_t a01_len,
    const double *a02_ptr, size_t a02_len,
    const double *a11_ptr, size_t a11_len,
    const double *a12_ptr, size_t a12_len,
    const double *a22_ptr, size_t a22_len,
    const double *bx_ptr, size_t bx_len,
    const double *by_ptr, size_t by_len,
    const double *bz_ptr, size_t bz_len,
    double *out_x_ptr, size_t out_x_len,
    double *out_y_ptr, size_t out_y_len,
    double *out_z_ptr, size_t out_z_len,
    double *out_det_ptr, size_t out_det_len);

#ifdef __cplusplus
}
#endif

#endif /* GEOMETRY_CENTRAL_RATTLE_H */
