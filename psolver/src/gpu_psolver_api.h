///@file
///    Psolver C-API
///@author
///    Copyright (C) 2025 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .

#ifndef GPU_PSOLVER_API_20250320_H
#define GPU_PSOLVER_API_20250320_H

extern "C" {
typedef double complex_t[2];

struct gpu_psolver;
typedef struct gpu_psolver *gpu_psolver_t;
typedef const struct gpu_psolver *const_gpu_psolver_t;

void gpu_psolver_create(gpu_psolver_t *handle, int igpu, const int N[3], const int geo[3]);
void gpu_psolver_destroy(gpu_psolver_t handle);
/**
 * Returns number of bytes allocated by psolver.
 *
 * @param handle [in] psolver handle
 * @param bytes [out] Number of bytes allocated during the lifetime of the psolver.
 */
void gpu_psolver_get_workspace_size(gpu_psolver_t handle, size_t *bytes);
/**
 * @brief Sets the real-valued convolution kernel.
 *
 * @param handle [in] psolver handle
 * @param kernel [in] Kernel is a (N[0]/2+1)xN[1]xN[2] tensor (XYZ order); function copies data
 */
void gpu_psolver_set_kernel(gpu_psolver_t handle, double const *kernel);
void gpu_psolver_execute(gpu_psolver_t handle, complex_t *d_data, complex_t *d_data2, double scal);
}

#endif // GPU_PSOLVER_API_20250320_H
