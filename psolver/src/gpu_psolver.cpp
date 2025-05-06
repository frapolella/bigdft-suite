///@file
///    Psolver C-API
///@author
///    Copyright (C) 2025 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .

#include "gpu_psolver.hpp"
#include "gpu_psolver_api.h"

#include <array>
#include <complex>

#include <config.h>

#ifdef HAVE_DBFFT
#include "gpu_psolver_bbfft.hpp"
#endif // HAVE_DBFFT

#ifdef HAVE_ONEMATH
#include "gpu_psolver_onemath.hpp"
#endif // HAVE_ONEMATH

#ifdef HAVE_SYCL_COMPILER
#include <sycl/sycl.hpp>
extern sycl::queue *Q;
#endif // HAVE_SYCL_COMPILER

#ifdef HAVE_CUDA
#include "gpu_psolver_cufft.hpp"
extern cudaStream_t stream1;
#endif // HAVE_CUDA

extern "C" {
void gpu_psolver_create(gpu_psolver_t *handle, const int N[3], const int geo[3]) {
    [[maybe_unused]] const std::array<int, 3u> N_arr = {N[0], N[1], N[2]};
    [[maybe_unused]] const std::array<int, 3u> geo_arr = {geo[0], geo[1], geo[2]};

//    int backend (DBFFTSYCL, DBFFTOCL, ONEMATH, CUFFT)
//    void* stream (Q, stream1, oclqueue) 

    *handle = nullptr;
    if (true) {
#ifdef HAVE_DBFFT
        *handle = new gpu_psolver_bbfft(N_arr, geo_arr, *Q);
#endif // HAVE_DBFFT
    }
    if (false) {
#ifdef HAVE_ONEMATH
        *handle = new gpu_psolver_onemath(N_arr, geo_arr, *Q);
#endif // HAVE_ONEMATH
    }
#ifdef HAVE_CUDA
    *handle = new gpu_psolver_cufft(N_arr, geo_arr, stream1);
#endif // HAVE_CUDA
    if (!*handle) {
        throw std::runtime_error("Could not create GPU psolver. Did you compile with GPU support?");
    }
}

void gpu_psolver_destroy(gpu_psolver_t handle) { delete handle; }

void gpu_psolver_set_kernel(gpu_psolver_t handle, double const *kernel) {
    handle->set_kernel(kernel);
}

void gpu_psolver_set_preallocated(gpu_psolver_t handle, int enabled) {
    handle->set_preallocated(enabled);
}

void gpu_psolver_get_workspace_size(gpu_psolver_t handle, size_t *min_bytes, size_t *max_bytes) {
    auto s = handle->get_workspace_size();
    *min_bytes = s.min_bytes;
    *max_bytes = s.max_bytes;
}

void gpu_psolver_execute(gpu_psolver_t handle, complex_t *d_data, complex_t *d_data2,
                         double const *d_kernel, double scal) {
    handle->execute(reinterpret_cast<std::complex<double> *>(d_data),
                    reinterpret_cast<std::complex<double> *>(d_data2), d_kernel, scal);
}

void gpu_psolver_execute_noplan(const int N[3], complex_t *d_data, complex_t *d_data2,
                                double const *d_kernel, const int geo[3], double scal) {
    gpu_psolver_t handle;
    gpu_psolver_create(&handle, N, geo);
    gpu_psolver_execute(handle, d_data, d_data2, d_kernel, scal);
    gpu_psolver_destroy(handle);
}
}
