///@file
///    Psolver C-API
///@author
///    Copyright (C) 2025 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .

// only compile sycl code if the correct compiler is used
#if defined(SYCL_LANGUAGE_VERSION) // && defined (__INTEL_LLVM_COMPILER)


#include "gpu_psolver_api.h"
#include "gpu_psolver_bbfft.hpp"
#include "gpu_psolver_onemath.hpp"

#include <complex>
#include <sycl/sycl.hpp>

extern sycl::queue *Q;

extern "C" {
void gpu_psolver_create(gpu_psolver_t *handle, const int N[3], const int geo[3]) {
    const auto N_arr = std::array<int, 3u>{N[0], N[1], N[2]};
    const auto geo_arr = std::array<int, 3u>{geo[0], geo[1], geo[2]};

    if (true) {
        *handle = new gpu_psolver_bbfft(N_arr, geo_arr, *Q);
    } else {
        *handle = new gpu_psolver_onemath(N_arr, geo_arr, *Q);
    }
}
void gpu_psolver_destroy(gpu_psolver_t handle) { delete handle; }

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

#else

extern "C" {

void gpu_psolver_create(gpu_psolver_t *handle, const int N[3], const int geo[3]){ throw std::runtime_error("Calling gpu function without SYCL"); }
void gpu_psolver_destroy(gpu_psolver_t handle){ throw std::runtime_error("Calling gpu function without SYCL"); }
void gpu_psolver_execute(gpu_psolver_t handle, complex_t *d_data, complex_t *d_data2,
                         double const *d_kernel, double scal){ throw std::runtime_error("Calling gpu function without SYCL"); }
void gpu_psolver_execute_noplan(const int N[3], complex_t *d_data, complex_t *d_data2,
                                double const *d_kernel, const int geo[3], double scal){ throw std::runtime_error("Calling gpu function without SYCL"); }
}

#endif