///@file
///    File which implements FFT solver via the Double-Batched FFT Library
///    Note that all functions should start with 'dpcpp'.
///    Also note that iso_c_binding is used on these functions, i.e.,
///    no trailing underscores are utilized in the function names.
///@author
///    Copyright (C) 2022-2025 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .

#include <config.h>
// only compile sycl code if the correct compiler is used
#ifdef HAVE_ONEMATH

#include "dpcppfft.hpp"

#include <oneapi/math.hpp>

namespace dfti = oneapi::math::dft;

using math_descriptor_real = dfti::descriptor<dfti::precision::DOUBLE, dfti::domain::REAL>;
using math_descriptor_complex = dfti::descriptor<dfti::precision::DOUBLE, dfti::domain::COMPLEX>;

extern "C" {
void dpcpp_get_mem_info(size_t *const __restrict__ freeSize, size_t *const __restrict__ totalSize);
void dpcpp_estimate_memory_needs(const int iproc, const int N[3], const int geo[3],
                                 size_t *const plansSize, size_t *const maxPlanSize,
                                 size_t *const freeSize, size_t *const totalSize);
}

/// Function equivalent to cuda_estimate_memory_needs_cu
/// determine which method can be used for allocating data on the GPU
/// for now, only valid for 1 MPI process/GPU
void dpcpp_estimate_memory_needs(const int iproc, const int N[3], const int geo[3],
                                 size_t *const plansSize, size_t *const maxPlanSize,
                                 size_t *const freeSize,
                                 size_t *const totalSize) // make sure the fixed size stuff works
{

#ifdef __INTEL_MKL__
    const auto estimate_size_r2c = [](int N, int howmany) {
        auto plan = math_descriptor_real(N);
        plan.set_value(dfti::config_param::NUMBER_OF_TRANSFORMS, howmany);
        plan.set_value(dfti::config_param::PLACEMENT, dfti::config_value::NOT_INPLACE);
        plan.set_value(dfti::config_param::FWD_DISTANCE, N);
        plan.set_value(dfti::config_param::BWD_DISTANCE, N / 2 + 1);
        std::int64_t estimate = 0;
        plan.get_value(dfti::config_param::WORKSPACE_ESTIMATE_BYTES, &estimate);
        return estimate;
    };
    const auto estimate_size_c2c = [](int N, int howmany) {
        auto plan = math_descriptor_complex(N);
        plan.set_value(dfti::config_param::NUMBER_OF_TRANSFORMS, howmany);
        plan.set_value(dfti::config_param::PLACEMENT, dfti::config_value::NOT_INPLACE);
        plan.set_value(dfti::config_param::FWD_DISTANCE, N);
        plan.set_value(dfti::config_param::BWD_DISTANCE, N);
        std::int64_t estimate = 0;
        plan.get_value(dfti::config_param::WORKSPACE_ESTIMATE_BYTES, &estimate);
        return estimate;
    };

    try {
        size_t workSize = 0;

        const int NX = N[0];
        const int NY = N[1];
        const int NZ = N[2];
        // const int geo1 = geo[0];
        const int geo2 = geo[1];
        const int geo3 = geo[2];

        const int ysize = NY / 2 + geo2 * NY / 2;
        const int zsize = NZ / 2 + geo3 * NZ / 2;

        // only the first MPI process of the group needs the GPU
        if (iproc == 0) {
            workSize = estimate_size_r2c(NX, ysize * zsize);

            *plansSize += workSize;
            *maxPlanSize = workSize;

            workSize = estimate_size_c2c(NY, (NX / 2 + 1) * zsize);

            *plansSize += workSize;
            *maxPlanSize = std::max(*maxPlanSize, workSize);

            workSize = estimate_size_c2c(NY, (NX / 2 + 1) * NY);

            *plansSize += workSize;
            *maxPlanSize = std::max(*maxPlanSize, workSize);
        }
#else
    try {

        *maxPlanSize = 0;

#endif

        dpcpp_get_mem_info(freeSize, totalSize); // CB: not sure this is going to work
    } catch (sycl::exception &e) {
        std::cout << "SYCL exception (dpcpp_get_mem_info): " << e.what() << std::endl;
        exit(1);
    } catch (std::exception &e) {
        std::cout << "SYCL exception (dpcpp_get_mem_info): " << e.what() << std::endl;
        exit(1);
    }
}

#else

#include <complex>
#include <stdexcept>

using Complex = std::complex<double>;

extern "C" {
void dpcpp_estimate_memory_needs(const int iproc, const int N[3], const int geo[3],
                                 size_t *const plansSize, size_t *const maxPlanSize,
                                 size_t *const freeSize, size_t *const totalSize) {
    throw std::runtime_error("Calling dpc++ function but code was not compiled with dpc++.");
}
}
#endif
