///@file
///    Psolver: onemath implementation
///@author
///    Copyright (C) 2025 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .

#ifndef GPU_PSOLVER_ONEMATH_20250320_HPP
#define GPU_PSOLVER_ONEMATH_20250320_HPP

#include "gpu_psolver.hpp"

#include <oneapi/math.hpp>
#include <sycl/sycl.hpp>

#include <array>
#include <complex>
#include <memory>

using onemath_descriptor_real = oneapi::math::dft::descriptor<oneapi::math::dft::precision::DOUBLE,
                                                             oneapi::math::dft::domain::REAL>;
using onemath_descriptor_complex = oneapi::math::dft::descriptor<oneapi::math::dft::precision::DOUBLE,
                                                                oneapi::math::dft::domain::COMPLEX>;

struct gpu_psolver_onemath : public gpu_psolver {
  public:
    gpu_psolver_onemath(std::array<int, 3u> const &N, std::array<int, 3u> const &geo,
                        sycl::queue q);

    void set_kernel(double const *kernel) override;
    void execute(std::complex<double> *d_data, std::complex<double> *d_data2,
                 double const *d_kernel, double scal) override;

  private:
    onemath_descriptor_real plan0_;
    onemath_descriptor_complex plan1_, plan2_;
    std::array<int, 3u> N_, geo_;
    sycl::queue queue_;
    std::shared_ptr<double> kernel_;
};

#endif // GPU_PSOLVER_ONEMATH_20250320_HPP
