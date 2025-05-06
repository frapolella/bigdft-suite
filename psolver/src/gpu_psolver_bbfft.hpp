///@file
///    Psolver: bbfft implementation
///@author
///    Copyright (C) 2025 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .

#ifndef GPU_PSOLVER_BBFFT_20250321_HPP
#define GPU_PSOLVER_BBFFT_20250321_HPP

#include "gpu_psolver.hpp"

#include <bbfft/plan.hpp>
#include <sycl/sycl.hpp>

#include <array>
#include <complex>
#include <memory>

struct gpu_psolver_bbfft : public gpu_psolver {
  public:
    gpu_psolver_bbfft(std::array<int, 3u> const &N, std::array<int, 3u> const &geo, sycl::queue q);

    auto get_workspace_size() -> workspace_size override;
    void set_kernel(double const *kernel) override;
    void set_preallocated(bool enabled) override;

    void execute(std::complex<double> *d_data, std::complex<double> *d_data2,
                 double const *d_kernel, double scal) override;

  private:
    struct multiply_user_data {
        double scal = 0.0;
        const double *d_kernel = nullptr;
    };

    auto kernel_length() -> std::size_t;

    std::shared_ptr<multiply_user_data> user_data_;
    std::array<int, 3u> N_;
    sycl::queue queue_;
    std::array<bbfft::plan<sycl::event>, 6> plan_;
    std::shared_ptr<double> kernel_;
};

#endif // GPU_PSOLVER_BBFFT_20250321_HPP
