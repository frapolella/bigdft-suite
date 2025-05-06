///@file
///    Psolver: cufft implementation
///@author
///    Copyright (C) 2025 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .

#ifndef GPU_PSOLVER_CUFFT_20250410_HPP
#define GPU_PSOLVER_CUFFT_20250410_HPP

#include "gpu_psolver.hpp"

#include <cuda_runtime_api.h>
#include <cufft.h>

#include <array>
#include <complex>
#include <cstddef>

struct gpu_psolver_cufft : public gpu_psolver {
  public:
    gpu_psolver_cufft(std::array<int, 3u> const &N, std::array<int, 3u> const &geo,
                      cudaStream_t stream1);
    ~gpu_psolver_cufft();

    gpu_psolver_cufft(gpu_psolver_cufft const &other) = delete;
    gpu_psolver_cufft(gpu_psolver_cufft &&other) = delete;
    gpu_psolver_cufft &operator=(gpu_psolver_cufft const &other) = delete;
    gpu_psolver_cufft &operator=(gpu_psolver_cufft &&other) = delete;

    auto get_workspace_size() -> workspace_size override;
    void set_kernel(double const *kernel) override;
    void set_preallocated(bool enabled) override;

    void execute(std::complex<double> *d_data, std::complex<double> *d_data2,
                 double const *d_kernel, double scal) override;

  private:
    auto kernel_bytes() -> std::size_t;

    std::array<int, 3u> N_, geo_;
    cudaStream_t stream_;
    std::array<cufftHandle, 4u> plan_;
    double *kernel_ = nullptr;
    void *workspace_ = nullptr;
    std::size_t workspace_bytes_ = 0;
};

#endif // GPU_PSOLVER_CUFFT_20250410_HPP
