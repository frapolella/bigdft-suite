///@file
///    Psolver base class
///@author
///    Copyright (C) 2025 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .

#ifndef GPU_PSOLVER_20250320_HPP
#define GPU_PSOLVER_20250320_HPP

#include <complex>

struct gpu_psolver {
  public:
    virtual ~gpu_psolver() = default;
    virtual void set_kernel(double const *kernel) = 0;
    virtual void execute(std::complex<double> *d_data, std::complex<double> *d_data2,
                         double const *d_kernel, double scal) = 0;
};

#endif // GPU_PSOLVER_20250320_HPP
