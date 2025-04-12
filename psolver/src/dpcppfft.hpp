///@file
///    Common definitions for dpcpp code
///@author
///    Copyright (C) 2022-2025 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .

#ifndef DPCPPFFT_20250205_HPP
#define DPCPPFFT_20250205_HPP

#include <sycl/sycl.hpp>

#define Complex sycl::double2

extern sycl::queue *Q;

#endif // DPCPPFFT_20250205_HPP
