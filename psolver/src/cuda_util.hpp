///@file
///    CUDA utilites such as error checking
///@author
///    Copyright (C) 2012-2021 BigDFT group
///    Copyright (C) 2022-2023 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .

#ifndef CUDA_UTIL_20250410_HPP
#define CUDA_UTIL_20250410_HPP

#include <cublas_v2.h>
#include <cufft.h>

const char *_cublasGetErrorString(cublasStatus_t error);
const char *_cufftGetErrorString(cufftResult error);

#define gpuErrchk(ans)                                                                             \
    { gpuAssert((ans), __FILE__, __LINE__); }
void gpuAssert(cudaError_t code, const char *file, int line, bool abort = true);

#define cufftErrchk(ans)                                                                           \
    { __cufftAssert((ans), __FILE__, __LINE__); }
void __cufftAssert(cufftResult code, const char *file, const int line, bool abort = true);

#define cublasErrchk(ans)                                                                          \
    { __cublasAssert((ans), __FILE__, __LINE__); }
void __cublasAssert(cublasStatus_t code, const char *file, const int line, bool abort = true);

#endif // CUDA_UTIL_20250410_HPP
