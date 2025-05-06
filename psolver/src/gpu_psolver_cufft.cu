///@file
///    File which implements FFT solver via cuFFT
///@author
///    Copyright (C) 2012-2021 BigDFT group
///    Copyright (C) 2022-2023 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .

#include "gpu_psolver_cufft.hpp"
#include "cuda_util.hpp"
#include "scope_guard.hpp"

#include <algorithm>
#include <utility>

#define TILE_DIM  8

// transpose
template <typename T>
__global__ void transpose(T *idata, T *odata,
        int width, int height)
{
    __shared__ T tile[TILE_DIM][TILE_DIM+1];

    int xIndex = blockIdx.x * TILE_DIM + threadIdx.x;
    int yIndex = blockIdx.y * TILE_DIM + threadIdx.y;
    int index_in = xIndex + (yIndex)*(width);
    int xIndex1 = blockIdx.y * TILE_DIM + threadIdx.x;
    int yIndex1 = blockIdx.x * TILE_DIM + threadIdx.y;
    int index_out = xIndex1 + (yIndex1)*height;

    if (xIndex < width && yIndex < height)
        tile[threadIdx.y][threadIdx.x] = idata[index_in];
        __syncthreads();

    if (xIndex1 < height && yIndex1 < width) {
        odata[index_out] = tile[threadIdx.x][threadIdx.y];
    }
}

// transpose together with spread operation
__global__ void transpose_spread(cufftDoubleComplex *idata, cufftDoubleComplex *odata,
	int width, int height, int bign_h)
{
    __shared__ cufftDoubleComplex tile[TILE_DIM][TILE_DIM+1];

    int xIndex = blockIdx.x * TILE_DIM + threadIdx.x;
    int yIndex = blockIdx.y * TILE_DIM + threadIdx.y;
    int index_in = xIndex + (yIndex)*(width);
    int xIndex1 = blockIdx.y * TILE_DIM + threadIdx.x;
    int yIndex1 = blockIdx.x * TILE_DIM + threadIdx.y;
    int index_out = xIndex1 + (yIndex1)*height;
    int div = index_out / bign_h;
    int mod = index_out % bign_h;
    index_out = div * (bign_h << 1) + mod+bign_h;
    int plus = -bign_h;

    if (xIndex < width && yIndex < height)
        tile[threadIdx.y][threadIdx.x] = idata[index_in];

    __syncthreads();

    if (xIndex1 < height && yIndex1 < width) {
        odata[index_out] = tile[threadIdx.x][threadIdx.y];
        odata[index_out + plus] = make_double2(0., 0.);
    }
}

// transpose together with inverse spread operation
__global__ void transpose_spread_i(cufftDoubleComplex *idata, cufftDoubleComplex *odata,
        int width, int height, int bign_h)
{
    __shared__ cufftDoubleComplex tile[TILE_DIM][TILE_DIM+1];

    int xIndex = blockIdx.x * TILE_DIM + threadIdx.x;
    int yIndex = blockIdx.y * TILE_DIM + threadIdx.y;
    int index_in = xIndex + (yIndex)*(width);
    int xIndex1 = blockIdx.y * TILE_DIM + threadIdx.x;
    int yIndex1 = blockIdx.x * TILE_DIM + threadIdx.y;
    int index_out = xIndex1 + (yIndex1)*height;
    int div = index_in / bign_h;
    int mod = index_in % bign_h;
    index_in = div * (bign_h << 1) + mod;

    if (xIndex < width && yIndex < height)
        tile[threadIdx.y][threadIdx.x] = idata[index_in];

    __syncthreads();

    if (xIndex1 < height && yIndex1 < width)
        odata[index_out] = tile[threadIdx.x][threadIdx.y];
}

// spread operation
__global__ void spread(double* src, unsigned int spitch, double* dst, unsigned int dpitch)
{
    unsigned int bid = blockIdx.y * gridDim.x + blockIdx.x;
    unsigned int tid = threadIdx.x;

    double res = (tid >= spitch) ? src[bid * spitch + tid-spitch] : 0.0;
    if( tid < dpitch) {
        dst[bid * dpitch + tid] = res;
    }
}

// inverse spread operation
__global__ void spread_i(double* src, unsigned int spitch, double* dst, unsigned int dpitch)
{
    unsigned int bid = blockIdx.y * gridDim.x + blockIdx.x;
    unsigned int tid = threadIdx.x;

    double res = src[bid * dpitch + tid];
    if( tid < dpitch) dst[bid * spitch + tid] = res;
}

// multiply with potential
__global__ void multiply_kernel(int nx, int ny, int nz, cufftDoubleComplex *d_data, const double *d_kernel, double scal) {

    int tj = threadIdx.x;
    int td = blockDim.x;

    int blockData = (nx*ny*nz)/(gridDim.x*gridDim.y);

    int jj = (blockIdx.y*gridDim.x + blockIdx.x)*blockData;

    for (int k=0; k<blockData/td; k++) {
        d_data[jj + tj+ k*td].x *= d_kernel[jj + tj+ k*td]*scal;
        d_data[jj + tj+ k*td].y *= d_kernel[jj + tj+ k*td]*scal;
    }

}

// /************ 3D Poisson Solver for general boundary *************/

gpu_psolver_cufft::gpu_psolver_cufft(std::array<int, 3u> const &N, std::array<int, 3u> const &geo,
                                     cudaStream_t stream1)
    : N_(N), geo_(geo), stream_(stream1) {
    int NX = N[0];
    int NY = N[1];
    int NZ = N[2];

    //int geo1 = geo[0];
    int geo2 = geo[1];
    int geo3 = geo[2];

    int n1d[3]= {1, 1, 1};

    int ysize = NY/2 + geo2 * NY/2;
    int zsize = NZ/2 + geo3 * NZ/2;

    for (auto& p : plan_) {
        cufftErrchk(cufftCreate(&p));
        cufftErrchk(cufftSetAutoAllocation(p, 0));
    }

    size_t work_size = 0;
    workspace_bytes_ = 0;

    n1d[0] = NX;
    cufftErrchk(cufftMakePlanMany(plan_[0],  1, n1d,
                NULL, 1, NX,
                NULL, 1, NX, CUFFT_D2Z, ysize*zsize, &work_size));
    cufftSetStream(plan_[0], stream_);
    workspace_bytes_ = std::max(workspace_bytes_, work_size);

    cufftErrchk(cufftMakePlanMany(plan_[1],  1, n1d,
                NULL, 1, NX,
                NULL, 1, NX, CUFFT_Z2D, ysize*zsize, &work_size));
    cufftSetStream(plan_[1], stream_);
    workspace_bytes_ = std::max(workspace_bytes_, work_size);

    n1d[0] = NY;
    cufftErrchk(cufftMakePlanMany(plan_[2],  1, n1d,
                NULL, 1, NY,
                NULL, 1, NY, CUFFT_Z2Z, (NX/2+1)*zsize, &work_size));
    cufftSetStream(plan_[2], stream_);
    workspace_bytes_ = std::max(workspace_bytes_, work_size);

    n1d[0] = NZ;
    cufftErrchk(cufftMakePlanMany(plan_[3],  1, n1d,
                NULL, 1, NZ,
                NULL, 1, NZ, CUFFT_Z2Z, (NX/2+1)*NY, &work_size));
    cufftSetStream(plan_[3], stream_);
    workspace_bytes_ = std::max(workspace_bytes_, work_size);
}

gpu_psolver_cufft::~gpu_psolver_cufft() {
    cudaFree(kernel_);
    cudaFree(workspace_);
    for (auto& plan : plan_) {
        cufftDestroy(plan);
    }
}

auto gpu_psolver_cufft::kernel_bytes() -> std::size_t {
    const auto n0 = N_[0] / 2 + 1;
    return n0 * N_[1] * N_[2] * sizeof(double);
}

auto gpu_psolver_cufft::get_workspace_size() -> workspace_size {
    const std::size_t min_bytes = kernel_bytes();
    return {min_bytes, min_bytes + workspace_bytes_};
}

void gpu_psolver_cufft::set_kernel(double const *kernel) {
    const std::size_t size = kernel_bytes();
    if (!kernel_) {
        gpuErrchk(cudaMalloc(&kernel_, size));
    }

    double *tmp;
    gpuErrchk(cudaMalloc(&tmp, size));
    gpuErrchk(cudaMemcpyAsync(tmp, kernel, size, cudaMemcpyHostToDevice, stream_));

    const auto n0 = N_[0] / 2 + 1;
    const std::size_t width = n0 * N_[1];
    const std::size_t height = N_[2];
    dim3 grid(1 + (width - 1) / TILE_DIM, 1 + (height - 1) / TILE_DIM, 1);
    dim3 threads(TILE_DIM, TILE_DIM, 1);
    transpose<<<grid, threads, 0, stream_>>>(tmp, kernel_, width, height);

    gpuErrchk(cudaStreamSynchronize(stream_));
    gpuErrchk(cudaFree(tmp));
}

void gpu_psolver_cufft::set_preallocated(bool enabled) {
    if (enabled) {
        if (!workspace_) {
            gpuErrchk(cudaMalloc(&workspace_, workspace_bytes_));
            for (auto& p : plan_) {
                cufftErrchk(cufftSetWorkArea(p, workspace_));
            }
        }
    } else {
        if (workspace_) {
            for (auto& p : plan_) {
                cufftErrchk(cufftSetWorkArea(p, nullptr));
            }
            gpuErrchk(cudaFree(workspace_));
            workspace_ = nullptr;
        }
    }
}

void gpu_psolver_cufft::execute(std::complex<double> *d_data, std::complex<double> *d_data2,
                                double const *d_kernel, double scal) {
    // Safe preallocation state
    const bool is_preallocated = bool(workspace_);
    // Allocate workspace
    set_preallocated(true);
    // Reset preallocated to initial state after the function is finished
    auto guard = scope_guard([&] { set_preallocated(is_preallocated); });

    d_kernel = kernel_;

    int NX = N_[0];
    int NY = N_[1];
    int NZ = N_[2];

    int geo1 = geo_[0];
    int geo2 = geo_[1];
    int geo3 = geo_[2];

    int ysize=NY/2+geo2*NY/2;
    int zsize=NZ/2+geo3*NZ/2;

    // transpose kernel parameters
    dim3 grid((NX/2+1+TILE_DIM-1)/TILE_DIM,(ysize*zsize+TILE_DIM-1)/TILE_DIM,1);
    dim3 threads(TILE_DIM,TILE_DIM,1);

    // spread kernel parameters
    dim3 nblocks(zsize,ysize,1);

    // multiply kernel paramters
    int nThreads = NX/2+1;
    dim3 nBlocks(NZ,NY,1);

    cufftDoubleComplex* dst = reinterpret_cast<cufftDoubleComplex*>(d_data);
    cufftDoubleComplex* src = reinterpret_cast<cufftDoubleComplex*>(d_data2);

    // X transform

    if (geo1==0) {
        std::swap(src, dst);
        spread<<<nblocks, NX, 0, stream_>>>((double*)src, NX/2, (double*)dst, NX);
    }

    cufftErrchk(cufftExecD2Z(plan_[0], (double*)dst, src));

    if (geo2==0) {
        transpose_spread <<< grid, threads, 0, stream_ >>>(src, dst,NX/2+1,ysize*zsize,NY/2);
    } else {
        transpose <<< grid, threads, 0, stream_ >>>(src, dst,NX/2+1,ysize*zsize);
    }

    // Y transform
    cufftErrchk(cufftExecZ2Z(plan_[2], dst, src, CUFFT_FORWARD));

    // Z transform, on entire cube
    grid.x = (NY+TILE_DIM-1)/TILE_DIM;
    grid.y = ((NX/2+1)*zsize+TILE_DIM-1)/TILE_DIM;

    if (geo3==0) {
        transpose_spread <<< grid, threads, 0, stream_ >>>(src,dst,NY,(NX/2+1)*NZ/2,NZ/2);
    } else {
        transpose <<< grid, threads, 0, stream_ >>>(src, dst,NY,(NX/2+1)*NZ);
    }

    cufftErrchk(cufftExecZ2Z(plan_[3], dst, src, CUFFT_FORWARD));

    // multiply with kernel

    multiply_kernel<<<nBlocks, nThreads, 0, stream_>>>(NX/2+1,NY,NZ,src,d_kernel,scal);

    // inverse transform

    // Z transform, on entire cube
    cufftErrchk(cufftExecZ2Z(plan_[3], src, dst, CUFFT_INVERSE));

    grid.x = (zsize*(NX/2+1)+TILE_DIM-1)/TILE_DIM;
    grid.y = (NY+TILE_DIM-1)/TILE_DIM;

    if (geo3==0) {
        transpose_spread_i <<< grid, threads, 0, stream_ >>>(dst, src,NZ/2*(NX/2+1),NY,NZ/2);
    } else {
        transpose <<< grid, threads, 0, stream_ >>>(dst, src,NZ*(NX/2+1),NY);
    }

    // Y transform

    cufftErrchk(cufftExecZ2Z(plan_[2], src, dst, CUFFT_INVERSE));

    grid.x = (ysize*zsize+TILE_DIM-1)/TILE_DIM;
    grid.y = (NX/2+1+TILE_DIM-1)/TILE_DIM;

    if (geo2==0) {
        transpose_spread_i <<< grid, threads, 0, stream_ >>>(dst, src,ysize*zsize,NX/2+1, NY/2);
    } else
        transpose <<< grid, threads, 0, stream_ >>>(dst, src,ysize*zsize,NX/2+1);

    // X transform

    cufftErrchk(cufftExecZ2D(plan_[1], src, (double*)dst));

    nblocks.x=zsize;
    nblocks.y=ysize;
    if (geo1==0) {
        spread_i<<<nblocks, NX/2, 0, stream_>>>((double*)dst,NX/2, (double*)src, NX);
    }
}
