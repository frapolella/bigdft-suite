///@file
///    CUDA reduction kernels
///@author
///    Copyright (C) 2012-2021 BigDFT group
///    Copyright (C) 2022-2025 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .

#include <stdio.h>
#include "cufft.h"
#include "cuda.h"
#include "cublas_v2.h"
#include "cuda_runtime_api.h"
#include "config.h"
#include "cuda_util.hpp"

#define DOUBLE

#ifdef DOUBLE
#define Real double
#else
#define Real float
#endif

//#define TILE_DIM  8


extern cudaStream_t stream1;
extern cublasHandle_t handle1;
cudaDeviceProp* prop=NULL;


// create stream for kernel
extern "C" void FC_FUNC(cudacreatestream, CUDACREATESTREAM) (int* ierr) {
    *ierr = cudaStreamCreate(&stream1);
}

extern "C" void FC_FUNC(cudadestroystream, CUDADESTROYSTREAM) (int* ierr) {
    *ierr = cudaStreamDestroy(stream1);
}

// create stream for kernel
extern "C" void FC_FUNC(cudacreatecublashandle, CUDACREATECUBLASHANDLE) () {
    cublasErrchk(cublasCreate(&handle1));
}

extern "C" void FC_FUNC(cudadestroycublashandle, CUDADESTROYCUBLASHANDLE) () {
    cublasErrchk(cublasDestroy(handle1));
}

// set device memory
extern "C" void FC_FUNC_(send_and_pad_data, SEND_AND_PAD_DATA)(Real* h_data, Real **d_data, int* m1, int* m2, int*m3, int* md1, int*md2, int* md3){

    cudaMemsetAsync(*d_data, 0, *md1**md2**md3*sizeof(Real),stream1);
    cudaMemcpy3DParms cpyParms = {0};

    cpyParms.srcPtr = make_cudaPitchedPtr(h_data, ((size_t)*m1)*sizeof(Real), ((size_t)*m2), ((size_t)*m3));

    cpyParms.dstPtr = make_cudaPitchedPtr(*d_data, ((size_t)*md1)*sizeof(Real), ((size_t)*md2), ((size_t)*md3));

    cpyParms.extent = make_cudaExtent( ((size_t)*m1)*sizeof(Real),  ((size_t)*m3),  ((size_t)*m2));;
    cpyParms.kind = cudaMemcpyHostToDevice;

    cudaError_t status = cudaMemcpy3DAsync(&cpyParms,stream1);

    if(status != cudaSuccess){fprintf(stderr, "%s\n", cudaGetErrorString(status));}

}

// set device memory
extern "C" void FC_FUNC_(pad_data, PAD_DATA)(Real** h_data, Real **d_data, int* m1, int* m2, int*m3, int* md1, int*md2, int* md3){

    cudaMemsetAsync(*d_data, 0, *md1**md2**md3*sizeof(Real),stream1);
    cudaMemcpy3DParms cpyParms = {0};

    cpyParms.srcPtr = make_cudaPitchedPtr(*h_data, ((size_t)*m1)*sizeof(Real), ((size_t)*m2), ((size_t)*m3));

    cpyParms.dstPtr = make_cudaPitchedPtr(*d_data, ((size_t)*md1)*sizeof(Real), ((size_t)*md2), ((size_t)*md3));

    cpyParms.extent = make_cudaExtent( ((size_t)*m1)*sizeof(Real),  ((size_t)*m3),  ((size_t)*m2));;
    cpyParms.kind = cudaMemcpyDeviceToDevice;

    cudaError_t status = cudaMemcpy3DAsync(&cpyParms,stream1);

    if(status != cudaSuccess){fprintf(stderr, "%s\n", cudaGetErrorString(status));}
}


// set device memory
extern "C" void FC_FUNC_(unpad_data, UNPAD_DATA)(Real** h_data, Real **d_data, int* m1, int* m2, int*m3, int* md1, int*md2, int* md3){

    cudaMemcpy3DParms cpyParms = {0};

    cpyParms.dstPtr = make_cudaPitchedPtr(*h_data, ((size_t)*m1)*sizeof(Real), ((size_t)*m2), ((size_t)*m3));

    cpyParms.srcPtr = make_cudaPitchedPtr(*d_data, ((size_t)*md1)*sizeof(Real), ((size_t)*md2), ((size_t)*md3));

    cpyParms.extent = make_cudaExtent( ((size_t)*m1)*sizeof(Real),  ((size_t)*m3),  ((size_t)*m2));;
    cpyParms.kind = cudaMemcpyDeviceToDevice;

    cudaError_t status = cudaMemcpy3DAsync(&cpyParms,stream1);

    if(status != cudaSuccess) {
        fprintf(stderr, "%s\n", cudaGetErrorString(status));
    }

}



// determine which method can be used for allocating data on the GPU
// for now, only valid for 1 MPI process/GPU
extern "C" void FC_FUNC_(cuda_estimate_memory_needs_cu, CUDA_ESTIMATE_MEMORY_NEEDS_CU)(int* iproc, int *N,int *geo, size_t* plansSize, size_t* maxPlanSize, size_t* freeSize, size_t* totalSize) {

    size_t workSize=0;//, maxPlanSize=0, plansSize=0, kernelSize=0, PCGRedSize=0;

    int NX = N[0];
    int NY = N[1];
    int NZ = N[2];
    //int geo1 = geo[0];
    int geo2 = geo[1];
    int geo3 = geo[2];

    int ysize = NY/2 + geo2 * NY/2;
    int zsize = NZ/2 + geo3 * NZ/2;

    //only the first MPI process of the group needs the GPU
    if(*iproc==0){
        //size of the cuFFT plans
        // --- Using cufftEstimate1d
        cufftErrchk(cufftEstimate1d(NX, CUFFT_D2Z, ysize*zsize, &workSize));
        // printf("cufftEstimate1d worksize 1 = %lu\n",workSize);
        *plansSize+=workSize;
        *maxPlanSize=workSize;
        cufftErrchk(cufftEstimate1d(NX, CUFFT_Z2D, ysize*zsize, &workSize));
        // printf("cufftEstimate1d worksize 2 = %lu\n",workSize);
        *plansSize+=workSize;
        *maxPlanSize=std::max(*maxPlanSize,workSize);
        cufftErrchk(cufftEstimate1d(NY, CUFFT_Z2Z, (NX/2+1)*zsize, &workSize));
        // printf("cufftEstimate1d worksize 3 = %lu\n",workSize);
        *plansSize+=workSize;
        *maxPlanSize=std::max(*maxPlanSize,workSize);
        cufftErrchk(cufftEstimate1d(NZ, CUFFT_Z2Z, (NX/2+1)*NY, &workSize));
        // printf("cufftEstimate1d worksize 4 = %lu\n",workSize);
        *plansSize+=workSize;
        *maxPlanSize=std::max(*maxPlanSize,workSize);
        // printf("workSize = %lu\n",plansSize);
    }
        // this method could be more precise, but actually seems to answer the same
        //// --- Using cufftGetSize1d
        //   cufftHandle plan;
        //   cufftCreate(&plan);
        //   cufftGetSize1d(plan, NX, CUFFT_D2Z, ysize*zsize, &workSize);
        //   printf("cufftGetSize1d worksize 1 = %lu\n",workSize);
        //   cufftGetSize1d(plan, NX, CUFFT_Z2D, ysize*zsize, &workSize);
        //   printf("cufftGetSize1d worksize 2 = %lu\n",workSize);
        //   cufftGetSize1d(plan, NY, CUFFT_Z2Z, (NX/2+1)*zsize, &workSize);
        //   printf("cufftGetSize1d worksize 3 = %lu\n",workSize);
        //   cufftGetSize1d(plan, NZ, CUFFT_Z2Z, (NX/2+1)*NY, &workSize);
        //   printf("cufftGetSize1d worksize 4 = %lu\n",workSize);

    gpuErrchk(cudaMemGetInfo(freeSize,totalSize));

}

//Specialization of the computation part for each reduction kernel.
//the kern1_red itself is useless as it is the same for all 3 reductions
//keeping it, as we may want to use another someday

typedef void(*comp_and_red_op)(int, Real*, Real*, Real*, Real*, Real*, Real*, Real*, Real*, Real*, Real*, Real*, Real*, Real*);
typedef void(*red_op)(int, Real*, Real*, Real*, Real*, Real*, Real*, Real*, Real*, Real*, Real*, Real*, Real*, Real*);

__device__
void kern1_comp_and_red (int i , Real* p_GPU, Real* q_GPU, Real* r_GPU, Real* x_GPU, Real* z_GPU, Real* corr_GPU, Real* oneoeps_GPU, Real* alpha_GPU, Real* beta_GPU, Real* beta0_GPU, Real* kappa_GPU, Real* g_odata, Real* sum){
    Real zeta=z_GPU[i]*oneoeps_GPU[i];
    z_GPU[i]=zeta;
    *sum+= (r_GPU[i]*zeta);
}

__device__
void kern1_red (int i , Real* p_GPU, Real* q_GPU, Real* r_GPU, Real* x_GPU, Real* z_GPU, Real* corr_GPU, Real* oneoeps_GPU, Real* alpha_GPU, Real* beta_GPU, Real* beta0_GPU, Real* kappa_GPU, Real* g_odata, Real* sum){
    *sum+= (g_odata[i]);
}


__device__
void kern2_comp_and_red (int i , Real* p_GPU, Real* q_GPU, Real* r_GPU, Real* x_GPU, Real* z_GPU, Real* corr_GPU, Real* oneoeps_GPU, Real* alpha_GPU, Real* beta_GPU, Real* beta0_GPU, Real* kappa_GPU, Real* g_odata, Real* sum){
    Real zeta=z_GPU[i];
    Real pval = zeta+(*beta_GPU / *beta0_GPU)*p_GPU[i];
    Real qval = zeta*corr_GPU[i]+r_GPU[i]+(*beta_GPU / *beta0_GPU)*q_GPU[i];
    p_GPU[i] = pval;
    q_GPU[i] = qval;
    *sum+= (pval*qval);
}

__device__
void kern3_comp_and_red (int i , Real* p_GPU, Real* q_GPU, Real* r_GPU, Real* x_GPU, Real* z_GPU, Real* corr_GPU, Real* oneoeps_GPU, Real* alpha_GPU, Real* beta_GPU, Real* beta0_GPU, Real* kappa_GPU, Real* g_odata, Real* sum){
    x_GPU[i] = x_GPU[i] + *alpha_GPU*p_GPU[i];
    r_GPU[i] = r_GPU[i] - *alpha_GPU*q_GPU[i];
    z_GPU[i] = r_GPU[i] * oneoeps_GPU[i];
    *sum+=(r_GPU[i]*r_GPU[i]);
}

__device__
void kern_finalize_and_red (int i , Real* zf_GPU, Real* rho_GPU, Real* , Real* , Real* , Real* , Real* , Real* , Real* , Real* , Real*, Real* , Real* sum){
    Real pt =zf_GPU[i];
    *sum+= (rho_GPU[i]*pt);
    rho_GPU[i]=pt;
}

__device__
void kern_finalize_and_red_sumpion (int i , Real* zf_GPU, Real* rho_GPU, Real* pot_ionGPU, Real* , Real* , Real* , Real* , Real* , Real* , Real* , Real*, Real* , Real* sum){
    Real pt =zf_GPU[i];
    *sum+= (rho_GPU[i]*pt);
    rho_GPU[i]=pt+pot_ionGPU[i];
}


//helper functions for the reduction (reduction taken from NVIDIA cuda samples)
template<class T>
struct SharedMemory
{
    __device__ inline operator       T *()
    {
        extern __shared__ int __smem[];
        return (T *)__smem;
    }

    __device__ inline operator const T *() const
    {
        extern __shared__ int __smem[];
        return (T *)__smem;
    }
};
// specialize for double to avoid unaligned memory
// access compile errors
template<>
struct SharedMemory<double>
{
    __device__ inline operator       double *()
    {
        extern __shared__ double __smem_d[];
        return (double *)__smem_d;
    }

    __device__ inline operator const double *() const
    {
        extern __shared__ double __smem_d[];
        return (double *)__smem_d;
    }
};



/*actual kernel call for the reduction, that is specialized with 2 template
subkernels, one for computation, the other for specific reduction part.
Result is written in g_odata array in GPU memory. So this must be called several
times to actually reduce to a single element.
*/
template <unsigned int blockSize, bool nIsPow2, comp_and_red_op op1, red_op op2>
__global__ void
reduce_kernel(int n, int reduceOnly, Real* p_GPU, Real* q_GPU, Real* r_GPU, Real* x_GPU, Real* z_GPU, Real* corr_GPU, Real* oneoeps_GPU, Real* alpha_GPU, Real* beta_GPU, Real* beta0_GPU, Real* kappa_GPU, Real* g_odata)
{
    Real *sdata = SharedMemory<Real>();

    // perform first level of reduction,
    // reading from global memory, writing to shared memory
    unsigned int tid = threadIdx.x;
    unsigned int i = blockIdx.x*blockSize*2 + threadIdx.x;
    unsigned int gridSize = blockSize*2*gridDim.x;

    Real mySum = 0;
    // we reduce multiple elements per thread.  The number is determined by the
    // number of active thread blocks (via gridDim).  More blocks will result
    // in a larger gridSize and therefore fewer elements per thread
    while (i < n)
    {
    if(!reduceOnly){
        op1 (i , p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, g_odata, &mySum);
        // ensure we don't read out of bounds -- this is optimized away for powerOf2 sized arrays
        if (nIsPow2 || i + blockSize < n){
            op1 (i + blockSize, p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, g_odata, &mySum);
        }
    }else{

        //subsequent calls to the kernel after the first one don't have to perform
        // the computations
        op2 (i, p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, g_odata, &mySum);

        // ensure we don't read out of bounds -- this is optimized away for powerOf2 sized arrays
        if (nIsPow2 || i + blockSize < n)
            op2 (i + blockSize, p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, g_odata, &mySum);
    }

        i += gridSize;
    }

    // each thread puts its local sum into shared memory
    sdata[tid] = mySum;
    __syncthreads();


    // do reduction in shared mem
    if ((blockSize >= 512) && (tid < 256))
    {
        sdata[tid] = mySum = mySum + sdata[tid + 256];
    }

    __syncthreads();

    if ((blockSize >= 256) &&(tid < 128))
    {
            sdata[tid] = mySum = mySum + sdata[tid + 128];
    }

     __syncthreads();

    if ((blockSize >= 128) && (tid <  64))
    {
       sdata[tid] = mySum = mySum + sdata[tid +  64];
    }

    __syncthreads();

#if (__CUDA_ARCH__ >= 300 )
    if ( tid < 32 )
    {
        // Fetch final intermediate sum from 2nd warp
        if (blockSize >=  64) mySum += sdata[tid + 32];
        // Reduce final warp using shuffle
        for (int offset = warpSize/2; offset > 0; offset /= 2)
        {
            //mySum += __shfl_down(mySum, offset);
            mySum += __shfl_down_sync(0xFFFFFFFF, mySum, offset);
        }
    }
#else
    // fully unroll reduction within a single warp
    if ((blockSize >=  64) && (tid < 32))
    {
        sdata[tid] = mySum = mySum + sdata[tid + 32];
    }

    __syncthreads();

    if ((blockSize >=  32) && (tid < 16))
    {
        sdata[tid] = mySum = mySum + sdata[tid + 16];
    }

    __syncthreads();

    if ((blockSize >=  16) && (tid <  8))
    {
        sdata[tid] = mySum = mySum + sdata[tid +  8];
    }

    __syncthreads();

    if ((blockSize >=   8) && (tid <  4))
    {
        sdata[tid] = mySum = mySum + sdata[tid +  4];
    }

    __syncthreads();

    if ((blockSize >=   4) && (tid <  2))
    {
        sdata[tid] = mySum = mySum + sdata[tid +  2];
    }

    __syncthreads();

    if ((blockSize >=   2) && ( tid <  1))
    {
        sdata[tid] = mySum = mySum + sdata[tid +  1];
    }

    __syncthreads();
#endif

    // write result for this block to global mem
    if (tid == 0) g_odata[blockIdx.x] = mySum;
}


//wrapper for templated kernel
template <comp_and_red_op op1, red_op op2>
void reduce_step(int s, int threads, int blocks, int reduceOnly,  Real* p_GPU, Real* q_GPU, Real* r_GPU, Real* x_GPU, Real* z_GPU, Real* corr_GPU, Real* oneoeps_GPU, Real* alpha_GPU, Real* beta_GPU, Real* beta0_GPU, Real* kappa_GPU, Real* d_odata){
    //TODO : 2D
    dim3 dimBlock(threads, 1, 1);
    dim3 dimGrid(blocks, 1, 1);
    int smemSize = (threads <= 32) ? 2 * threads * sizeof(Real) : threads * sizeof(Real);

    if (((s&(s-1))==0))//pow2
    {
        switch (threads)
        {
            case 512:
                reduce_kernel<512, true, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
            case 256:
                reduce_kernel<256, true, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;

            case 128:
                reduce_kernel<128, true, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
            case 64:
                reduce_kernel<64, true, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
            case 32:
                reduce_kernel<32, true, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
            case 16:
                reduce_kernel<16, true, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
            case  8:
                reduce_kernel<8, true, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
            case  4:
                reduce_kernel<4, true, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
            case  2:
                reduce_kernel<2, true, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
            case  1:
                reduce_kernel<1, true, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
        }
    }
    else
    {
        switch (threads)
        {
            case 512:
                reduce_kernel<512, false, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
            case 256:
                reduce_kernel<256, false, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
            case 128:
                reduce_kernel<128, false, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
            case 64:
                reduce_kernel<64, false, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
            case 32:
                reduce_kernel<32, false, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
            case 16:
                reduce_kernel<16, false, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
            case  8:
                reduce_kernel<8, false, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
            case  4:
                reduce_kernel<4, false, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
            case  2:
                reduce_kernel<2, false, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
            case  1:
                reduce_kernel<1, false, op1, op2><<< dimGrid, dimBlock, smemSize, stream1 >>>(s, reduceOnly,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
                break;
        }
    }

//gpuErrchk( cudaPeekAtLastError() );
//gpuErrchk( cudaDeviceSynchronize() );

}

static unsigned int nextPow2(unsigned int x)
{
    --x;
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    return ++x;
}

/*this performs some calculations to chose the size of the blocks we want to use
for reduction, while limiting their number for efficiency purposes, as each kernel
 will handle several elements in this version (see last version of reduction in
reduction sample code from Nvidia)
*/
template <comp_and_red_op op1, red_op op2>
void apply_reduction(int n,
          Real* p_GPU, Real* q_GPU, Real* r_GPU, Real* x_GPU, Real* z_GPU, Real* corr_GPU, Real* oneoeps_GPU, Real* alpha_GPU, Real* beta_GPU, Real* beta0_GPU, Real* kappa_GPU,Real* d_odata, Real* result, int retrieve) {
    int maxThreads=256;
    int maxBlocks=64;
    int blocks=0;
    int threads=0;

    //get device capability, to avoid block/grid size excceed the upbound
    if(prop == NULL){
      prop=(cudaDeviceProp*)malloc(sizeof(cudaDeviceProp));
      int device;
      cudaGetDevice(&device);
      cudaGetDeviceProperties(prop, device);
    }
    threads = (n < maxThreads*2) ? nextPow2((n + 1)/ 2) : maxThreads;
    blocks = (n + (threads * 2 - 1)) / (threads * 2);

    if ((Real)threads*blocks > (Real)prop->maxGridSize[0] * prop->maxThreadsPerBlock)
    {
        printf("n is too large, please choose a smaller number!\n");
    }

    if (blocks > prop->maxGridSize[0])
    {
        printf("Grid size <%d> excceeds the device capability <%d>, set block size as %d (original %d)\n",
               blocks, prop->maxGridSize[0], threads*2, threads);

        blocks /= 2;
        threads *= 2;
    }

    //we will only use maxblocks blocks, and make each thread work on more data
    blocks = min(maxBlocks, blocks);


//    Real *d_odata = NULL;
//    cudaMalloc((void **) &d_odata, blocks*sizeof(Real));
//    gpuErrchk( cudaPeekAtLastError() );
    //first reduction
    //cudaDeviceSynchronize();
    reduce_step<op1, op2>(n, threads, blocks, 0,  p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);

    gpuErrchk( cudaPeekAtLastError() );

    int s=blocks;
    //loop and perform as many reductions steps as necessary
    while (s > 1)
    {
        threads = (s < maxThreads*2) ? nextPow2((s + 1)/ 2) : maxThreads;
        blocks = (s + (threads * 2 - 1)) / (threads * 2);
        if (blocks > prop->maxGridSize[0])
        {
            printf("Grid size <%d> excceeds the device capability <%d>, set block size as %d (original %d)\n",
            blocks, prop->maxGridSize[0], threads*2, threads);

            blocks /= 2;
            threads *= 2;
        }
        blocks = min(maxBlocks, blocks);

        reduce_step<op1, op2>(s, threads, blocks, 1, p_GPU, q_GPU, r_GPU, x_GPU, z_GPU, corr_GPU, oneoeps_GPU, alpha_GPU, beta_GPU, beta0_GPU, kappa_GPU, d_odata);
        gpuErrchk( cudaPeekAtLastError() );
        s = (s + (threads*2-1)) / (threads*2);
    }
  if(retrieve != 0){
    cudaMemcpyAsync(result, d_odata, sizeof(Real), cudaMemcpyDeviceToHost,stream1);
  }else{
  gpuErrchk( cudaPeekAtLastError() );
    //for this one the value will be kept on the card, accumulation will be performed later
    cudaMemcpyAsync(result, d_odata, sizeof(Real), cudaMemcpyDeviceToDevice,stream1);
  }
  gpuErrchk( cudaPeekAtLastError() );
//  cudaFree(d_odata);
}

//these will be called from fortran, and apply the reduction with the right subkernels

extern "C" void FC_FUNC_(first_reduction_kernel, FIRST_REDUCTION_KERNEL)(int* n1, int* n23,
          Real** p_GPU, Real** q_GPU, Real** r_GPU, Real** x_GPU, Real** z_GPU, Real** corr_GPU, Real** oneoeps_GPU, Real** alpha_GPU, Real** beta_GPU, Real** beta0_GPU, Real** kappa_GPU, Real** d_odata, Real* result) {

    int n=(*n1) * (*n23);
    apply_reduction<kern1_comp_and_red, kern1_red>(n, *p_GPU, *q_GPU, *r_GPU, *x_GPU, *z_GPU, *corr_GPU, *oneoeps_GPU, *alpha_GPU, *beta_GPU, *beta0_GPU, *kappa_GPU, *d_odata, result,1);

}

extern "C" void FC_FUNC_(second_reduction_kernel, SECOND_REDUCTION_KERNEL)(int* n1, int* n23,
          Real** p_GPU, Real** q_GPU, Real** r_GPU, Real** x_GPU, Real** z_GPU, Real** corr_GPU, Real** oneoeps_GPU, Real** alpha_GPU, Real** beta_GPU, Real** beta0_GPU, Real** kappa_GPU, Real** d_odata, Real* result) {

    int n=(*n1) * (*n23);
    apply_reduction<kern2_comp_and_red, kern1_red>(n, *p_GPU, *q_GPU, *r_GPU, *x_GPU, *z_GPU, *corr_GPU, *oneoeps_GPU, *alpha_GPU, *beta_GPU, *beta0_GPU, *kappa_GPU, *d_odata, result,1);

}

extern "C" void FC_FUNC_(third_reduction_kernel, THIRD_REDUCTION_KERNEL)(int* n1, int* n23,
          Real** p_GPU, Real** q_GPU, Real** r_GPU, Real** x_GPU, Real** z_GPU, Real** corr_GPU, Real** oneoeps_GPU, Real** alpha_GPU, Real** beta_GPU, Real** beta0_GPU, Real** kappa_GPU, Real** d_odata, Real* result) {

    int n=(*n1) * (*n23);
    apply_reduction<kern3_comp_and_red, kern1_red>(n, *p_GPU, *q_GPU, *r_GPU, *x_GPU, *z_GPU, *corr_GPU, *oneoeps_GPU, *alpha_GPU, *beta_GPU, *beta0_GPU, *kappa_GPU, *d_odata, result,1);

}

extern "C" void FC_FUNC_(finalize_reduction_kernel, FINALIZE_REDUCTION_KERNEL)(int* sumpion, int* n1, int* n23,int* m1, int* m23,
          Real** zf_GPU, Real** rho_GPU, Real** pot_ion_GPU, Real** d_odata, Real** oncard_result, Real* result,int* retrieve) {

    int n=(*n1) * (*n23);
    if(!*sumpion)
        apply_reduction<kern_finalize_and_red, kern1_red>(n, *zf_GPU, *rho_GPU, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, *d_odata, *retrieve == 1 ? result : *oncard_result,*retrieve);
    else
        apply_reduction<kern_finalize_and_red_sumpion, kern1_red>(n, *zf_GPU, *rho_GPU, *pot_ion_GPU, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, *d_odata, *retrieve == 1 ? result : *oncard_result,*retrieve);

}


__global__ void pre_computation_kernel(int nx, int ny, int nz,  Real *rho, Real *data1, int shift1,Real *data2,int shift2, Real hfac) {

    int tj = threadIdx.x;
    int td = blockDim.x;

    int blockData = (nx*ny*nz)/(gridDim.x*gridDim.y);

    int jj = (blockIdx.y*gridDim.x + blockIdx.x)*blockData;

    for (int k=0; k<blockData/td; k++) {
        int idx =jj + tj+ k*td;
        rho[idx] =  hfac*data1[idx+shift1]*data2[idx+shift2];
    }

}

extern "C" void FC_FUNC_(gpu_pre_computation,GPU_PRE_COMPUTATION)(int* NX_p, int* NY_p, int* NZ_p, Real** rho_GPU, Real** data1_GPU, int* shift1, Real** data2_GPU, int* shift2, Real* hfac){
//    !$omp parallel do default(shared) private(i)
//    do i=1,ndim
//      rp_ij(i)=hfac*phi1%data(i+shift1)*phi2%data(i+shift2)
//    end do
//    !$omp end parallel do

    int NX = *NX_p;
    int NY = *NY_p;
    int NZ = *NZ_p;

    // scale kernel paramters
    int nThreads = NX;
    dim3 nBlocks(NY,NZ,1);
    pre_computation_kernel<<<nBlocks, nThreads, 0, stream1>>>(NX,NY,NZ,*rho_GPU, *data1_GPU,*shift1,*data2_GPU,*shift2,*hfac);
    // cudaDeviceSynchronize();
    // gpuErrchk( cudaPeekAtLastError() );
}

__global__ void post_computation_kernel(int nx, int ny, int nz,  Real *rho, Real *data1, int shift1,Real *data2,int shift2, Real hfac) {

    int tj = threadIdx.x;
    int td = blockDim.x;

    int blockData = (nx*ny*nz)/(gridDim.x*gridDim.y);

    int jj = (blockIdx.y*gridDim.x + blockIdx.x)*blockData;

    for (int k=0; k<blockData/td; k++) {
        int idx =jj + tj+ k*td;
        data1[idx+shift1] = data1[idx+shift1] + hfac*rho[idx]*data2[idx+shift2];
    }

}

extern "C" void FC_FUNC_(gpu_post_computation,GPU_POST_COMPUTATION)(int* NX_p, int* NY_p, int* NZ_p, Real** rho_GPU, Real** data1_GPU, int* shift1, Real** data2_GPU, int* shift2, Real* hfac){
//  do i=1,ndim
//    phi1%res(i+shift1_res)=phi1%res(i+shift1_res)+hfac1*rp_ij(i)*phi2%data(i+shift2)
//  end do
    int NX = *NX_p;
    int NY = *NY_p;
    int NZ = *NZ_p;

    // scale kernel paramters
    int nThreads = NX;
    dim3 nBlocks(NY,NZ,1);

    post_computation_kernel<<<nBlocks, nThreads, 0, stream1>>>(NX,NY,NZ,*rho_GPU, *data1_GPU,*shift1,*data2_GPU,*shift2,*hfac);

    //  cudaDeviceSynchronize();
    // gpuErrchk( cudaPeekAtLastError() );
}

__global__ void accumulate_eexctX_kernel(Real* ehart_GPU, Real* eexctX_GPU, Real hfac) {

    if(threadIdx.x==0) {
        *eexctX_GPU=*eexctX_GPU+*ehart_GPU*hfac;
    }
}


extern "C" void FC_FUNC_(gpu_accumulate_eexctx,GPU_ACCUMULATE_EEXCTX)(Real** ehart_GPU, Real** eexctX_GPU, Real* hfac){

    accumulate_eexctX_kernel<<<1, 1, 0, stream1>>>(*ehart_GPU, *eexctX_GPU,*hfac);

    //  cudaDeviceSynchronize();
    // gpuErrchk( cudaPeekAtLastError() );
}
