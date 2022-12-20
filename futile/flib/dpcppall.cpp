///@file
///    File which implements dpcpp (sycl) functionalities equivalent to 
///    cudall.cu file.
///    Note that all functions should start with 'dpcpp'.
///    Also note that iso_c_binding is used on these functions, i.e., 
///    no trailing underscores are utilized in the function names.
///@author
///    Copyright (C) 2022 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .
///    Last changed by Christoph Bauinger



#include <sycl/sycl.hpp>
#include <iostream>
#include <exception>



sycl::queue Q;

// Our simple asynchronous handler function taken from James Reinders, 
// "Mastering DPC++ for Programming of Heterogeneous Systems using C++ and SYCL" 
auto handle_async_error = [](sycl::exception_list elist) {
    for (auto &e : elist) {
        try{ std::rethrow_exception(e); }
        catch ( sycl::exception& e ) {
            std::cout << "ASYNC EXCEPTION!!\n";
            std::cout << e.what() << "\n";
        }
    }
};


//put all the functions as 'extern "C" here'
extern "C" void dpcpp_synchronize(); 
extern "C" void dpcpp_malloc(int* nelems, double **d_data);
extern "C" void dpcpp_memset(double **d_data, int* value, int* nelems);
extern "C" void dpcpp_free(double **d_data);
extern "C" void dpcpp_HtoD(int *nelems, double* h_data, double **d_data);
extern "C" void dpcpp_DtoD(int *nelems, double** dest_data, double **send_data);
extern "C" void dpcpp_DtoH(int *nelems, double *h_data, double **d_data);
extern "C" void dpcpp_get_mem_info(size_t* freeSize, size_t* totalSize);
extern "C" void dpcpp_poisson_daxpy(int *size, const double* alpha, double** d_x,int* facx, double ** d_y, int* facy,int* offset_y);
extern "C" void dpcpp_getdevicecount(int* num_devices);
extern "C" void dpcpp_setdevice(int* device);




//////////////////////////DEFINITIONS OF SYCL FUNCTIONS BELOW THIS//////////////

///Function equivalent to cuda 'synchronize' function
void dpcpp_synchronize() 
{
    Q.wait();
}


///Function equivalent to cudamalloc function
void dpcpp_malloc(int* nelems, double **d_data)
{
    (*d_data) = sycl::malloc_device<double>((*nelems), Q);
}


///Function equivalent to cudamemset
void dpcpp_memset(double **d_data, int* value, int* nelems)
{
    Q.memset((void*)(*d_data), *value, *nelems);
}


///Function equivalent to cudafree
void dpcpp_free(double **d_data)
{
    sycl::free(*d_data, Q);
}


///Function equivalent to reset_gpu_data
void dpcpp_HtoD(int *nelems, double* h_data, double **d_data)
{
    Q.memcpy(*d_data, h_data, (*nelems)*sizeof(double));
}


///Function equivalent to copy_gpu_data
void dpcpp_DtoD(int *nelems, double** dest_data, double **send_data)
{
    Q.memcpy(*dest_data, *send_data, (*nelems)*sizeof(double));
}


///Function equivalent to get_gpu_data
void dpcpp_DtoH(int *nelems, double *h_data, double **d_data)
{
    Q.memcpy(h_data, *d_data, (*nelems)*sizeof(double));
}


///Function equivalent to cuda_get_mem_info
///ATTENTION: we assume the device is free and set freeSize = totalSize.
void dpcpp_get_mem_info(size_t* freeSize, size_t* totalSize)
{
    *totalSize = Q.get_device().get_info<sycl::info::device::global_mem_size>();
    *freeSize = *totalSize; ///ATTENTION: we assume that the device is empty.
}

// // set device memory
// extern "C" void FC_FUNC_(poisson_cublas_daxpy, POISSON_CUBLAS_DAXPY)(int *size, const double* alpha, Real** d_x,int* facx, Real ** d_y, int* facy,int* offset_y){

//   cublasSetStream(handle1, stream1);
//   cublasErrchk(cublasDaxpy(handle1,*size,alpha,*d_x,*facx,*d_y+*offset_y,*facy));
// //  gpuErrchk( cudaPeekAtLastError() );
// }
///Function equivalent of poisson_cublas_daxpy. Should call onemkl equivalent.
void dpcpp_poisson_daxpy(int *size, const double* alpha, double** d_x,int* facx, double ** d_y, int* facy,int* offset_y)
{

}


///Function equivalent to cudagetdevicecount
void dpcpp_getdevicecount(int* num_devices)
{
    auto P = sycl::platform(sycl::gpu_selector_v);
    *num_devices = P.get_devices(sycl::info::device_type::gpu).size();
    if ((*num_devices) == 0) throw std::runtime_error("No GPU for DPC++ version available.")
}


///Function equivalent to cudasetdevice. 
///This function generates the sycl queue used for all the other operations.
///Note that in cuda, the stream and device needs to fit together but are chosen/created
///independently. In DPC++ we only need one queue.
///ATTENTION: right now I am using an in-order queue as equivalent to the stream in cuda
void dpcpp_setdevice(int* device)
{
    auto P = sycl::platform(sycl::gpu_selector_v);
    auto RootDevices = P.get_devices(sycl::info::device_type::gpu);
    Q = sycl::queue(RootDevices[*device], handle_async_error, sycl::property::queue::in_order);
}
