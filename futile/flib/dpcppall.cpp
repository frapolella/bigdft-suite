///@file
///    File which implements dpcpp (sycl) functionalities equivalent to 
///    cudall.cu file.
///    Note that all functions should start with 'dpcpp'.
///    Also note that iso_c_binding is used on these functions, i.e., 
///    no trailing underscores are utilized in the function names.
///    Note that the current interface is the same as the cuda (cudall.cu)
///    interfaces (giving everything by reference). In the future, this may 
///    be changed to have arguments by value as well.
///@author
///    Copyright (C) 2022 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .
///    Last changed by Christoph Bauinger



#include <sycl/sycl.hpp>
#include <dpct/dpct.hpp>
#include <dpct/blas_utils.hpp> //required for the dpct::get_Value
#include <oneapi/mkl.hpp>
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
extern "C" void dpcpp_malloc(int const * const __restrict__ nelems, 
    double ** __restrict__ d_data, int * const __restrict__ ierr);
extern "C" void dpcpp_memset(double ** __restrict__ d_data, 
    int const * const __restrict__ value, int const * const __restrict__ nelems,
    int * const __restrict__ ierr);
extern "C" void dpcpp_free(double ** __restrict__ d_data);
extern "C" void dpcpp_HtoD(int const * const __restrict__ nelems, 
    double const * const __restrict__ h_data, double ** __restrict__ d_data);
extern "C" void dpcpp_DtoD(int const * const __restrict__ nelems, 
    double** __restrict__ dest_data, double ** __restrict__ send_data);
extern "C" void dpcpp_DtoH(int const * const __restrict__ nelems, 
    double * const __restrict__ h_data, double ** __restrict__ d_data);
extern "C" void dpcpp_get_mem_info(size_t* const __restrict__ freeSize, 
    size_t* const __restrict__ totalSize);
extern "C" void dpcpp_poisson_daxpy(int const * const __restrict__ size, 
    double const * const __restrict__ alpha, 
    double** __restrict__ d_x, int const * const __restrict__ facx, 
    double ** __restrict__ d_y, int const * const __restrict__ facy,
    int const * const __restrict__ offset_y);
extern "C" void dpcpp_getdevicecount(int * const __restrict__ num_devices);
extern "C" void dpcpp_setdevice(int const * const __restrict__ device);




//////////////////////////DEFINITIONS OF SYCL FUNCTIONS BELOW THIS//////////////

///Function equivalent to cuda 'synchronize' function
void dpcpp_synchronize() 
{
    Q.wait();
}


///Function equivalent to cudamalloc function for device allocations
void dpcpp_malloc(int const * const __restrict__ nelems, 
    double ** __restrict__ d_data, int * const __restrict__ ierr)
{
    try
    {
        (*d_data) = sycl::malloc_device<double>((*nelems), Q);
    }
    catch (...)
    {
        *ierr = 1;
    }
}


///Function equivalent to cudamemset
void dpcpp_memset(double ** __restrict__ d_data, 
    int const * const __restrict__ value, int const * const __restrict__ nelems, 
    int * const __restrict__ ierr)
{
    try
    {
        Q.memset((void*)(*d_data), *value, sizeof(double) * (*nelems));
    }
    catch (...)
    {
        *ierr = 1;
    }
}


///Function equivalent to cudafree
void dpcpp_free(double ** __restrict__ d_data)
{
    sycl::free(*d_data, Q);
}


///Function equivalent to reset_gpu_data
void dpcpp_HtoD(int const * const __restrict__ nelems, 
    double const * const __restrict__ h_data, double ** __restrict__ d_data)
{
    Q.memcpy(*d_data, h_data, (*nelems)*sizeof(double));
}


///Function equivalent to copy_gpu_data
void dpcpp_DtoD(int const * const __restrict__ nelems, 
    double** __restrict__ dest_data, double ** __restrict__ send_data)
{
    Q.memcpy(*dest_data, *send_data, (*nelems)*sizeof(double));
}


///Function equivalent to get_gpu_data
void dpcpp_DtoH(int const * const __restrict__ nelems, 
    double * const __restrict__ h_data, double ** __restrict__ d_data)
{
    Q.memcpy(h_data, *d_data, (*nelems)*sizeof(double));
}


///Function equivalent to cuda_get_mem_info
///ATTENTION: using intel sycl extension for free memory.
///If this moves to SYCL standard, change sycl::ext::intel::info::device::free_memory
///to sycl::info::device::free_memory
void dpcpp_get_mem_info(size_t* const __restrict__ freeSize, 
    size_t* const __restrict__ totalSize)
{
    *totalSize = Q.get_device().get_info<sycl::info::device::global_mem_size>();
    *freeSize = Q.get_device().get_info<sycl::ext::intel::info::device::free_memory>();
}


///Function equivalent of poisson_cublas_daxpy. Should call onemkl equivalent.
void dpcpp_poisson_daxpy(int const * const __restrict__ size, 
    double const * const __restrict__ alpha, 
    double** __restrict__ d_x, int const * const __restrict__ facx, 
    double ** __restrict__ d_y, int const * const __restrict__ facy,
    int const * const __restrict__ offset_y)
{
    oneapi::mkl::blas::column_major::axpy(
        Q, *size, dpct::get_value(alpha, Q), *d_x,
                    *facx, *d_y + *offset_y, *facy);
}


///Function equivalent to cudagetdevicecount
void dpcpp_getdevicecount(int * const __restrict__ num_devices)
{
    auto P = sycl::platform(sycl::gpu_selector_v);
    *num_devices = P.get_devices(sycl::info::device_type::gpu).size();
    if ((*num_devices) == 0) throw std::runtime_error("No GPU for DPC++ version available.");
}


///Function equivalent to cudasetdevice. 
///This function generates the sycl queue used for all the other operations.
///Note that in cuda, the stream and device needs to fit together but are chosen/created
///independently. In DPC++ we only need one queue.
///ATTENTION: right now I am using an in-order queue as equivalent to the stream in cuda
void dpcpp_setdevice(int const * const __restrict__ device)
{
    auto P = sycl::platform(sycl::gpu_selector_v);
    auto RootDevices = P.get_devices(sycl::info::device_type::gpu);
    Q = sycl::queue(RootDevices[*device], handle_async_error, sycl::property::queue::in_order());
}
