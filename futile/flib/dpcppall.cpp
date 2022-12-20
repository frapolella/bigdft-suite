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


//Check if we use the Intel SYCL (DPCPP) compiler.
//If not, the functions are not going to do anything
#ifdef __INTEL_LLVM_COMPILER 
    #ifdef SYCL_LANGUAGE_VERSION
        #define USE_DPCPP
    #endif
#endif


#ifdef USE_DPCPP
#include <sycl/sycl.hpp>
#endif
#include <iostream>
#include <exception>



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
extern "C" void dpcpp_malloc_device();



//////////////////////////DEFINITIONS OF SYCL FUNCTIONS BELOW THIS//////////////
