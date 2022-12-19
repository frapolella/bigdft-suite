!> @file
!!  In this file, we define utility interface functions for gpu memory 
!!  operations which choose the correct function to call at runtime based 
!!  on an input parameter (igpu), where igpu == 1 is CUDA, and igpu == 2 is omp

!! @author
!!    Copyright (C) 2002-2017 BigDFT group  (LG)<br/>
!!    This file is distributed under the terms of the
!!    GNU General Public License, see ~/COPYING file
!!    or http://www.gnu.org/copyleft/gpl.txt .
!!    Christoph Bauinger



module gpu_utils_interfaces
    use f_precisions, only: f_address, f_double
    use dictionaries, only: f_err_throw
    use iso_c_binding
    implicit none
    private

    public :: reset_gpu_data_interface, get_gpu_data_interface
    public :: pad_data_interface, unpad_data_interface
    public :: copy_gpu_data_interface
    public :: gpumalloc_interface, gpufree_interface, gpumemset_interface
    public :: finalize_reduction_kernel_interface
    public :: gpu_3d_psolver_plangeneral_interface, gpu_3d_psolver_general_interface
    public :: gpucreatestream_interface, gpudestroystream_interface
    public :: gpucreateblashandle_interface, gpudestroyblashandle_interface
    public :: synchronize_interface
    public :: destroyfftplan_interface
    public :: gpugetdevicecount_interface, gpusetdevice_interface
    public :: gpu_get_mem_info_interface, gpu_estimate_memory_needs_interface
    public :: gpu_pre_computation_interface, gpu_post_computation_interface
    public :: gpu_accumulate_eexctX_interface


    !> generic function for 1d and 2d arrays. Fine since we only move the pointer through
    interface reset_gpu_data_interface
        module procedure reset_gpu_data_interface_1d_v1, reset_gpu_data_interface_1d_v2, reset_gpu_data_interface_2d
    end interface reset_gpu_data_interface

    !> generic function for 1d and 2d arrays. Fine since we only move the pointer through 
    interface get_gpu_data_interface
        module procedure get_gpu_data_interface_0d_v1,get_gpu_data_interface_1d_v1, get_gpu_data_interface_1d_v2, get_gpu_data_interface_2d
    end interface get_gpu_data_interface

    interface gpufree_interface
        module procedure gpufree_interface_v1, gpufree_interface_v2
    end interface gpufree_interface

    interface gpumalloc_interface
        module procedure gpumalloc_interface_v1, gpumalloc_interface_v2
    end interface gpumalloc_interface

    interface gpumemset_interface
        module procedure gpumemset_interface_v1, gpumemset_interface_v2
    end interface gpumemset_interface

    interface copy_gpu_data_interface
        module procedure copy_gpu_data_interface_v1, copy_gpu_data_interface_v2
    end interface copy_gpu_data_interface


contains


    !> GPU interface to the reset_gpu_data function specialized for 1d host arrays
    subroutine reset_gpu_data_interface_1d_v1(igpu, sync, nelems, h_data, d_data)
        implicit none
        integer, intent(in) :: nelems, igpu
        logical, intent(in) :: sync
        real(f_double), dimension(:), intent(in) :: h_data
        integer(f_address), intent(in) :: d_data


        if (igpu == 1) then
            call reset_gpu_data(nelems, h_data, d_data)
            if (sync) call synchronize()
        else if (igpu == 2) then 
            print *, "*Calling reset_gpu_data_interface"
        else
            call f_err_throw('reset_gpu_data_interface called with invalid value of igpu')
        end if
    end subroutine reset_gpu_data_interface_1d_v1


    !> GPU interface to the reset_gpu_data function specialized for 1d host arrays
    subroutine reset_gpu_data_interface_1d_v2(igpu, sync, nelems, h_data, d_data)
        implicit none
        integer, intent(in) :: nelems, igpu
        logical, intent(in) :: sync
        real(f_double), dimension(:), intent(in) :: h_data
        type(c_ptr), intent(in) :: d_data


        if (igpu == 1) then
            call reset_gpu_data(nelems, h_data, d_data)
            if (sync) call synchronize()
        else if (igpu == 2) then 
            print *, "*Calling reset_gpu_data_interface"
        else
            call f_err_throw('reset_gpu_data_interface called with invalid value of igpu')
        end if
    end subroutine reset_gpu_data_interface_1d_v2


    !> GPU interface to the reset_gpu_data function specialized for 2d host arrays
    subroutine reset_gpu_data_interface_2d(igpu, sync, nelems, h_data, d_data)
        implicit none
        integer, intent(in) :: nelems, igpu
        logical, intent(in) :: sync
        real(f_double), dimension(:, :), intent(in) :: h_data
        integer(f_address), intent(in) :: d_data


        if (igpu == 1) then
            call reset_gpu_data(nelems, h_data, d_data)
            if (sync) call synchronize()
        else if (igpu == 2) then 
            print *, "*Calling reset_gpu_data_interface"
        else
            call f_err_throw('reset_gpu_data_interface called with invalid value of igpu')
        end if
    end subroutine reset_gpu_data_interface_2d


    !> GPU interface to the pad_data function
    subroutine pad_data_interface(igpu, sync, h_data, d_data, m1, m2, m3, md1, md2, md3)
        implicit none
        integer, intent(in) :: igpu, m1, m2, m3, md1, md2, md3
        logical, intent(in) :: sync
        integer(f_address), intent(in) :: h_data, d_data


        if (igpu == 1) then !cuda case
            call pad_data(h_data, d_data, m1, m2, m3, md1, md2, md3)
            if (sync) call synchronize()
        else if (igpu == 2) then !omp offload case
            print *, "*Calling pad_data_interface"
        else
            call f_err_throw('pad_data_interface called with invalid value of igpu')
        end if
    end subroutine pad_data_interface


    !> GPU interface to the unpad_data function
    subroutine unpad_data_interface(igpu, sync, d_data1, d_data2, m1, m2, m3, md1, md2, md3)
        implicit none
        integer, intent(in) :: igpu, m1, m2, m3, md1, md2, md3
        logical, intent(in) :: sync
        integer(f_address), intent(in) :: d_data1, d_data2


        if (igpu == 1) then !cuda case
            call unpad_data(d_data1, d_data2, m1, m2, m3, md1, md2, md3)
            if (sync) call synchronize()
        else if (igpu == 2) then !omp offload case
            print *, "*Calling unpad_data_interface"
        else
            call f_err_throw('unpad_data_interface called with invalid value of igpu')
        end if
    end subroutine unpad_data_interface


    !> GPU interface to the get_gpu_data function specialized for 1d host arrays
    subroutine get_gpu_data_interface_0d_v1(igpu, sync, nelems, h_data, d_data)
        implicit none
        integer, intent(in) :: igpu, nelems
        logical, intent(in) :: sync
        real(f_double), intent(inout) :: h_data
        integer(f_address), intent(in) :: d_data


        if (igpu == 1) then !cuda case
            call get_gpu_data(nelems, h_data, d_data)
            if (sync) call synchronize()
        else if (igpu == 2) then !omp offload case
            print *, "*Calling get_gpu_data_interface"
        else
            call f_err_throw('get_gpu_data_interface called with invalid value of igpu')
        end if
    end subroutine get_gpu_data_interface_0d_v1


    !> GPU interface to the get_gpu_data function specialized for 1d host arrays
    subroutine get_gpu_data_interface_1d_v1(igpu, sync, nelems, h_data, d_data)
        implicit none
        integer, intent(in) :: igpu, nelems
        logical, intent(in) :: sync
        real(f_double), dimension(:), intent(inout) :: h_data
        integer(f_address), intent(in) :: d_data


        if (igpu == 1) then !cuda case
            call get_gpu_data(nelems, h_data, d_data)
            if (sync) call synchronize()
        else if (igpu == 2) then !omp offload case
            print *, "*Calling get_gpu_data_interface"
        else
            call f_err_throw('get_gpu_data_interface called with invalid value of igpu')
        end if
    end subroutine get_gpu_data_interface_1d_v1


    !> GPU interface to the get_gpu_data function specialized for 1d host arrays
    subroutine get_gpu_data_interface_1d_v2(igpu, sync, nelems, h_data, d_data)
        implicit none
        integer, intent(in) :: igpu, nelems
        logical, intent(in) :: sync
        real(f_double), dimension(:), intent(inout) :: h_data
        type(c_ptr), intent(in) :: d_data


        if (igpu == 1) then !cuda case
            call get_gpu_data(nelems, h_data, d_data)
            if (sync) call synchronize()
        else if (igpu == 2) then !omp offload case
            print *, "*Calling get_gpu_data_interface"
        else
            call f_err_throw('get_gpu_data_interface called with invalid value of igpu')
        end if
    end subroutine get_gpu_data_interface_1d_v2


    !> GPU interface to the get_gpu_data function specialized for 2d host arrays
    subroutine get_gpu_data_interface_2d(igpu, sync, nelems, h_data, d_data)
        implicit none
        integer, intent(in) :: igpu, nelems
        logical, intent(in) :: sync
        real(f_double), dimension(:, :), intent(inout) :: h_data
        integer(f_address), intent(in) :: d_data


        if (igpu == 1) then !cuda case
            call get_gpu_data(nelems, h_data, d_data)
            if (sync) call synchronize()
        else if (igpu == 2) then !omp offload case
            print *, "*Calling get_gpu_data_interface"
        else
            call f_err_throw('get_gpu_data_interface called with invalid value of igpu')
        end if
    end subroutine get_gpu_data_interface_2d


    !> interface for gpu data copying
    subroutine copy_gpu_data_interface_v1(igpu, nelems, dest_data, send_data)
        implicit none
        integer, intent(in) :: igpu, nelems
        integer(f_address), intent(in) :: dest_data, send_data

        if (igpu == 1) then !cuda case
            call copy_gpu_data(nelems, dest_data, send_data)
        else if (igpu == 2) then !omp offload case
            print *, "*Calling copy_gpu_data_interface"
        else
            call f_err_throw('copy_gpu_data_interface called with invalid value of igpu')
        end if
    end subroutine copy_gpu_data_interface_v1


    !> interface for gpu data copying
    subroutine copy_gpu_data_interface_v2(igpu, nelems, dest_data, send_data)
        implicit none
        integer, intent(in) :: igpu, nelems
        type(c_ptr), intent(in) :: dest_data, send_data

        if (igpu == 1) then !cuda case
            call copy_gpu_data(nelems, dest_data, send_data)
        else if (igpu == 2) then !omp offload case
            print *, "*Calling copy_gpu_data_interface"
        else
            call f_err_throw('copy_gpu_data_interface called with invalid value of igpu')
        end if
    end subroutine copy_gpu_data_interface_v2


    !> GPU interface to the cudamalloc function
    subroutine gpumalloc_interface_v1(igpu, nelems, d_data)
        implicit none
        integer, intent(in) :: igpu, nelems
        integer(f_address), intent(in) :: d_data
        integer :: i_stat


        if (igpu == 1) then !cuda case
            call cudamalloc(nelems, d_data, i_stat)
        else if (igpu == 2) then !then omp case
            print *, "*Calling gpumalloc_interface"
        else
            call f_err_throw('gpumalloc_interface called with invalid value of igpu')
        end if

        if (i_stat /= 0) call f_err_throw('Error in gpumalloc_interface')
    end subroutine gpumalloc_interface_v1


    !> GPU interface to the cudamalloc function
    subroutine gpumalloc_interface_v2(igpu, nelems, d_data)
        implicit none
        integer, intent(in) :: igpu, nelems
        type(c_ptr), intent(in) :: d_data
        integer :: i_stat


        if (igpu == 1) then !cuda case
            call cudamalloc(nelems, d_data, i_stat)
        else if (igpu == 2) then !then omp case
            print *, "*Calling gpumalloc_interface"
        else
            call f_err_throw('gpumalloc_interface called with invalid value of igpu')
        end if

        if (i_stat /= 0) call f_err_throw('Error in gpumalloc_interface')
    end subroutine gpumalloc_interface_v2


    !> GPU interface to the cudafree function
    subroutine gpufree_interface_v1(igpu, d_data)
        implicit none
        integer, intent(in) :: igpu
        integer(f_address), intent(in) :: d_data


        if (igpu == 1) then !cuda case
            call cudafree(d_data)
        else if (igpu == 2) then !then omp case
            print *, "*Calling gpumalloc_interface"
        else
            call f_err_throw('gpumalloc_interface called with invalid value of igpu')
        end if
    end subroutine gpufree_interface_v1


    !> GPU interface to the cudafree function
    subroutine gpufree_interface_v2(igpu, d_data)
        implicit none
        integer, intent(in) :: igpu
        type(c_ptr), intent(in) :: d_data


        if (igpu == 1) then !cuda case
            call cudafree(d_data)
        else if (igpu == 2) then !then omp case
            print *, "*Calling gpumalloc_interface"
        else
            call f_err_throw('gpumalloc_interface called with invalid value of igpu')
        end if
    end subroutine gpufree_interface_v2


    !> GPU interface to the cudamemset function
    subroutine gpumemset_interface_v1(igpu, d_data, value, nelems)
        implicit none
        integer, intent(in) :: igpu, value, nelems
        integer(f_address), intent(in) :: d_data
        integer :: i_stat


        if (igpu == 1) then !cuda case
            call cudamemset(d_data, value, nelems, i_stat)
        else if (igpu == 2) then !then omp case
            print *, "*Calling gpumemset_interface"
        else
            call f_err_throw('gpumemset_interface called with invalid value of igpu')
        end if

        if (i_stat /= 0) call f_err_throw('Error in gpumemset_interface')
    end subroutine gpumemset_interface_v1


    !> GPU interface to the cudamemset function
    subroutine gpumemset_interface_v2(igpu, d_data, value, nelems)
        implicit none
        integer, intent(in) :: igpu, value, nelems
        type(c_ptr), intent(in) :: d_data
        integer :: i_stat


        if (igpu == 1) then !cuda case
            call cudamemset(d_data, value, nelems, i_stat)
        else if (igpu == 2) then !then omp case
            print *, "*Calling gpumemset_interface"
        else
            call f_err_throw('gpumemset_interface called with invalid value of igpu')
        end if

        if (i_stat /= 0) call f_err_throw('Error in gpumemset_interface')
    end subroutine gpumemset_interface_v2


    !> GPU interface to the finalize_reduction_kernel function
    subroutine finalize_reduction_kernel_interface(igpu,sumpion,n1,n23,m1,m23,&
            zf_GPU,rho_GPU,pot_ion_GPU,d_odata,oncard_result,result,retrieve)
        implicit none
        integer, intent(in) :: igpu,n1,n23,m1,m23,retrieve
        logical, intent(in) :: sumpion
        integer(f_address), intent(in) :: zf_GPU,rho_GPU,pot_ion_GPU,d_odata,oncard_result
        real(f_double), intent(inout) :: result

        if (igpu == 1) then !cuda case
            call finalize_reduction_kernel(sumpion,n1,n23,m1,m23,zf_GPU,rho_GPU,&
                pot_ion_GPU,d_odata,oncard_result,result,retrieve)
        else if (igpu == 2) then !then omp case
            print *, "*Calling finalize_reduction_kernel_interface"
        else
            call f_err_throw('finalize_reduction_kernel_interface called with invalid value of igpu')
        end if
    end subroutine finalize_reduction_kernel_interface


    !> GPU interface for the 3d psolver 
    subroutine gpu_3d_psolver_plangeneral_interface(igpu, N, d_data, d_data2,&
            d_kernel, geo, scal_p)
        implicit none
        integer, intent(in) :: igpu
        integer, dimension(3), intent(in) :: N, geo
        integer(f_address) :: d_data, d_data2, d_kernel
        real(f_double) :: scal_p


        if (igpu == 1) then !cuda case
            call cuda_3d_psolver_plangeneral(N, d_data, d_data2, d_kernel, geo, scal_p)
        else if (igpu == 2) then !omp case
            print *, "*Calling gpu_3d_psolver_plangeneral"
        else
            call f_err_throw('gpu_3d_psolver_plangeneral called with invalid value of igpu')
        end if
    end subroutine gpu_3d_psolver_plangeneral_interface


    !> GPU interface for the 3d psolver 
    subroutine gpu_3d_psolver_general_interface(igpu, N, plan, d_data, d_data2,&
        d_kernel, switch_alg, geo, scal_p)
        implicit none
        integer, intent(in) :: igpu, switch_alg
        integer, dimension(3), intent(in) :: N, geo
        integer, dimension(3), intent(in) :: plan
        integer(f_address) :: d_data, d_data2, d_kernel
        real(f_double) :: scal_p


        if (igpu == 1) then !cuda case
            call cuda_3d_psolver_general(N, plan, d_data, d_data2, d_kernel, switch_alg, geo, scal_p)
        else if (igpu == 2) then !omp case
            print *, "*Calling gpu_3d_psolver_general"
        else
            call f_err_throw('gpu_3d_psolver_general called with invalid value of igpu')
        end if
    end subroutine gpu_3d_psolver_general_interface


    !> Generate cuda stream. Do nothing in OMP case and maybe a queue? in sycl
    subroutine gpucreatestream_interface(igpu)
        implicit none
        integer, intent(in) :: igpu
        integer :: i_stat


        i_stat = 0

        if (igpu == 1) then !cuda case
            call cudacreatestream(i_stat)
        else if (igpu == 2) then !omp case
            print *, "*Calling gpucreatestream_interface"
        else
            call f_err_throw('gpucreatestream_interface called with invalid value of igpu')
        end if

        if (i_stat /= 0) call f_err_throw('Error in gpucreatestream_interface')
    end subroutine gpucreatestream_interface
    
    
    !> Destroy cuda stream. Do nothing in OMP case and maybe? destroy queue in sycl
    subroutine gpudestroystream_interface(igpu)
        implicit none
        integer, intent(in) :: igpu
        integer :: i_stat


        i_stat = 0

        if (igpu == 1) then !cuda case
            call cudadestroystream(i_stat)
        else if (igpu == 2) then !omp case
            print *, "*Calling gpudestroystream_interface"
        else
            call f_err_throw('gpudestroystream_interface called with invalid value of igpu')
        end if

        if (i_stat /= 0) call f_err_throw('Error in gpudestroystream_interface')
    end subroutine gpudestroystream_interface


    !> create blas handle. Cublas in cuda case, mkl blas in sycl and omp case
    subroutine gpucreateblashandle_interface(igpu)
        implicit none
        integer, intent(in) :: igpu


        if (igpu == 1) then !cuda case
            call cudacreatecublashandle()
        else if (igpu == 2) then !omp case
            print *, "*Calling gpucreateblashandle_interface"
        else
            call f_err_throw('gpucreateblashandle_interface called with invalid value of igpu')
        end if
    end subroutine gpucreateblashandle_interface 
    
    
    !> destroy the blas handle
    subroutine gpudestroyblashandle_interface(igpu)
        implicit none
        integer, intent(in) :: igpu


        if (igpu == 1) then !cuda case
            call cudadestroycublashandle()
        else if (igpu == 2) then !omp case
            print *, "*Calling gpudestroyblashandle_interface"
        else
            call f_err_throw('gpudestroyblashandle_interface called with invalid value of igpu')
        end if
    end subroutine gpudestroyblashandle_interface


    !> interface for gpu synchronization
    subroutine synchronize_interface(igpu)
        implicit none
        integer, intent(in) :: igpu

        if (igpu == 1) then !cuda case
            call synchronize()
        else if (igpu == 2) then !omp case
            print *, "*Calling synchronize_interface"
        else
            call f_err_throw('synchronize_interface called with invalid value of igpu')
        end if
    end subroutine synchronize_interface


    !> interface to destroy fft plans
    subroutine destroyfftplan_interface(igpu, plan)
        implicit none
        integer, intent(in) :: igpu
        integer, intent(inout) :: plan


        if (igpu == 1) then !cuda case
            call cufftdestroy(plan)
        else if (igpu == 2) then !omp case
            print *, "*Calling destroyfftplan_interface"
        else
            call f_err_throw('destroyfftplan_interface called with invalid value of igpu')
        end if
    end subroutine destroyfftplan_interface


    !>interface function to determine the number of available devices
    subroutine gpugetdevicecount_interface(igpu, num_devices)
        implicit none
        integer, intent(in) :: igpu
        integer, intent(inout) :: num_devices


        if (igpu == 1) then !cuda case
            call cudagetdevicecount(num_devices)
        else if (igpu == 2) then !omp case
            print *, "*Calling gpugetdevicecount_interface"
        else
            call f_err_throw('gpugetdevicecount_interface called with invalid value of igpu')
        end if
    end subroutine gpugetdevicecount_interface


    !> interface function which sets the default device for the current MPI rank
    !! to the device given by 'device'.
    subroutine gpusetdevice_interface(igpu, device)
        implicit none
        integer, intent(in) :: igpu, device


        if (igpu == 1) then !cuda case
            call cudasetdevice(device)
        else if (igpu == 2) then !omp case
            print *, "*Calling gpusetdevice_interface"
        else
            call f_err_throw('gpusetdevice_interface called with invalid value of igpu')
        end if
    end subroutine gpusetdevice_interface


    !> interface for memory info functionality
    subroutine gpu_get_mem_info_interface(igpu, freeGPUSize, totalGPUSize)
        use iso_c_binding, only : C_SIZE_T

        implicit none
        integer, intent(in) :: igpu
        integer(kind=C_SIZE_T), intent(inout) :: freeGPUSize, totalGPUSize


        if (igpu == 1) then !cuda case
            call cuda_get_mem_info(freeGPUSize, totalGPUSize)
        else if (igpu == 2) then !omp case
            print *, "*Calling gpu_get_mem_info_interface"
        else
            call f_err_throw('gpu_get_mem_info_interface called with invalid value of igpu')
        end if
    end subroutine gpu_get_mem_info_interface


    !> interface function for memory needs estimation
    subroutine gpu_estimate_memory_needs_interface(igpu, iproc, n, geo, plansSize, maxPlanSize, freeGPUSize, totalGPUSize)
        !use onemklfft, only : onemkl_estimate_memory_needs
        use iso_c_binding, only : C_SIZE_T

        implicit none
        integer, intent(in) :: igpu, iproc
        integer,dimension(3), intent(in) :: n, geo
        integer(kind=C_SIZE_T), intent(inout) :: maxPlanSize, freeGPUSize, totalGPUSize
        integer(kind=8), intent(inout) :: plansSize


        if (igpu == 1) then !cuda case
            call cuda_estimate_memory_needs_cu(iproc, n, geo, plansSize, maxPlanSize, freeGPUSize, totalGPUSize)
        else if (igpu == 2) then !omp case
            print *, "*Calling gpu_estimate_memory_needs_interface"
            !call onemkl_estimate_memory_needs(iproc, n, geo, plansSize, maxPlanSize, freeGPUSize, totalGPUSize)
        else
            call f_err_throw('gpu_estimate_memory_needs_interface called with invalid value of igpu')
        end if
    end subroutine gpu_estimate_memory_needs_interface


    !> interface function for the gpu precomputation
    subroutine gpu_pre_computation_interface(igpu, NX_p, NY_p, NZ_p, rho_GPU, data1_GPU, shift1, data2_GPU, shift2, hfac)
        implicit none
        integer, intent(in) :: igpu, NX_p, NY_p, NZ_p, shift1, shift2
        integer(f_address) :: rho_GPU
        type(c_ptr) :: data1_GPU, data2_GPU
        real(f_double) :: hfac


        if (igpu == 1) then !cuda case
            call gpu_pre_computation(NX_p, NY_p, NZ_p, rho_GPU, data1_GPU, shift1, data2_GPU, shift2, hfac)
        else if (igpu == 2) then !omp case
            print *, "*Calling gpu_pre_computation_interface"
        else
            call f_err_throw('gpu_pre_computation_interface called with invalid value of igpu')
        end if
    end subroutine gpu_pre_computation_interface


    !> interface function for the gpu precomputation
    subroutine gpu_post_computation_interface(igpu, NX_p, NY_p, NZ_p, rho_GPU, data1_GPU, shift1, data2_GPU, shift2, hfac)
        implicit none
        integer, intent(in) :: igpu, NX_p, NY_p, NZ_p, shift1, shift2
        integer(f_address) :: rho_GPU
        type(c_ptr) :: data1_GPU, data2_GPU
        real(f_double) :: hfac


        if (igpu == 1) then !cuda case
            call gpu_post_computation(NX_p, NY_p, NZ_p, rho_GPU, data1_GPU, shift1, data2_GPU, shift2, hfac)
        else if (igpu == 2) then !omp case
            print *, "*Calling gpu_post_computation_interface"
        else
            call f_err_throw('gpu_post_computation_interface called with invalid value of igpu')
        end if
    end subroutine gpu_post_computation_interface


    !> interface for the gpu accumulate eexctX function
    subroutine gpu_accumulate_eexctX_interface(igpu, ehart_GPU, eexctX_GPU, hfac)
        implicit none
        integer, intent(in) :: igpu
        integer(f_address) :: ehart_GPU, eexctX_GPU
        real(f_double) :: hfac


        if (igpu == 1) then !cuda case
            call gpu_accumulate_eexctX(ehart_GPU, eexctX_GPU, hfac)
        else if (igpu == 2) then !omp case
            print *, "*Calling gpu_accumulate_eexctX_interface"
        else
            call f_err_throw('gpu_accumulate_eexctX_interface called with invalid value of igpu')
        end if
    end subroutine gpu_accumulate_eexctX_interface



end module gpu_utils_interfaces