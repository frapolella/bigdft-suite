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
    use onemklfft
    implicit none
    private

    public :: reset_gpu_data_interface, get_gpu_data_interface
    public :: pad_data_interface, unpad_data_interface


    !> generic function for 1d and 2d arrays. Fine since we only move the pointer through
    interface reset_gpu_data_interface
        module procedure reset_gpu_data_interface_1d, reset_gpu_data_interface_2d
    end interface reset_gpu_data_interface

    !> generic function for 1d and 2d arrays. Fine since we only move the pointer through 
    interface get_gpu_data_interface
        module procedure get_gpu_data_interface_1d, get_gpu_data_interface_2d
    end interface get_gpu_data_interface

contains

    subroutine reset_gpu_data_interface_1d(igpu, nelems, h_data, d_data)
        implicit none
        integer, intent(in) :: nelems, igpu
        real(f_double), dimension(:), intent(in) :: h_data
        integer(f_address), intent(in) :: d_data


        if (igpu == 1) then
            call reset_gpu_data(nelems, h_data, d_data)
        else if (igpu == 2) then 
            print *, "*Calling reset_gpu_data_interface"
        else
            call f_err_throw('reset_gpu_data_interface called with invalid value of igpu')
        end if

    end subroutine reset_gpu_data_interface_1d

    subroutine reset_gpu_data_interface_2d(igpu, nelems, h_data, d_data)
        implicit none
        integer, intent(in) :: nelems, igpu
        real(f_double), dimension(:, :), intent(in) :: h_data
        integer(f_address), intent(in) :: d_data


        if (igpu == 1) then
            call reset_gpu_data(nelems, h_data, d_data)
        else if (igpu == 2) then 
            print *, "*Calling reset_gpu_data_interface"
        else
            call f_err_throw('reset_gpu_data_interface called with invalid value of igpu')
        end if
    end subroutine reset_gpu_data_interface_2d




    subroutine pad_data_interface(igpu, h_data, d_data, m1, m2, m3, md1, md2, md3)
        implicit none
        integer, intent(in) :: igpu, m1, m2, m3, md1, md2, md3
        integer(f_address), intent(in) :: h_data, d_data


        if (igpu == 1) then !cuda case
            call pad_data(h_data, d_data, m1, m2, m3, md1, md2, md3)
        else if (igpu == 2) then !omp offload case
            print *, "*Calling pad_data_interface"
        else
            call f_err_throw('pad_data_interface called with invalid value of igpu')
        end if

    end subroutine pad_data_interface




    subroutine unpad_data_interface(igpu, d_data1, d_data2, m1, m2, m3, md1, md2, md3)
        implicit none
        integer, intent(in) :: igpu, m1, m2, m3, md1, md2, md3
        integer(f_address), intent(in) :: d_data1, d_data2


        if (igpu == 1) then !cuda case
            call unpad_data(d_data1, d_data2, m1, m2, m3, md1, md2, md3)
        else if (igpu == 2) then !omp offload case
            print *, "*Calling unpad_data_interface"
        else
            print *, "*unpad_data_interface called with invalid value of igpu"
            call f_err_throw('unpad_data_interface called with invalid value of igpu')
        end if

    end subroutine unpad_data_interface



    subroutine get_gpu_data_interface_1d(igpu, nelems, h_data, d_data)
        implicit none
        integer, intent(in) :: igpu, nelems
        real(f_double), dimension(:), intent(inout) :: h_data
        integer(f_address), intent(in) :: d_data

        if (size(h_data) /= nelems) then
            print *, "Size mismatch in get_gpu_data_interface_2d"
        end if


        if (igpu == 1) then !cuda case
            call get_gpu_data(nelems, h_data, d_data)
        else if (igpu == 2) then !omp offload case
            print *, "*Calling get_gpu_data_interface"
        else
            call f_err_throw('get_gpu_data_interface called with invalid value of igpu')
        end if

    end subroutine get_gpu_data_interface_1d


    subroutine get_gpu_data_interface_2d(igpu, nelems, h_data, d_data)
        implicit none
        integer, intent(in) :: igpu, nelems
        real(f_double), dimension(:, :), intent(inout) :: h_data
        integer(f_address), intent(in) :: d_data

        if (size(h_data) /= nelems) then
            print *, "Size mismatch in get_gpu_data_interface_2d"
        end if


        if (igpu == 1) then !cuda case
            call get_gpu_data(nelems, h_data, d_data)
        else if (igpu == 2) then !omp offload case
            print *, "*Calling get_gpu_data_interface"
        else
            print *, "get_gpu_data_interface called with invalid value of igpu"
            call f_err_throw('get_gpu_data_interface called with invalid value of igpu')
        end if

    end subroutine get_gpu_data_interface_2d

end module gpu_utils_interfaces