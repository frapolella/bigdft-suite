!> File which contains utility functions associated with offloading the Fock
!! miniapp. Previous cuda-specific subroutines and functions are put here now
!! and are adjusted to include a runtime switch to choose the appropriate code 
!! path.
!!
!! @author
!!    Copyright (C) 2022 Intel
!!    This file is distributed under the terms of the
!!    GNU General Public License, see ~/COPYING file
!!    or http://www.gnu.org/copyleft/gpl.txt .
!!    author: Christoph Bauinger



module offload_util
!add mkl and cuda here
    

    implicit none

contains
    !> subroutine which takes the current igpu value and sets the default 
    !! device the code should run on.
    !! igpu==1 means Nvidia, igpu==2 means omp offload. All other values
    !! are not doing anything.
    subroutine set_offload_device(igpu)
        use wrapper_MPI, ONLY : mpiworld, mpirank, mpisize, mpinoderanks
        use omp_lib, ONLY : omp_set_default_device, omp_get_num_devices

        implicit none 
        integer, intent(in) :: igpu
        integer :: myiproc_node, mynproc_node, ndevices

        !perform the estimation of the processors in the world
        call mpinoderanks(mpirank(mpiworld()),mpisize(mpiworld()),mpiworld(),&
        myiproc_node,mynproc_node)

        if (igpu == 1) then
            !assign the process to one GPU, round robin style
            call cudagetdevicecount(ndevices)
            if(ndevices>1) then
                call cudasetdevice(modulo(myiproc_node,ndevices))
            end if
        else if (igpu == 2) then
            ndevices = omp_get_num_devices()
            if (ndevices>1) then 
                call omp_set_default_device(modulo(myiproc_node,ndevices))
            end if 
        end if

    end subroutine set_offload_device



end module offload_util