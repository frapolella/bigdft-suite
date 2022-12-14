!> @file
!!  Routines equivalent to the CUDA routines in cufft.cu
!!  but for onemkl fft.
!! @author
!!    Copyright (C) 2002-2017 BigDFT group  (LG)<br/>
!!    This file is distributed under the terms of the
!!    GNU General Public License, see ~/COPYING file
!!    or http://www.gnu.org/copyleft/gpl.txt .
!!    Christoph Bauinger



module onemklfft


    implicit none

contains
    subroutine onemkl_estimate_memory_needs(iproc, n, geo, plansSize, maxPlanSize, freeGPUSize, totalGPUSize)
        use iso_c_binding, only : C_SIZE_T
    implicit none
        integer, intent(in) :: iproc
        integer,dimension(3), intent(in) :: n, geo
        integer(kind=C_SIZE_T), intent(inout) :: maxPlanSize, freeGPUSize, totalGPUSize
        integer(kind=8), intent(inout) :: plansSize

        print *, "*Calling onemkl_estimate_memory_needs"


        ! size_t workSize=0;!, maxPlanSize=0, plansSize=0, kernelSize=0, PCGRedSize=0;

        ! int NX = N[0];
        ! int NY = N[1];
        ! int NZ = N[2];
        ! !int geo1 = geo[0];
        ! int geo2 = geo[1];
        ! int geo3 = geo[2];

        ! int ysize = NY/2 + geo2 * NY/2;
        ! int zsize = NZ/2 + geo3 * NZ/2;

        ! !only the first MPI process of the group needs the GPU
        ! if(*iproc==0){
        !     !size of the cuFFT plans
        !     ! --- Using cufftEstimate1d
        !     cufftErrchk(cufftEstimate1d(NX, CUFFT_D2Z, ysize*zsize, &workSize));
        !     ! printf("cufftEstimate1d worksize 1 = %lu\n",workSize);
        !     *plansSize+=workSize;
        !     *maxPlanSize=workSize;
        !     cufftErrchk(cufftEstimate1d(NX, CUFFT_Z2D, ysize*zsize, &workSize));
        !     ! printf("cufftEstimate1d worksize 2 = %lu\n",workSize);
        !     *plansSize+=workSize;
        !     *maxPlanSize=std::max(*maxPlanSize,workSize);
        !     cufftErrchk(cufftEstimate1d(NY, Transform, (NX/2+1)*zsize, &workSize));
        !     ! printf("cufftEstimate1d worksize 3 = %lu\n",workSize);
        !     *plansSize+=workSize;
        !     *maxPlanSize=std::max(*maxPlanSize,workSize);
        !     cufftErrchk(cufftEstimate1d(NZ, Transform, (NX/2+1)*NY, &workSize));
        !     ! printf("cufftEstimate1d worksize 4 = %lu\n",workSize);
        !     *plansSize+=workSize;
        !     *maxPlanSize=std::max(*maxPlanSize,workSize);
        !     ! printf("workSize = %lu\n",plansSize);
        ! }


        ! gpuErrchk(cudaMemGetInfo(freeSize,totalSize));
        

    end subroutine 
    

end module onemklfft