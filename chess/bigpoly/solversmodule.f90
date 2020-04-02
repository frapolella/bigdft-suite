!> @file
!!   Basic routines for calling NTPoly's solver routines.
!! @author
!!   Copyright (C) 2016 CheSS developers
!!
!!   This file is part of CheSS.
!!   
!!   CheSS is free software: you can redistribute it and/or modify
!!   it under the terms of the GNU Lesser General Public License as published by
!!   the Free Software Foundation, either version 3 of the License, or
!!   (at your option) any later version.
!!   
!!   CheSS is distributed in the hope that it will be useful,
!!   but WITHOUT ANY WARRANTY; without even the implied warranty of
!!   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!!   GNU Lesser General Public License for more details.
!!   
!!   You should have received a copy of the GNU Lesser General Public License
!!   along with CheSS.  If not, see <http://www.gnu.org/licenses/>.


!> Basic routines for calling NTPoly's solver routines.
module solversmodule
  use futile
  use datatypesmodule, only : ntreal
  use densitymatrixsolversmodule, only : trs4
  use inversesolversmodule, only : invert
  use psmatrixmodule, only : matrix_ps, destructmatrix, constructemptymatrix, &
     fillmatrixidentity, copymatrix
  use psmatrixalgebramodule, only : scalematrix
  use solverparametersmodule, only : solverparameters_t, &
     destructsolverparameters
  use squarerootsolversmodule, only : inversesquareroot
  use sparsematrix_base, only : sparse_matrix, matrices
  use sparsematrix_types, only : mp
  use bigpolymodule, only : bigpoly_options
  use conversionmodule, only : chess_to_ntpoly, ntpoly_to_chess
  implicit none
  private

  !> Public routines
  public :: ntpoly_inverse
  public :: ntpoly_solve

  contains

  	!> Invert a matrix using ntpoly.
    subroutine ntpoly_inverse(inmat, inval, outmat, outval, iproc, nproc)
      !> Input CheSS sparse matrix type
      type(sparse_matrix), intent(in):: inmat
      !> Input CheSS matrix of data.
      type(matrices), intent(in) :: inval
      !> Output CheSS sparse matrix type
      type(sparse_matrix), intent(inout):: outmat
      !> Output CheSS matrix of data.
      type(matrices), intent(inout) :: outval
      !> Process number of the current process.
      integer, intent(in) :: iproc
      !> Total processes.
      integer, intent(in) :: nproc
      ! Local variables
      type(matrix_ps) :: ntinmat
      type(matrix_ps) :: ntoutmat
      type(solverparameters_t) :: param
      real(f_double) :: threshold, convergence

      ! Conversion of input matrix.
      call chess_to_ntpoly(inmat, inval, ntinmat)

      ! Conversion of parameters.
      param = solverparameters_t()
      threshold = bigpoly_options//'threshold'
      param%threshold = real(threshold, ntreal)
      convergence = bigpoly_options//'convergence_threshold'
      param%converge_diff = real(convergence, ntreal)

      ! Actual calculation.
      call invert(ntinmat, ntoutmat, param)

      ! Conversion of output matrix
      call ntpoly_to_chess(ntoutmat, outmat, outval, iproc, nproc)

      ! Cleanup
      call destructmatrix(ntinmat)
      call destructmatrix(ntoutmat)
      call destructsolverparameters(param)
    end subroutine ntpoly_inverse

    !> Solve for the density matrix using ntpoly.
    subroutine ntpoly_solve(hmat, hval, smat, sval, dmat, dval, &
        isq, nel, ebs, iproc, nproc, invert_overlap)
      !> The Hamiltonian matrix.
      type(sparse_matrix), intent(in):: hmat
      !> The Hamiltonian values.
      type(matrices), intent(in) :: hval
      !> The overlap matrix.
      type(sparse_matrix), intent(inout):: smat
      !> The overlap values.
      type(matrices), intent(in) :: sval
      !> Output density matrix.
      type(sparse_matrix), intent(inout):: dmat
      !> Output density values.
      type(matrices), intent(inout) :: dval
      !> The inverse square root of the the overlap matrix (cache).
      type(matrices), intent(inout) :: isq
      !> The number of electrons.
      integer, intent(in) :: nel
      !> The energy value
      real(kind=mp),intent(out) :: ebs      
      !> Process number of the current process.
      integer, intent(in) :: iproc
      !> Total processes.
      integer, intent(in) :: nproc
      !> Whether we need to invert the overlap matrix.
      logical, intent(in) :: invert_overlap
      ! Local variables
      type(matrix_ps) :: nt_hmat
      type(matrix_ps) :: nt_smat
      type(matrix_ps) :: nt_isq
      type(matrix_ps) :: nt_dmat
      type(solverparameters_t) :: param
      real(f_double) :: threshold, convergence

      ! Conversion of input matrix.
      call chess_to_ntpoly(hmat, hval, nt_hmat)
      call chess_to_ntpoly(smat, sval, nt_smat)

      ! Conversion of parameters.
      param = solverparameters_t()
      ! threshold = bigpoly_options//'threshold'
      ! param%threshold = real(threshold, ntreal)
      ! convergence = bigpoly_options//'convergence_threshold'
      ! param%converge_diff = real(convergence, ntreal)
      ! param%be_verbose = .true.

      ! Actual calculation.
      if (invert_overlap) then
         call inversesquareroot(nt_smat, nt_isq, param)
         call ntpoly_to_chess(nt_isq, smat, isq, iproc, nproc)
      else
         call chess_to_ntpoly(smat, isq, nt_isq)
      end if
      call trs4(nt_hmat, nt_isq, nel*2, nt_dmat, energy_value_out = ebs, &
                solver_parameters_in = param)
      call scalematrix(nt_dmat, 2.0_ntreal)

      ! Conversion of output matrix
      call ntpoly_to_chess(nt_dmat, dmat, dval, iproc, nproc)

      ! Cleanup
      call destructmatrix(nt_hmat)
      call destructmatrix(nt_smat)
      call destructmatrix(nt_isq)
      call destructmatrix(nt_dmat)
      call destructsolverparameters(param)
    end subroutine ntpoly_solve

end module solversmodule
