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
  use sparsematrix_timing
  use bigpolymodule, only : bigpoly_options
  use conversionmodule, only : chess_to_ntpoly, ntpoly_to_chess
  implicit none
  private

  !> Public routines
  public :: ntpoly_solve

  contains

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

      call f_routine(id='ntpoly_solve')

      ! Conversion of input matrix.
      call chess_to_ntpoly(hmat, hval, nt_hmat)

      ! Conversion of parameters for the inverse square root.
      param = solverparameters_t()
      threshold = bigpoly_options//'threshold_overlap'
      param%threshold = real(threshold, ntreal)
      convergence = bigpoly_options//'convergence_overlap'
      param%converge_diff = real(convergence, ntreal)

      ! Calculation of Inverse Square Root.
      if (invert_overlap) then
         call chess_to_ntpoly(smat, sval, nt_smat)
         call f_timing(TCAT_NTPOLY_INV, 'ON')
         call inversesquareroot(nt_smat, nt_isq, param)
         call f_timing(TCAT_NTPOLY_INV, 'OFF')
         call ntpoly_to_chess(nt_isq, dmat, isq, iproc, nproc)
      else
         call chess_to_ntpoly(dmat, isq, nt_isq)
      end if

      ! Conversion of parameters for purification.
      param = solverparameters_t()
      threshold = bigpoly_options//'threshold_density'
      param%threshold = real(threshold, ntreal)
      convergence = bigpoly_options//'convergence_density'
      param%converge_diff = real(convergence, ntreal)

      ! Actual purification
      call f_timing(TCAT_NTPOLY_PURIFY, 'ON')
      call trs4(nt_hmat, nt_isq, nel*2, nt_dmat, energy_value_out = ebs, &
                solver_parameters_in = param)
      call f_timing(TCAT_NTPOLY_PURIFY, 'OFF')
      call scalematrix(nt_dmat, 2.0_ntreal)

      ! Conversion of output matrix
      call ntpoly_to_chess(nt_dmat, dmat, dval, iproc, nproc)

      ! Cleanup
      call destructmatrix(nt_hmat)
      call destructmatrix(nt_smat)
      call destructmatrix(nt_isq)
      call destructmatrix(nt_dmat)
      call destructsolverparameters(param)

      call f_release_routine()
    end subroutine ntpoly_solve

end module solversmodule
