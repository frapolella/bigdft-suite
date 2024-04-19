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
module bigpoly_solvers
  use futile
  use datatypesmodule, only : ntreal
  use densitymatrixsolversmodule, only : trs4, trs2
  use fermioperatormodule, only : wom_c, computedensefoe
  use inversesolversmodule, only : invert
  use permutationmodule, only : permutation_t, constructrandompermutation, &
     destructpermutation
  use processgridmodule, only : constructprocessgrid, destructprocessgrid
  use psmatrixmodule, only : matrix_ps, destructmatrix, constructemptymatrix, &
     fillmatrixidentity, copymatrix
  use psmatrixalgebramodule, only : scalematrix
  use solverparametersmodule, only : solverparameters_t, &
     constructsolverparameters, destructsolverparameters
  use squarerootsolversmodule, only : inversesquareroot, squareroot
  use sparsematrix_base, only : sparse_matrix, matrices
  use sparsematrix_types, only : mp
  use sparsematrix_timing
  use bigpoly, only : bigpoly_options
  implicit none
  private

  !> Public routines
  public :: ntpoly_solve
  public :: ntpoly_overlappowers

  contains

    !> Convert the required powers of the overlap matrix (-1/2, 1/2, -1)
    subroutine ntpoly_overlappowers(iproc, nproc, comm, mat, val, out_mat, &
        inv_val, sq_val, isq_val)
      !> Process information
      integer, intent(in) :: iproc, nproc, comm
      !> The matrix to invert's sparsity pattern.
      type(sparse_matrix), intent(in):: mat
      !> The matrix values.
      type(matrices), intent(in) :: val
      !> Output matrix sparsity pattern.
      type(sparse_matrix), intent(inout):: out_mat
      !> Output inverted values.
      type(matrices), intent(inout), optional :: inv_val
      !> Output square root values.
      type(matrices), intent(inout), optional :: sq_val
      !> Output inverse square root  values.
      type(matrices), intent(inout), optional :: isq_val
      ! Local variables
      type(matrix_ps) :: nt_mat
      type(matrix_ps) :: nt_inv
      type(matrix_ps) :: nt_sq
      type(matrix_ps) :: nt_isq
      type(solverparameters_t) :: param
      type(permutation_t) :: perm
      real(f_double) :: threshold, convergence

      call f_routine(id='ntpoly_ovlp_powers')

      ! Create the process grid
      call constructprocessgrid(comm)

      ! Conversion of input matrix.
      call chess_to_ntpoly(iproc, nproc, comm, mat, val, nt_mat, 1)

      ! Load Balancing.
      call constructrandompermutation(perm, nt_mat%logical_matrix_dimension)

      ! Conversion of parameters.
      call constructsolverparameters(param)
      threshold = bigpoly_options//'threshold_overlap'
      param%threshold = real(threshold, ntreal)
      convergence = bigpoly_options//'convergence_overlap'
      param%converge_diff = real(convergence, ntreal)
      param%BalancePermutation = perm

      call f_timing(TCAT_NTPOLY_INV, 'ON')
      if (present(inv_val)) then
         call invert(nt_mat, nt_inv, param)
         call ntpoly_to_chess(iproc, nproc, comm, nt_inv, out_mat, inv_val, 1)
      end if
      if (present(sq_val)) then
         call squareroot(nt_mat, nt_sq, param)
         call ntpoly_to_chess(iproc, nproc, comm, nt_sq, out_mat, sq_val, 1)
      end if
      if (present(isq_val)) then
         call inversesquareroot(nt_mat, nt_isq, param)
         call ntpoly_to_chess(iproc, nproc, comm, nt_isq, out_mat, isq_val, 1)
      end if
      call f_timing(TCAT_NTPOLY_INV, 'OFF')

      ! Cleanup
      call destructmatrix(nt_mat)
      call destructmatrix(nt_inv)
      call destructmatrix(nt_sq)
      call destructmatrix(nt_isq)
      call destructpermutation(perm)
      call destructsolverparameters(param)
      call destructprocessgrid()

      call f_release_routine()
    end subroutine ntpoly_overlappowers

    !> Solve for the density matrix using ntpoly.
    subroutine ntpoly_solve(iproc, nproc, comm, hmat, hval, smat, sval, &
        dmat, dval, isq, nel, ebs, invert_overlap)
      !> Process information
      integer, intent(in) :: iproc, nproc, comm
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
      !> Whether we need to invert the overlap matrix.
      logical, intent(in) :: invert_overlap
      ! Local variables
      type(matrix_ps) :: nt_hmat
      type(matrix_ps) :: nt_smat
      type(matrix_ps) :: nt_isq
      type(matrix_ps) :: nt_dmat
      type(solverparameters_t) :: param
      type(permutation_t) :: perm
      real(f_double) :: threshold, convergence
      integer :: diag_type
      real(kind=mp), parameter :: k_b = 3.166811429d-6
      real(kind=mp) :: inv_temp
      integer :: ierr

      call f_routine(id='ntpoly_solve')

      ! Create the process grid
      call constructprocessgrid(comm)

      ! Conversion of input matrix.
      call chess_to_ntpoly(iproc, nproc, comm, hmat, hval, nt_hmat, 1)

      ! Load Balancing.
      call constructrandompermutation(perm, nt_hmat%logical_matrix_dimension)

      ! Conversion of parameters for the inverse square root.
      call constructsolverparameters(param)
      threshold = bigpoly_options//'threshold_overlap'
      param%threshold = real(threshold, ntreal)
      convergence = bigpoly_options//'convergence_overlap'
      param%converge_diff = real(convergence, ntreal)
      param%BalancePermutation = perm

      ! Calculation of Inverse Square Root.
      if (invert_overlap) then
         call chess_to_ntpoly(iproc, nproc, comm, smat, sval, nt_smat, 1)
         call f_timing(TCAT_NTPOLY_INV, 'ON')
         call inversesquareroot(nt_smat, nt_isq, param)
         call f_timing(TCAT_NTPOLY_INV, 'OFF')
         call ntpoly_to_chess(iproc, nproc, comm, nt_isq, dmat, isq, 1)
      else
         call chess_to_ntpoly(iproc, nproc, comm, dmat, isq, nt_isq, 1)
      end if
      ! Conversion of parameters for purification.
      call destructsolverparameters(param)
      call constructsolverparameters(param)
      threshold = bigpoly_options//'threshold_density'
      param%threshold = real(threshold, ntreal)
      convergence = bigpoly_options//'convergence_density'
      inv_temp = bigpoly_options//'temperature'
      inv_temp = 1 / (k_b * inv_temp)
      param%converge_diff = real(convergence, ntreal)
      param%BalancePermutation = perm
      param%step_thresh = bigpoly_options//'step_size'

      ! Actual purification
      call f_timing(TCAT_NTPOLY_PURIFY, 'ON')
      diag_type = bigpoly_options//'solver'
      if (diag_type .EQ. 1) then
         call trs4(nt_hmat, nt_isq, 0.5_ntreal*nel, nt_dmat, &
                   energy_value_out = ebs, &
                   solver_parameters_in = param)
      else if (diag_type .EQ. 2) then
         call trs2(nt_hmat, nt_isq, 0.5_ntreal*nel, nt_dmat, &
                   energy_value_out = ebs, &
                   solver_parameters_in = param)
      else if (diag_type .EQ. 3) then
         call wom_c(nt_hmat, nt_isq, nt_dmat, 0.5_ntreal*nel, &
                    real(inv_temp, ntreal), &
                    energy_value_out = ebs, &
                    solver_parameters_in = param)
      else
         call computedensefoe(nt_hmat, nt_isq, 0.5_ntreal*nel, nt_dmat, &
                              real(inv_temp, ntreal), energy_value_out = ebs, &
                              solver_parameters_in = param)
      end if
      call f_timing(TCAT_NTPOLY_PURIFY, 'OFF')
      call scalematrix(nt_dmat, 2.0_ntreal)
      ebs = 2 * ebs

      ! Conversion of output matrix
      call ntpoly_to_chess(iproc, nproc, comm, nt_dmat, dmat, dval, 1)

      ! Cleanup
      call destructmatrix(nt_hmat)
      call destructmatrix(nt_smat)
      call destructmatrix(nt_isq)
      call destructmatrix(nt_dmat)
      call destructpermutation(perm)
      call destructsolverparameters(param)
      call destructprocessgrid()

      call f_release_routine()
    end subroutine ntpoly_solve

end module bigpoly_solvers
