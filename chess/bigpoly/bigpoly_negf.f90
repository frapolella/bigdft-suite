!> @file
!!   Basic routines for i/o based on ntpoly.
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

module bigpoly_negf
  use bigpoly
  use futile
  use libnegf
  use lib_param
  use datatypesmodule
  use matrixconversionmodule
  use permutationmodule
  use processgridmodule
  use psmatrixalgebramodule
  use psmatrixmodule
  use smatrixalgebramodule
  use smatrixmodule
  use tripletlistmodule
  use tripletmodule
  use mpi
  implicit none
  private

  public :: negf_driver
  public :: scf_solve
  public :: scf_params_t

  type :: scf_params_t
    integer :: max_iterations
    real(ntreal) :: tolerance
    real(ntreal) :: bracket_width
    real(ntreal) :: mu_initial
  end type scf_params_t

contains

  ! Main entry point: converts CheSS matrices to NTPoly, reorders into
  ! device/contact layout, runs the NEGF Fermi level search, and writes
  ! the resulting density matrix back to CheSS format.
  subroutine negf_driver(iproc, nproc, comm, &
                         hmat, hval, smat, sval, kmat, kval, mu)
    use loadbalancermodule
    use matrixconversionmodule
    use permutationmodule
    use psmatrixalgebramodule
    use psmatrixmodule
    use sparsematrix_base, only : sparse_matrix, matrices
    integer, intent(in) :: iproc, nproc, comm
    ! chess format matrices
    type(sparse_matrix), intent(in):: hmat, smat, kmat
    type(matrices), intent(in) :: hval, sval, kval

    real(ntreal), intent(in) :: mu

    type(matrix_ps) :: H, S, K, K_out, H_reordered, S_reordered, K_reordered
    integer, dimension(:), allocatable :: order
    type(permutation_t) :: perm, perm_inv
    ! type(region_info_t) :: regions
    integer :: regions(5)
    real(ntreal) :: mu_final
    type(scf_params_t) :: scf_params
    logical :: converged
    integer :: num_iterations, ii

    ! Create the process grid
    call constructprocessgrid(comm)

    ! Conversion of Hamiltonian matrix.
    call chess_to_ntpoly(iproc, nproc, comm, hmat, hval, H, 1)
    call chess_to_ntpoly(iproc, nproc, comm, smat, sval, S, 1)
    call chess_to_ntpoly(iproc, nproc, comm, kmat, kval, K, 1)

    allocate(order(K%actual_matrix_dimension))
    regions = negf_options//'regions'
    order = negf_options//"reorder"

    call constructdefaultpermutation(perm, h%logical_matrix_dimension)

    perm%index_lookup(:size(order)) = order + 1
    do ii = 1, h%actual_matrix_dimension
      perm%reverse_index_lookup(ii) = perm%index_lookup(ii)
    end do

    call permutematrix(H, H_reordered, perm)
    call permutematrix(S, S_reordered, perm)
    call permutematrix(K, K_reordered, perm)
    call snapmatrixtosparsitypattern(H_reordered, K_reordered)
    call snapmatrixtosparsitypattern(S_reordered, K_reordered)

    scf_params%max_iterations = negf_options//'mu_iter'
    scf_params%tolerance = negf_options//'mu_tol'
    scf_params%bracket_width = 0.1d0
    scf_params%mu_initial = mu

    call scf_solve(iproc, H_reordered, S_reordered, K_reordered, regions, &
                   scf_params, mu_final, converged, num_iterations)

    call undopermutematrix(K_reordered, K_out, perm)
    call ntpoly_to_chess(iproc, nproc, comm, K_out, &
                         kmat, kval, 1)

    deallocate(order)
    call destructmatrix(H)
    call destructmatrix(S)
    call destructmatrix(K)
    call destructpermutation(perm)
    call destructprocessgrid()

  end subroutine negf_driver

  ! Search for the Fermi level (mu) that reproduces the target electron count.
  ! Uses bisection with linear interpolation on Tr(KS).
  subroutine scf_solve(iproc, H, S, K, regions, params, mu_final, converged, num_iter)
    integer, intent(in) :: iproc
    type(matrix_ps), intent(in) :: H, S
    type(matrix_ps), intent(inout) :: K
    integer, intent(in) :: regions(5)
    type(scf_params_t), intent(in) :: params
    real(ntreal), intent(out) :: mu_final
    logical, intent(out) :: converged
    integer, intent(out) :: num_iter

    real(ntreal) :: mu, mu_low, mu_high, trace_low, trace_high
    real(ntreal) :: target_trace, current_trace, trace_error
    logical :: have_trace_low, have_trace_high
    integer :: iteration
    type(matrix_ps) :: Hc, Sc, Kc, K_contacts
    type(matrix_lsc) :: Hloc, Sloc, Kloc_contacts
    type(tripletlist_c) :: contact_tlist
    type(triplet_c) :: trip

    mu_low = params%mu_initial - params%bracket_width
    mu_high = params%mu_initial + params%bracket_width
    have_trace_low = .false.
    have_trace_high = .false.

    call dotmatrix(K, S, target_trace)

    ! Convert and gather H, S once
    call convertmatrixtocomplex(H, Hc)
    call convertmatrixtocomplex(S, Sc)
    call gathermatrixtoprocess(Hc, Hloc)
    call gathermatrixtoprocess(Sc, Sloc)

    ! Build K_contacts matrix once
    call convertmatrixtocomplex(K, Kc)
    call gathermatrixtoprocess(Kc, Kloc_contacts)
    call constructtripletlist(contact_tlist)
    if (isroot()) then
      call extract_ntpoly(Kloc_contacts%columns, Kloc_contacts%outer_index, &
                          Kloc_contacts%inner_index, Kloc_contacts%values, &
                          regions(1), regions(2), regions(3), &
                          regions(4), regions(5), contact_tlist, trip)
    end if
    call constructemptymatrix(Kc, S)
    call fillmatrixfromtripletlist(Kc, contact_tlist)
    call convertmatrixtoreal(Kc, K_contacts)

    converged = .false.
    if (iproc == 0) call yaml_sequence_open('libNEGF Solve')
    do iteration = 1, params%max_iterations
      num_iter = iteration

      ! Choose mu: linear interpolation if we have both brackets, else bisection
      if (have_trace_low .and. have_trace_high) then
        if (abs(trace_high - trace_low) > 1.0d-12) then
          mu = mu_low + (mu_high - mu_low) * (target_trace - trace_low) / (trace_high - trace_low)
          mu = max(mu_low, min(mu_high, mu))
        else
          mu = (mu_low + mu_high) / 2.0d0
        end if
      else
        mu = (mu_low + mu_high) / 2.0d0
      end if

      call run_negf_iteration(Hloc, Sloc, K_contacts, S, K, regions, mu, current_trace, &
                              iteration)

      trace_error = abs(current_trace - target_trace)
      if (iproc == 0) then
        call yaml_sequence(advance='no')
        call yaml_mapping_open(flow=.true.)
        call yaml_map('eF', mu)
        call yaml_map('Tr(KS)', current_trace)
        call yaml_mapping_close()
      end if

      if (trace_error < params%tolerance) then
        converged = .true.
        mu_final = mu
        exit
      end if

      ! Update bracket
      if (current_trace > target_trace) then
        mu_low = mu
        trace_low = current_trace
        have_trace_low = .true.
      else
        mu_high = mu
        trace_high = current_trace
        have_trace_high = .true.
      end if
    end do
    if (iproc == 0) call yaml_sequence_close()

    if (.not. converged) then
      mu_final = mu
      if (iproc == 0) then
          call yaml_warning("Max LibNEGF eF Search Iterations Reached")
      end if
    end if

  end subroutine scf_solve

  ! Run a single libNEGF calculation at the given mu. Computes the device
  ! density and transmission, then assembles K = K_contacts + K_device.
  subroutine run_negf_iteration(Hloc, Sloc, K_contacts, S, K, regions, mu_val, current_trace, iter)
    type(matrix_lsc), intent(in) :: Hloc, Sloc
    type(matrix_ps), intent(in) :: K_contacts, S
    type(matrix_ps), intent(inout) :: K
    integer, intent(in) :: regions(5)
    real(ntreal), intent(in) :: mu_val
    real(ntreal), intent(out) :: current_trace
    integer, intent(in) :: iter

    type(matrix_ps) :: Kc, K_device
    type(Tnegf), target :: pnegf
    type(lnParams) :: params
    real(kind(1.d0)), dimension(:,:), pointer :: transmission
    integer, dimension(2) :: surfstart, surfend, contend
    integer, dimension(1) :: plend
    integer, dimension(:), allocatable :: cblk
    integer :: ierr
    type(tripletlist_c) :: tlist
    type(triplet_c) :: trip

    call setup_negf_local(pnegf)

    allocate(cblk(2))
    plend(1) = regions(1)
    surfstart = [regions(1) + 1, regions(3) + 1]
    surfend = [regions(1), regions(3)]
    contend = [regions(3), regions(5)]
    cblk = 1

    call create_HS(pnegf, 1)
    call create_DM(pnegf, 1)
    call set_h(pnegf, Hloc%rows, Hloc%values, Hloc%inner_index, Hloc%outer_index + 1)
    call set_s(pnegf, Sloc%rows, Sloc%values, Sloc%inner_index, Sloc%outer_index + 1)
    call init_contacts(pnegf, 2)
    call init_structure(pnegf, 2, surfstart, surfend, contend, 1, plend, cblk)

    call get_params(pnegf, params)
    params%mu(1:2) = mu_val
    params%Emin = mu_val - 2.0d0
    params%Emax = mu_val + 1.0d0
    params%Estep = negf_options//'estep'
    params%kbT_dm(1:2) = negf_options//'kbt_dm'
    params%kbT_t(1:2) = negf_options//'kbt_t'
    params%ec = negf_options//'ec'
    call set_params(pnegf, params)

    call compute_density_dft(pnegf)
    call mpi_allreduce(mpi_in_place, pnegf%rho%nzval, size(pnegf%rho%nzval), &
                       MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD, ierr)

    call compute_current(pnegf)
    call associate_transmission(pnegf, transmission)
    call mpi_allreduce(mpi_in_place, transmission, size(transmission, 1) * size(transmission, 2), &
                       MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)

    if (isroot()) then
      call write_transmission_data(transmission, params%Emin, params%Estep, iter, mu_val)
    end if

    ! Build K_device from libNEGF density
    call constructtripletlist(tlist)
    if (isroot()) then
      call extract_lnegf(pnegf%rho%ncol, pnegf%rho%rowpnt, pnegf%rho%colind, pnegf%rho%nzval, &
                         regions(1), regions(2), regions(3), regions(4), regions(5), &
                         tlist, trip)
    end if
    call constructemptymatrix(Kc, S)
    call fillmatrixfromtripletlist(Kc, tlist)
    call convertmatrixtoreal(Kc, K_device)

    ! K = K_contacts + K_device
    call incrementmatrix(K_contacts, K_device)
    call copymatrix(K_device, K)
    call dotmatrix(K, S, current_trace)

    deallocate(cblk)
    call destroy_negf(pnegf)

  end subroutine run_negf_iteration

  ! Initialize a libNEGF instance and attach it to MPI_COMM_WORLD.
  subroutine setup_negf_local(pnegf)
    use mpi_f08
    type(Tnegf) :: pnegf
    call init_negf(pnegf)
    call set_mpi_bare_comm(pnegf, MPI_COMM_WORLD)
  end subroutine setup_negf_local

  ! Write transmission(E) to tunneling_iter_NNN.dat for the current iteration.
  subroutine write_transmission_data(transmission, emin, estep, iter, mu)
    real(kind(1.d0)), dimension(:,:), intent(in) :: transmission
    real(kind(1.d0)), intent(in) :: emin, estep, mu
    integer, intent(in) :: iter
    integer, parameter :: fh = 25
    integer :: i, npts
    real(kind(1.d0)) :: energy
    character(len=256) :: filename

    npts = size(transmission, 1)
    write(filename, '(A,I3.3,A)') 'tunneling_iter_', iter, '.dat'

    open(fh, file=trim(filename), status='replace')
    do i = 1, npts
      energy = emin + (i - 1) * estep
      write(fh, '(ES22.14,2X,ES22.14)') energy, transmission(i, 1)
    end do
    close(fh)

  end subroutine write_transmission_data

  ! Extract device-region elements from a libNEGF CSC sparse matrix into
  ! an NTPoly triplet list (1-indexed rowpnt, keeps elements inside the region).
  subroutine extract_lnegf(ncol, rowpnt, colind, values, mid, lef1, lef2, rig1, rig2, tlist, trip)
    integer, intent(in) :: ncol, rowpnt(:), colind(:), mid, lef1, lef2, rig1, rig2
    complex(kind=8), intent(in) :: values(:)
    type(tripletlist_c), intent(inout) :: tlist
    type(triplet_c), intent(inout) :: trip
    integer :: jj, kk, row

    do jj = 1, ncol
      do kk = rowpnt(jj), rowpnt(jj+1) - 1
        row = colind(kk)
        if (in_region(jj, row, mid, lef1, lef2, rig1, rig2)) then
          trip%index_column = jj
          trip%index_row = row
          trip%point_value = values(kk)
          call appendtotripletlist(tlist, trip)
        end if
      end do
    end do
  end subroutine extract_lnegf

  ! Extract contact-region elements from an NTPoly CSC sparse matrix into
  ! a triplet list (0-indexed rowpnt, keeps elements outside the device region).
  subroutine extract_ntpoly(ncol, rowpnt, colind, values, mid, lef1, lef2, rig1, rig2, tlist, trip)
    integer, intent(in) :: ncol, rowpnt(:), colind(:), mid, lef1, lef2, rig1, rig2
    complex(kind=8), intent(in) :: values(:)
    type(tripletlist_c), intent(inout) :: tlist
    type(triplet_c), intent(inout) :: trip
    integer :: jj, kk, row

    do jj = 1, ncol
      do kk = rowpnt(jj) + 1, rowpnt(jj+1)
        row = colind(kk)
        if (.not. in_region(jj, row, mid, lef1, lef2, rig1, rig2)) then
          trip%index_column = jj
          trip%index_row = row
          trip%point_value = values(kk)
          call appendtotripletlist(tlist, trip)
        end if
      end do
    end do
  end subroutine extract_ntpoly

  ! True if (col, row) belongs to the device region or its coupling to contacts.
  logical function in_region(col, row, mid, lef1, lef2, rig1, rig2)
    integer, intent(in) :: col, row, mid, lef1, lef2, rig1, rig2
    in_region = (col <= mid .and. row <= mid) .or. &
                (col > mid .and. col <= lef1 .and. row <= mid) .or. &
                (row > mid .and. row <= lef1 .and. col <= mid) .or. &
                (col > lef2 .and. col <= rig1 .and. row <= mid) .or. &
                (row > lef2 .and. row <= rig1 .and. col <= mid)
  end function in_region

end module bigpoly_negf
