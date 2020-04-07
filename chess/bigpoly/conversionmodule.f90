!> @file
!!   Basic routines for converting between CheSS and NTPoly.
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


!> Basic routines for converting between CheSS and NTPoly.
module conversionmodule
  use futile
  use dmatrixmodule, only : matrix_ldr, constructmatrixdfroms, destructmatrix
  use psmatrixmodule, only : matrix_ps, fillmatrixfromtripletlist, &
     constructemptymatrix, gathermatrixtoprocess
  use smatrixmodule, only : matrix_lsr, destructmatrix
  use tripletlistmodule, only : tripletlist_r, constructtripletlist, &
     destructtripletlist, appendtotripletList
  use tripletmodule, only : triplet_r
  use sparsematrix_base
  use sparsematrix_init, only : sparsebigdft_to_ccs
  use sparsematrix_memory, only : DENSE_FULL, sparsematrix_malloc_ptr
  use sparsematrix, only : compress_matrix2
  use sparsematrix_timing
  use wrapper_mpi
  implicit none
  private

  !> Public routines
  public :: chess_to_ntpoly
  public :: ntpoly_to_chess

  contains

    !> Convert a CheSS matrix type to NTPoly type
    subroutine chess_to_ntpoly(chess_mat, chess_val, ntpolymat)
      !> Input CheSS sparse matrix type
      type(sparse_matrix), intent(in):: chess_mat
      !> Input CheSS matrix of data.
      type(matrices), intent(in) :: chess_val
      !> The output matrix.
      type(Matrix_ps), intent(inout) :: ntpolymat
      ! CCS Matrix
      integer, pointer, dimension(:) :: row_ind, col_ptr
      type(tripletlist_r) :: triplet_list
      type(triplet_r) :: trip
      integer :: ii, jj
      integer :: inner_end
      integer :: iptr

      call f_routine(id='chess_to_ntpoly')
      call f_timing(TCAT_NTPOLY_CTN, 'ON')

      ! Convert to a CCS Matrix
      allocate(col_ptr(chess_mat%nfvctr))
      allocate(row_ind(chess_mat%nvctr))
      call sparsebigdft_to_ccs(chess_mat%nfvctr, chess_mat%nvctr, &
                               chess_mat%nseg, chess_mat%keyg, row_ind, &
                               col_ptr)

      ! Initialize the empty matrix
      call constructemptymatrix(ntpolymat, chess_mat%nfvctr)

      ! We will build the NTPoly matrix from the triplet list.
      call constructtripletlist(triplet_list)

      ! Loop over columns of the CheSS matrix that match the NTPoly columns
      iptr = col_ptr(ntpolymat%start_column)
      do ii = ntpolymat%start_column, ntpolymat%end_column - 1
        ! This early exit condition is needed because of NTPoly's padding.
        if (ii .gt. chess_mat%nfvctr) then
          exit
        end if
        ! This check is because chess's CSR datastructure doesn't have the
        ! extra column index showing the total length.
        if (ii .eq. chess_mat%nfvctr) then
          inner_end = chess_mat%nvctr
        else
          inner_end = col_ptr(ii+1)-1
        end if

        ! Loop over values in a row.
        trip%index_column = ii
        do jj = col_ptr(ii), inner_end
          trip%index_row = row_ind(iptr)
          trip%point_value = chess_val%matrix_compr(iptr)
          if (trip%index_row .ge. ntpolymat%start_row .AND. &
              trip%index_row .lt. ntpolymat%end_row) then
            call appendtotripletList(triplet_list, trip)
          end if
          iptr = iptr + 1
        end do

      end do

      ! Preduplicated is set to true because we had each process slice
      ! extract the same information from the CSR Matrix.
      call fillmatrixfromtripletlist(ntpolymat, triplet_list, &
                                     preduplicated_in=.TRUE.)

      ! Cleanup
      call destructtripletlist(triplet_list)

      call f_timing(TCAT_NTPOLY_CTN, 'OFF')
      call f_release_routine()

    end subroutine chess_to_ntpoly

    !> Convert an ntpoly matrix to CheSS.
    subroutine ntpoly_to_chess(ntpolymat, chess_mat, chess_val, iproc, nproc)
      !> The input matrix to convert.
      type(matrix_ps), intent(inout) :: ntpolymat
      !> Output sparse matrix.
      type(sparse_matrix), intent(inout):: chess_mat
      !> Output matrix of values.
      type(matrices), intent(inout) :: chess_val
      !> Current process id
      integer, intent(in) :: iproc
      !> Total processes
      integer, intent(in) :: nproc
      ! Local variables
      type(matrices) :: temp
      type(matrix_lsr) :: ntlocal
      type(matrix_ldr) :: ntlocald

      call f_routine(id='ntpoly_to_chess')
      call f_timing(TCAT_NTPOLY_NTC, 'ON')

      temp%matrix = sparsematrix_malloc_ptr(chess_mat, iaction = DENSE_FULL, &
                                            id = 'mat2%matrix')

      ! Gather NTPoly matrix on to each process in a dense format.
      call gathermatrixtoprocess(ntpolymat, ntlocal, &
                                 ntpolymat%process_grid%RootID)

      ! Copy
      if (ntpolymat%process_grid%global_rank == &
          ntpolymat%process_grid%RootID) then
         call constructmatrixdfroms(ntlocal, ntlocald)
         temp%matrix(:,:,1) = ntlocald%data
      else
        temp%matrix(:,:,1) = 0
      end if

      call fmpi_allreduce(temp%matrix(1,1,1), &
                          size(temp%matrix,1)*size(temp%matrix,2), &
                          FMPI_SUM, comm=ntpolymat%process_grid%global_comm)

      ! Convert
      call compress_matrix2(iproc, nproc, chess_mat, temp%matrix, &
                            chess_val%matrix_compr)

      ! Cleanup
      call f_free_ptr(temp%matrix)
      call destructmatrix(ntlocal)
      call destructmatrix(ntlocald)

      call f_timing(TCAT_NTPOLY_NTC, 'OFF')
      call f_release_routine()

    end subroutine ntpoly_to_chess

end module conversionmodule
