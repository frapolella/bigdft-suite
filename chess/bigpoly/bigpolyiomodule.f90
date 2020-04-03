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


!> Basic routines for i/o based on ntpoly.
module bigpolyiomodule
  use futile
  use psmatrixmodule, only : matrix_ps, writematrixtomatrixmarket, &
     destructmatrix
  use sparsematrix_base, only : sparse_matrix, matrices
  use conversionmodule, only : chess_to_ntpoly
  implicit none
  private

  !> Public routines
  public :: write_matrix_mtx

  contains

    !> Write a matrix to matrix market.
    subroutine write_matrix_mtx(inmat, inval, filename)
      !> Input CheSS sparse matrix type
      type(sparse_matrix), intent(in):: inmat
      !> Input CheSS matrix of data.
      type(matrices), intent(in) :: inval
      !> The name of the file to write to.
      character(len=*), intent(in) :: filename
      ! Local variables
      type(matrix_ps) :: ntinmat

      call f_routine(id='write_matrix_mtx')

      ! Conversion of input matrix.
      call chess_to_ntpoly(inmat, inval, ntinmat)

      ! Write
      call writematrixtomatrixmarket(ntinmat, filename)

      ! Cleanup
      call destructmatrix(ntinmat)

      call f_release_routine()
    end subroutine write_matrix_mtx

end module bigpolyiomodule
