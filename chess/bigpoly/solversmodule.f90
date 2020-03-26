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
module conversionmodule
  use futile
  use psmatrixmodule, only : matrix_ps, destructmatrix
  use sparsematrix_base, only : sparse_matrix
  implicit none
  private

  !> Public routines
  public :: ntpoly_inverse

  contains

    subroutine ntpoly_inverse(inmat, outmat, options)
      !> Input CheSS sparse matrix type
      type(sparse_matrix), intent(in):: inmat
      !> Input CheSS sparse matrix type
      type(sparse_matrix), intent(inout):: outmat
      !> The dictionary specifying the parameters of the calculation.
      type(dictionary), intent(in), pointer :: options
      ! Local variables
      type(matrix_ps) :: ntinmat
      type(matrix_ps) :: ntoutmat

      call destructmatrix(ntinmat)
      call destructmatrix(ntoutmat)
    end subroutine ntpoly_inverse

end module conversionmodule
