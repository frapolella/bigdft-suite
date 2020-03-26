!> @file
!!   Basic routines for using bigpoly.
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


!> Basic routines for using bigpoly.
module bigpolymodule
  use futile
  use processgridmodule, only : constructprocessgrid, destructprocessgrid
  implicit none
  private

  !> Public routines
  public :: initialize_bigpoly
  public :: cleanup_bigpoly

  contains

    !> Initialize bigpoly for use.
    subroutine initialize_bigpoly(comm)
      !> The mpi communicator to initialize on.
      integer, intent(in) :: comm

	  call constructprocessgrid(comm)
    end subroutine initialize_bigpoly

    !> Cleanup bigpoly after finished.
    subroutine cleanup_bigpoly()
      call destructprocessgrid()
    end subroutine cleanup_bigpoly

end module bigpolymodule
