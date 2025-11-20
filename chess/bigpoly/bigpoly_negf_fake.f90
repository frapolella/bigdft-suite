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
    implicit none
    private
    subroutine negf_driver(iproc, nproc, comm, &
                        hmat, hval, smat, sval, kmat, kval, mu)
        use sparsematrix_base, only : sparse_matrix, matrices
        integer, intent(in) :: iproc, nproc, comm
        ! chess format matrices
        type(sparse_matrix), intent(in):: hmat, smat, kmat
        type(matrices), intent(in) :: hval, sval, kval

        call f_err_throw('Not properly linked with ntpoly and libnegf')
    end subroutine negf_driver

end module
