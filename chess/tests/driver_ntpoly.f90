!> @file
!!   Test of matrix multiplication using NTPoly interoperability.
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
program driver_ntpoly_mm
  ! BigPoly
  use bigpolymodule, only : initialize_bigpoly, cleanup_bigpoly
  use conversionmodule, only : chess_to_ntpoly, ntpoly_to_chess
  ! NTPoly
  use processgridmodule, only : constructprocessgrid, destructprocessgrid
  use psmatrixmodule, only : matrix_ps, destructmatrix, copymatrix
  use psmatrixalgebramodule, only : matrixmultiply
  ! CheSS Matrix
  use sparsematrix_base
  use sparsematrix_errorhandling, only : sparsematrix_init_errors
  use sparsematrix_highlevel, only : &
      sparse_matrix_and_matrices_init_from_file_bigdft
  use sparsematrix_init, only : init_matrix_taskgroups_wrapper, &
      write_sparsematrix_info, check_symmetry
  use sparsematrix, only : resize_matrix_to_taskgroup, write_matrix_compressed
  use sparsematrix_timing, only : sparsematrix_initialize_timing_categories, &
      build_dict_info
  ! Etc
  use futile
  use wrapper_MPI
  implicit none
  external :: gather_timings
  ! Parameters
  type(yaml_cl_parse) :: parser !< command line parser
  type(dictionary), pointer :: options
  character(len=1024) :: filename
  integer :: nit, verbosity
  ! Parallel Information
  integer :: iproc, nproc, comm
  ! Timing
  type(dictionary), pointer :: dict_timing_info
  ! Matrices
  type(sparse_matrix), dimension(1) :: smat
  type(matrices) :: matA
  type(matrix_ps) :: ntmat1, ntmat2, ntmat3
  ! Temporary
  integer :: it
  real(mp) :: test
  logical :: symmetric

  ! Initialize flib
  call f_lib_initialize()

  ! Parse the arguments.
  parser=yaml_cl_parse_null()
  call commandline_options(parser)
  call yaml_cl_parse_cmd_line(parser,args=options)
  call yaml_cl_parse_free(parser)

  ! Extract the options to local variables
  filename = options//'filename'
  nit = options//'nit'
  verbosity = options//'verbosity'
  call dict_free(options)

  if (verbosity<1 .or. verbosity>2) then
    call f_err_throw('wrong value for the verbosity, only 1 or 2 is allowed', &
         err_name='GENERIC_ERROR')
  end if

  ! MPI initialization
  call mpiinit()
  iproc = mpirank()
  nproc = mpisize()
  comm = mpiworld()
  call initialize_bigpoly(comm)

  call f_malloc_set_status(iproc = iproc)

  ! Initialize the sparsematrix error handling and timing.
  call sparsematrix_init_errors()
  call sparsematrix_initialize_timing_categories()

  ! Output documents
  if (iproc==0) then
    call yaml_new_document()
  end if
  call f_timing_reset(filename='time.yaml', master = (iproc==0), &
  	   verbose_mode = verbosity > 1)

  ! Read the matrix from file.
  call sparse_matrix_and_matrices_init_from_file_bigdft('serial_text', &
  	   filename, iproc, nproc, comm, smat(1), matA, &
       init_matmul = .true., filename_mult = filename)
  call init_matrix_taskgroups_wrapper(iproc, nproc, comm, .true., 1, smat)
  call resize_matrix_to_taskgroup(smat(1), matA)

  if (iproc==0) then
      call yaml_mapping_open('Matrix properties')
      call write_sparsematrix_info(smat(1), 'Input matrix')
      call yaml_mapping_close()
  end if

  ! Check the symmetry
  symmetric = check_symmetry(smat(1))
  if (.not.symmetric) stop 'ERROR not symmetric'

  ! Convert to ntpoly
  call chess_to_ntpoly(smat(1), matA, ntmat1)
  call copymatrix(ntmat1, ntmat2)
  do it = 1, nit
     call matrixmultiply(ntmat1, ntmat2, ntmat3)
     call copymatrix(ntmat3, ntmat2)
  end do

  ! Convert back to CheSS
  call ntpoly_to_chess(ntmat3, smat(1), matA, iproc, nproc)

  ! Write output
  if (verbosity==2) then
      call write_matrix_compressed(iproc, nproc, comm, 'final result', &
           smat(1), matA)
  end if
  call f_timing_checkpoint(ctr_name = 'CALC', mpi_comm = comm, &
       nproc = nproc, gather_routine=gather_timings)

  ! Cleanup
  call f_timing_checkpoint(ctr_name = 'FINISH', mpi_comm = comm, &
       nproc = nproc, gather_routine = gather_timings)

  call build_dict_info(dict_timing_info)
  call f_timing_stop(mpi_comm = comm, nproc = nproc, &
       gather_routine = gather_timings, dict_info = dict_timing_info)
  call dict_free(dict_timing_info)

  if (iproc==0) then
    call yaml_release_document()
  end if

  ! Matrices
  call deallocate_sparse_matrix(smat(1))
  call deallocate_matrices(matA)
  call destructmatrix(ntmat1)
  call destructmatrix(ntmat2)
  call destructmatrix(ntmat3)

  ! Finalize MPI
  call cleanup_bigpoly()
  call mpifinalize()

  ! Finalize flib
  call f_lib_finalize()
end program

!> Handle processing of command line arguments.
subroutine commandline_options(parser)
  use yaml_parse
  use dictionaries, only: dict_new,operator(.is.)
  implicit none
  type(yaml_cl_parse),intent(inout) :: parser

  call yaml_cl_parse_option(parser,'filename','matrix.dat', &
       'input file name','f', &
       dict_new('Usage' .is. &
                'File name from which the sparse matrix is read', &
                'Allowed values' .is. 'String'))

  call yaml_cl_parse_option(parser,'nit','1', &
       'number of iterations','n', &
       dict_new('Usage' .is. &
                'Number of matrix matrix multiplications to be performed', &
                'Allowed values' .is. 'Integer'))

  call yaml_cl_parse_option(parser,'verbosity','2', &
       'verbosity of the output','v', &
       dict_new('Usage' .is. &
                'If the verbosity is high, the final result will'// &
                ' be printed to the screen', &
                'Allowed values' .is. 'Integer. Only 1 or 2 is possible'))

end subroutine commandline_options