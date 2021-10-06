!> @file
!! Constrained DFT (based on linear version)
!! @author
!!    Copyright (C) 2007-2013 BigDFT group
!!    This file is distributed under the terms of the
!!    GNU General Public License, see ~/COPYING file
!!    or http://www.gnu.org/copyleft/gpl.txt .
!!    For the list of contributors, see ~/AUTHORS


!> Module to perform constrained DFT calculations
module constrained_dft
  use module_base
  use sparsematrix_base, only: sparse_matrix, matrices
  use dynamic_memory
  implicit none

  private

  ! these two types are only needed to build the weight matrix
  type, public :: fragment_constraint_components
    integer :: frag ! fragment which this information is associated to
    integer :: spin ! should be 1 for optical case
    ! variables which are relevant for electronic and optical constraints
    integer :: ncomp ! number of orbitals which contribute
    integer, dimension(:), pointer :: orbital_indices
    real(gp), dimension(:), pointer :: orbital_weights
  end type fragment_constraint_components

  type, public :: input_constraint_data
     integer :: constraint_type  ! can be spatial, charge_transfer, optical or electronic

     ! electronic
     integer :: nfrags_orbital
     type(fragment_constraint_components), dimension(:), pointer :: orbital_frag_constraints
     real(gp), dimension(:), pointer :: orbital ! orbital in the SF basis

     ! optical
     integer :: excitation_type ! singlet or triplet
     integer :: nfrags_electron, nfrags_hole ! this should be 1 in the hole case, unless you want to somehow merge fragments??
     type(fragment_constraint_components), dimension(:), pointer :: electron_frag_constraints, hole_frag_constraints
     real(gp), dimension(:), pointer :: hole, electron ! hole and electron orbitals in the SF basis
 
     ! spatial
     integer :: nfrags_spatial
     type(fragment_constraint_components), dimension(:), pointer :: spatial_frag_constraints

     ! CT
     integer :: nfrags_source, nfrags_dest
     type(fragment_constraint_components), dimension(:), pointer :: source_frag_constraints, dest_frag_constraints
  end type input_constraint_data

  ! the following two types are the only ones used externally
  type, public :: constraint_data
     real(gp) :: lag_mult ! the Lagrange multiplier used to enforce the constraint
     type(sparse_matrix) :: weight_matrix ! matrix elements of the weight function
     type(matrices) :: weight_matrix_ ! matrix elements of the weight function
  end type constraint_data

  type, public :: cdft_data
     real(kind=8),dimension(:),pointer :: psit_c, psit_f ! ground state SFs - needed for defining orbital constraint
     integer :: num_constraints ! the number of constraint objects, which should correspond to the length of constraints
     type(constraint_data),dimension(:),pointer :: constraints ! the list of constraints to be imposed
     type(input_constraint_data),dimension(:),pointer :: input_constraints ! the input data associated with the list of constraints to be imposed
  end type cdft_data

  public :: cdft_from_dict
  public :: nullify_cdft_data, cdft_data_free, cdft_data_allocate

contains

  subroutine nullify_cdft_data(cdft)
    implicit none
    type(cdft_data), intent(out) :: cdft

    integer :: i
    
    nullify(cdft%constraints)
    nullify(cdft%input_constraints)
    nullify(cdft%psit_c)
    nullify(cdft%psit_f)
    cdft%num_constraints = 0

  end subroutine nullify_cdft_data

  subroutine cdft_data_free(cdft)
    implicit none
    type(cdft_data), intent(inout) :: cdft

    character(len=200), parameter :: subname='cdft_data_free'
    integer :: i

    call f_free_ptr(cdft%psit_c)
    call f_free_ptr(cdft%psit_f)
    do i=1,cdft%num_constraints
      call constraint_data_free(cdft%constraints(i))
      ! to be written:
      !call input_constraint_data_free(cdft%input_constraints(i))
    end do
    do i=1,cdft%num_constraints
      call nullify_constraint_data(cdft%constraints(i))
      ! to be written:
      !call nullify_input_constraint_data(cdft%input_constraints(i))
    end do
    if (associated(cdft%constraints)) then
       deallocate(cdft%constraints)
    end if
    if (associated(cdft%input_constraints)) then
       deallocate(cdft%input_constraints)
    end if
    call nullify_cdft_data(cdft)

  end subroutine cdft_data_free

  subroutine cdft_data_allocate(cdft,ham,collcom)
    use sparsematrix_base, only: sparse_matrix, sparsematrix_malloc_ptr, &
         SPARSE_FULL, assignment(=),copy_sparse_matrix
    use communications_base, only: comms_linear
    implicit none
    type(cdft_data), intent(inout) :: cdft
    type(sparse_matrix), intent(in) :: ham
    type(comms_linear), intent(in) :: collcom

    character(len=200), parameter :: subname='cdft_data_allocate'
    integer :: i

    call f_routine(id='cdft_data_allocate')
    do i=1,cdft%num_constraints
      call constraint_data_allocate(cdft%constraints(i),ham)
    end do
    cdft%psit_c = f_malloc_ptr(collcom%ndimind_c,id='cdft%psit_c')
    cdft%psit_f = f_malloc_ptr(7*collcom%ndimind_f,id='cdft%psit_f')

    call f_release_routine()

  end subroutine cdft_data_allocate

  subroutine nullify_constraint_data(constraint)
    use sparsematrix_base, only: sparse_matrix_null, matrices_null
    implicit none
    type(constraint_data), intent(out) :: constraint
    constraint%lag_mult = 0.0_gp
    constraint%weight_matrix = sparse_matrix_null()
    constraint%weight_matrix_ = matrices_null()
  end subroutine nullify_constraint_data

  subroutine constraint_data_free(constraint)
    use sparsematrix_base, only: deallocate_sparse_matrix, deallocate_matrices
    implicit none
    type(constraint_data), intent(inout) :: constraint

    character(len=200), parameter :: subname='constraint_data_free'

    call deallocate_sparse_matrix(constraint%weight_matrix)
    call deallocate_matrices(constraint%weight_matrix_)
    call nullify_constraint_data(constraint)
  end subroutine constraint_data_free

  subroutine constraint_data_allocate(constraint,ham)
    use sparsematrix_base, only: sparse_matrix, sparsematrix_malloc_ptr, &
         SPARSE_FULL, assignment(=),copy_sparse_matrix
    implicit none
    type(constraint_data), intent(inout) :: constraint
    type(sparse_matrix), intent(in) :: ham

    character(len=200), parameter :: subname='constraint_data_allocate'
    !!integer :: istat

    call f_routine(id='constraint_data_allocate')
    !call sparse_copy_pattern(ham, cdft%weight_matrix, bigdft_mpi%iproc, subname)
    call copy_sparse_matrix(ham, constraint%weight_matrix)
    !cdft%weight_matrix_%matrix_compr=f_malloc_ptr(cdft%weight_matrix%nvctr,id='cdft%weight_matrix%matrix_compr')
    constraint%weight_matrix_%matrix_compr=sparsematrix_malloc_ptr(constraint%weight_matrix,iaction=SPARSE_FULL, &
                                                                   id='constraint%weight_matrix%matrix_compr')

    call f_release_routine()

  end subroutine constraint_data_allocate



  subroutine cdft_from_dict(dict,cdft)
  !subroutine cdft_from_dict(cdft)
    use dictionaries
    implicit none
    type(dictionary), pointer :: dict
    type(cdft_data), intent(out) :: cdft
    !local variables
    type(dictionary), pointer :: dict_tmp
    integer :: iconstraint

    call nullify_cdft_data(cdft)

    cdft%num_constraints = dict_len(dict)
    allocate(cdft%input_constraints(cdft%num_constraints))
    allocate(cdft%constraints(cdft%num_constraints))

    ! loop over the list of constraints which are present
    iconstraint = 1
    dict_tmp=>dict_iter(dict)
    do while(associated(dict_tmp))
       ! should we also have a nullify input_constraints routine here? or is it enough if we are setting defaults when we read the dict?
       call input_constraint_from_dict(dict_tmp,cdft%input_constraints(iconstraint),cdft%constraints(iconstraint))
print*,'cdft_from_dict',cdft%input_constraints(iconstraint)%nfrags_electron,cdft%input_constraints(iconstraint)%nfrags_hole
       dict_tmp=>dict_next(dict_tmp)
       iconstraint = iconstraint + 1
    end do

  end subroutine cdft_from_dict


  subroutine input_constraint_from_dict(dict,input_constraint,constraint)
    use dictionaries
    implicit none
    type(dictionary), pointer :: dict
    type(input_constraint_data), intent(out) :: input_constraint
    type(constraint_data), intent(out) :: constraint
    !local variables
    type(dictionary), pointer :: dict_tmp, dict_tmp2
    integer :: ifrag

    call nullify_constraint_data(constraint)

    dict_tmp=>dict_iter(dict)
    do while(associated(dict_tmp))
       select case(trim(dict_key(dict_tmp)))

       case('Vc')
           constraint%lag_mult = dict_tmp
print*,'Vc',constraint%lag_mult
       case('constraint_type')
           input_constraint%constraint_type = dict_tmp
print*,'constraint',input_constraint%constraint_type
       case('excitation_type')
          input_constraint%excitation_type = dict_tmp
print*,'excitation',input_constraint%excitation_type
       case('electron')
           input_constraint%nfrags_electron = dict_len(dict_tmp)
print*,'electron',input_constraint%nfrags_electron
           allocate(input_constraint%electron_frag_constraints(input_constraint%nfrags_electron))
           ifrag = 1
           dict_tmp2=>dict_iter(dict_tmp)
           do while(associated(dict_tmp2))
              call fragment_constraint_components_from_dict(dict_tmp2, input_constraint%electron_frag_constraints(ifrag))
              ifrag = ifrag + 1
              dict_tmp2=>dict_next(dict_tmp2)
           end do

       case('hole')
           input_constraint%nfrags_hole = dict_len(dict_tmp)
print*,'hole',input_constraint%nfrags_hole
           allocate(input_constraint%hole_frag_constraints(input_constraint%nfrags_hole))
           ifrag = 1
           dict_tmp2=>dict_iter(dict_tmp)
           do while(associated(dict_tmp2))
              call fragment_constraint_components_from_dict(dict_tmp2, input_constraint%hole_frag_constraints(ifrag))
              ifrag = ifrag + 1
              dict_tmp2=>dict_next(dict_tmp2)
           end do

       case('orbital')
print*,'orbital'
           ! should this be 1 or can an electronic excitation have more than one orbital component?
           input_constraint%nfrags_orbital = dict_len(dict_tmp)
           allocate(input_constraint%orbital_frag_constraints(input_constraint%nfrags_orbital))
           ifrag = 1
           dict_tmp2=>dict_iter(dict_tmp)
           do while(associated(dict_tmp2))
              call fragment_constraint_components_from_dict(dict_tmp2, input_constraint%orbital_frag_constraints(ifrag))
              ifrag = ifrag + 1
              dict_tmp2=>dict_next(dict_tmp2)
           end do

       case('source')
print*,'source'
           input_constraint%nfrags_source = dict_len(dict_tmp)
           allocate(input_constraint%source_frag_constraints(input_constraint%nfrags_source))
           ifrag = 1
           dict_tmp2=>dict_iter(dict_tmp)
           do while(associated(dict_tmp2))
              call fragment_constraint_components_from_dict(dict_tmp2, input_constraint%source_frag_constraints(ifrag))
              ifrag = ifrag + 1
              dict_tmp2=>dict_next(dict_tmp2)
           end do

       case('destination')
print*,'destination'
           input_constraint%nfrags_dest = dict_len(dict_tmp)
           allocate(input_constraint%dest_frag_constraints(input_constraint%nfrags_dest))
           ifrag = 1
           dict_tmp2=>dict_iter(dict_tmp)
           do while(associated(dict_tmp2))
              call fragment_constraint_components_from_dict(dict_tmp2, input_constraint%dest_frag_constraints(ifrag))
              ifrag = ifrag + 1
              dict_tmp2=>dict_next(dict_tmp2)
           end do

       case('spatial')
print*,'spatial'
           input_constraint%nfrags_spatial = dict_len(dict_tmp)
           allocate(input_constraint%spatial_frag_constraints(input_constraint%nfrags_spatial))

       !case default
           ! do we put an error message here (and in the other routines) in case of invalid input?
!print*,'???',dict_tmp

       end select

       dict_tmp=>dict_next(dict_tmp)
    end do

print*,'input_constraint_bla',input_constraint%nfrags_electron,input_constraint%nfrags_hole

  end subroutine input_constraint_from_dict


  subroutine fragment_constraint_components_from_dict(dict,frag_constraint) !,tmp_in)
     use dictionaries
     implicit none
     type(dictionary), pointer :: dict
     type(fragment_constraint_components), intent(out) :: frag_constraint
!integer, intent(in) :: tmp_in
     !local variables
     type(dictionary), pointer :: iter, orb_iter
     integer :: iorb
     character(len=24) :: orb_str
  
     ! example inputs:
  
     ! Vc should be positive
     !constrained_dft:
     !  - {Vc: 1, constraint_type: optical, excitation_type: singlet, 
     !     hole: {frag: 1, orbitals: HOMO}, 
     !     electron: { {frag: 1, orbitals: {LUMO: 0.5, LUMO+1: 0.3}}, {frag: 2, orbitals: {LUMO: 0.1}} }
  
     ! spatial seems a silly name, but if we use source or target it's ambiguous as the sign changes
     ! on the other hand, using source and target it could be mixed up with the CT case 
     !constrained_dft:
     !  - {Vc: 0.5, constraint_type: spatial, ???: {frag: 23, spin: 2}}
     !  - {Vc: 0.5, constraint_type: spatial, ???: {frag: 3, spin: 2}}
  
     ! only danger is that if Vc changes sign source and target flip - do we insist Vc should be +ve?
     !constrained_dft:
     !  - {Vc: 0.5, constraint_type: charge_transfer,
     !    source: {frag: 1, spin: 1}, target: {frag: 2, spin: 2}}
  
    ! somewhere we should set default values, when/where is the best place to do this?  have a nullify routine, or a different approach?
    ! if we want to set defaults in an intelligent way, this is where we would need constraint_type
! TODO: check if we enter this routine at all....
print*,'in fragment_constraint_components_from_dict' 
     nullify(iter)
     do while(iterating(iter,on=dict))
!print*, dict_key(iter), dict_value(iter)
         select case(dict_key(iter))
         case('fragment')
            frag_constraint%frag = iter
print*,'fragment',frag_constraint%frag
         case('spin')
            frag_constraint%spin = iter
print*,'spin',frag_constraint%spin
         case('orbitals')
            frag_constraint%ncomp = dict_size(iter)  ! we could eventually remove this variable and other size-related ones, but keeping for now
print*,'ncomp',frag_constraint%ncomp
            frag_constraint%orbital_indices = f_malloc_ptr(frag_constraint%ncomp,id='orbital_indices')
            frag_constraint%orbital_weights = f_malloc_ptr(frag_constraint%ncomp,id='orbital_weights')
            nullify(orb_iter)
            iorb = 1
            do while(iterating(orb_iter,on=iter))
               orb_str = dict_key(orb_iter)
               read(orb_str,*) frag_constraint%orbital_indices(iorb)
!frag_constraint%orbital_indices(iorb) = tmp_in
               frag_constraint%orbital_weights(iorb) = orb_iter
print*,frag_constraint%frag,iorb,frag_constraint%orbital_indices(iorb),frag_constraint%orbital_weights(iorb)
               iorb = iorb + 1
            end do
         end select
     end do

  end subroutine fragment_constraint_components_from_dict


end module constrained_dft
