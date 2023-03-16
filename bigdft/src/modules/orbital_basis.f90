!> @file
!! Datatypes and associated methods relative to the localization regions
!! @author
!!    Copyright (C) 2007-2015 BigDFT group
!!    This file is distributed under the terms of the
!!    GNU General Public License, see ~/COPYING file
!!    or http://www.gnu.org/copyleft/gpl.txt .
!!    For the list of contributors, see ~/AUTHORS
!> Datatypes for localization regions descriptors
module orbitalbasis
  use module_precisions
  use locregs
  use f_enums
  use Poisson_Solver, only: coulomb_operator
  use module_xc, only: xc_info
  use module_types, only: orbitals_data,local_zone_descriptors
  use communications_base, only: comms_linear, comms_cubic
  use dictionaries, only: f_err_throw
  use locreg_operations, only: confpot_data
  use rhopotential, only: local_operator
  use f_utils
  use f_precisions
  implicit none
  private

  integer, parameter :: NONE=-1

  type, public :: transposed_descriptor
     integer :: nspin !< spin multiplicity
     integer :: nup,ndown !<orbitals up and down
     integer :: nkpts !< number of k points
     !> lookup array indicating the dimensions
     !! for the overlap matrices in each quantum numbers
     type(locreg_descriptors), pointer :: Glr
     integer, dimension(:,:), pointer :: ndim_ovrlp
     type(comms_cubic), pointer :: comms           !< communication objects for the cubic approach (can be checked to be
     type(comms_linear), pointer :: collcom        !< describes collective communication
     type(comms_linear), pointer :: collcom_sr     !< describes collective communication for the calculation of th
  end type transposed_descriptor

  !> iterator in the subspace of the wavefunctions
  type, public :: subspace
     integer :: ncplx !<  real(1) and complex (2) arrays
     integer :: nvctr !< number of components
     integer :: norb !< number of orbitals
     integer :: ispin !< spin index
     integer :: ikpt !< k-point id
     real(gp) :: kwgt !< k-point weight
     !>pointer on the occupation numbers of the subspace
     real(gp), dimension(:), pointer :: occup_ptr
     real(wp), dimension(:), pointer :: phi_wvl
     integer :: matrix_size !< size of all the matrices on the subspaces
     integer :: matrix_zip_size !< size of all the matrices on the subspaces for a zipped iterator
     !>metadata
     integer :: ispsi
     integer :: ispsi_prev
     integer :: ikptp
     integer :: ise !<for occupation numbers
     integer :: ise_prev
     type(orbital_basis), pointer :: ob
     !>secondary iterator to zip subspace iterations
     type(subspace), pointer :: s2
  end type subspace

!  type, public :: support_function_descriptor
  type, public :: direct_descriptor
  !> wavelet localisation region (@todo gaussian part) for sfd)
     type(locreg_descriptors), pointer :: lr
!!$     integer :: ilr !inwhichlocreg or ilr
  end type direct_descriptor


  type, public :: orbital_basis
!!$     integer :: nbasis !< number of basis elements
!!$     integer :: npsidim_comp  !< Number of elements inside psi in the components distribution scheme
     !> descriptor of each support function, of size nbasis
     type(direct_descriptor), dimension(:), pointer :: dd
     type(transposed_descriptor) :: td
     type(orbitals_data), pointer :: orbs !<metadata for the application of the hamiltonian
     type(confpot_data), dimension(:), pointer :: confdatarr !< data for the confinement potential
     real(wp), dimension(:), pointer :: phis_wvl !<coefficients in compact form for all the local sf
     real(wp), dimension(:), pointer :: phis_wvl_t !<coefficients in compact form for all the local sf, transposed form

     type(orbitals_data), pointer :: orbsocc !< orbs for occupied states in case orbs is for virtual
     real(wp), dimension(:), pointer :: psirocc !< occupied wavefunction in real space in case phis are for virtual
end type orbital_basis


  type, public :: ket ! support_function
     integer :: nphidim  !< Number of elements inside psi in the orbitals distribution scheme
     integer :: ispsi !< Shift in the global array to store phi_wvl
     type(locreg_descriptors), pointer :: lr
     !id
     integer :: iorb
     !> spin
     integer:: nspin,nspinor,ispin
     !> complex
     integer :: ncplx
     !> number of components
     integer :: n_ket
     real(gp), dimension(3) :: kpoint
     real(gp) :: kwgt,occup,spinval
     type(confpot_data) :: confdata
     real(wp), dimension(:), pointer :: phi_wvl !<coefficient
     !>starting address of potential
     integer :: ispot
     !> metadata for the progress bar 
     type(f_progress_bar) :: pbar
     integer :: pbunit=NONE
     !> original orbital basis
     type(orbital_basis), pointer :: ob => null() !to be checked if it implies explicit save attribute
     !> dimensions associated to the ket pointer, rank two
     integer(f_long), dimension(2) :: ket_dims
     !> number of localisation regions and current ilr
     integer :: nlrp,ilr,ilr_max,ilr_min,iorbp,ikpt,ikpt_max
  end type ket

  public :: ob_ket_map,orbital_basis_iterator,ket_next_locreg,ket_next
  public :: apply_local_potential
  public :: orbital_basis_associate,orbital_basis_release,test_iterator,ket_next_kpt,ob_transpose,ob_untranspose
  public :: ob_subket_ptr,ob_ss_psi_map
  public :: subspace_next,subspace_iterator_zip,ob_ss_matrix_map,subspace_iterator

  type :: local_potential_iterator
     integer :: npot, ispin, ilr
     real(wp), dimension(:), pointer :: pot
     real(wp), dimension(:), pointer :: potSIC
     real(wp), dimension(:), pointer :: potExctX

     !> workarrays for local potential application
     real(wp), dimension(:), pointer :: psir
     real(wp), dimension(:), pointer :: psir_noconf
     real(wp), dimension(:), pointer :: vsicpsir

     type(local_operator), pointer :: parent
  end type local_potential_iterator

contains

  pure subroutine nullify_transposed_descriptor(td)
    implicit none
    type(transposed_descriptor), intent(out) :: td

    td%nspin     =f_none()
    td%nup       =f_none()
    td%ndown     =f_none()
    td%nkpts     =f_none()
    td%ndim_ovrlp=f_none()
    nullify(td%comms)
    nullify(td%collcom)
    nullify(td%collcom_sr)
  end subroutine nullify_transposed_descriptor

  pure subroutine nullify_orbital_basis(ob)
    implicit none
    type(orbital_basis), intent(out) :: ob
    nullify(ob%dd)
    nullify(ob%orbs)
    call nullify_transposed_descriptor(ob%td)
    nullify(ob%confdatarr)
    nullify(ob%phis_wvl,ob%phis_wvl_t)
    nullify(ob%orbsocc, ob%psirocc)
  end subroutine nullify_orbital_basis

  !>to determine the size that it is really allocated
  function sizeof(dd)
    use f_precisions
    implicit none
    type(direct_descriptor), dimension(:), pointer :: dd
    integer :: sizeof
    !local variables
    type(direct_descriptor), dimension(3) :: ddtmp
    integer(f_address) :: a0,a1

    a1=f_loc(ddtmp(3))
    a0=f_loc(ddtmp(2))
    sizeof=int(a1-a0)

  end function sizeof
    

  !>this subroutine is not reinitializing each component of the
  !! iterator as some of them has to be set by the 'next' functions
  !pure 
  subroutine nullify_ket(k)
    use f_precisions, only: UNINITIALIZED
    use locreg_operations, only: nullify_confpot_data
    use yaml_output, only: yaml_mapping_close
    implicit none
    type(ket), intent(inout) :: k

    !the orbital id
    k%iorb=-1
    k%nspin=-1
    k%nspinor=-1
    k%kpoint(1)=UNINITIALIZED(k%kpoint(1))
    k%kpoint(2)=UNINITIALIZED(k%kpoint(2))
    k%kpoint(3)=UNINITIALIZED(k%kpoint(3))
    k%kwgt=UNINITIALIZED(k%kwgt)
    k%occup=UNINITIALIZED(k%occup)
    k%spinval=UNINITIALIZED(k%spinval)
    call nullify_confpot_data(k%confdata)
    k%ispot=-1
    nullify(k%phi_wvl)
    nullify(k%ob)
    k%ket_dims=-1
    if (k%pbunit /= NONE) then
       call yaml_mapping_close(unit=k%pbunit)
    end if
  end subroutine nullify_ket

  function orbital_basis_iterator(ob,progress_bar,unit,id) result(it)
    use yaml_output
    implicit none
    type(orbital_basis), intent(in), target :: ob
    logical, intent(in), optional :: progress_bar
    integer, intent(in), optional :: unit !< makes sense only if dump_progress_bar is .true.
    character(len=*), intent(in), optional :: id !< name of the iteration
    type(ket) :: it
    !local variables
    logical :: pbyes
    integer :: pbunt
    character(len=128) :: pbname

    call nullify_ket(it)
    it%ob => ob
    !number of parallel localization regions
    if (associated(ob%dd)) then
       it%nlrp = size(ob%dd)
    else
       it%nlrp=0
    end if
    !minimum value of locreg
    it%ilr_min=minval(ob%orbs%inwhichlocreg(ob%orbs%isorb+1:ob%orbs%isorb+ob%orbs%norbp))
    !zero value
    it%ilr=it%ilr_min-1
    !last value
    it%ilr_max=maxval(ob%orbs%inwhichlocreg(ob%orbs%isorb+1:ob%orbs%isorb+ob%orbs%norbp))
    !start orbital
    it%iorbp=0
    !start kpoint
    if (ob%orbs%norbp>0) then
       it%ikpt=ob%orbs%iokpt(1)-1
    else
       it%ikpt=-1
    end if
    !end kpoint
    it%ikpt_max=maxval(ob%orbs%iokpt)
    
    pbyes=.false.
    if (present(progress_bar)) pbyes=progress_bar
    if (.not. pbyes) return
    !here follow the treatment for the progress bar
    call yaml_get_default_stream(it%pbunit)
    if (present(unit)) it%pbunit=unit
    pbname='Orbital Iterations'
    if (present(id)) pbname=id
    call yaml_mapping_open(pbname,unit=it%pbunit)
    it%pbar=f_progress_bar_new(nstep=ob%orbs%norbp)

  end function orbital_basis_iterator

  !>change the status of the iterator in the begininng of the next locreg (in the same kpoint)
  function ket_next_locreg(it,ikpt) result(ok)
    implicit none
    type(ket), intent(inout) :: it
    !>desired kpoint. When absent, the function is legal only
    !! if the number of k-point is equal to one
    integer, intent(in), optional :: ikpt
    logical :: ok
    !local variablesmul
    integer :: ikpt_tmp

    ok=ket_is_valid(it)
!print *,'valid',ok,it%ilr,it%ilr_max,it%ikpt,it%ikpt_max,associated(it%ob)
    if (.not. ok) return

    if (present(ikpt)) then
       ikpt_tmp=ikpt
    else
       if (it%ob%orbs%nkpts > 1 .and. it%ilr_max > 1) &
            call f_err_throw('When more thank one kpt is present function'//&
            ' ket_next_locreg must have kpt specified',&
            err_name='BIGDFT_RUNTIME_ERROR')
       if (it%ob%orbs%norbp > 0) then
          ikpt_tmp=max(it%ikpt,minval(it%ob%orbs%iokpt))
       else
          ikpt_tmp=1
       end if
       it%ikpt=ikpt_tmp
    end if
!print *,'there',ok,it%ilr,ikpt_tmp
    find_next_lr: do while(it%ilr <= it%ilr_max)
       it%ilr=it%ilr+1
       if (dosome(it, it%ilr,ikpt_tmp)) exit find_next_lr
    end do find_next_lr
    ok= it%ilr <= it%ilr_max
!print *,'here',ok,it%ilr
    if (.not. ok ) then
       if (present(ikpt)) then
          it%ilr=it%ilr_min
       else
          call nullify_ket(it)
          return
       end if
    end if

    if (ok) call update_ket(it)

    it%iorbp=0

  end function ket_next_locreg

  !>change the status of the iterator in the begininng of the next kpoint
  function ket_next_kpt(it) result(ok)
    implicit none
    type(ket), intent(inout) :: it
    logical :: ok

    ok=ket_is_valid(it)
!print *,ok,associated(it%ob),it%ilr,it%ilr_max,it%ikpt,it%ikpt_max
    if (.not. ok) return

    find_next_kpt: do while(it%ikpt <= it%ikpt_max)
       it%ikpt=it%ikpt+1
       it%ilr=it%ilr_min
       if (dosome_lr(it,it%ikpt)) exit find_next_kpt
    end do find_next_kpt
!print *,'here',it%ikpt,it%ikpt_max
    it%ilr=it%ilr-1 !for future usage with next locreg
    ok= it%ikpt <= it%ikpt_max
    if (.not. ok) then
       call nullify_ket(it)
       return
    end if

    if (ok) call update_ket(it)

    it%iorbp=0

  end function ket_next_kpt

  function ket_is_valid(it) result(ok)
    implicit none
    type(ket), intent(inout) :: it
    logical :: ok
    !local variables
    logical :: noorb
    ok=.not. associated(it%ob) .or. it%ilr > it%ilr_max .or. &
         it%ikpt > it%ikpt_max
    ok=.not. ok
    noorb=.false.
    if (associated(it%ob)) noorb= it%ob%orbs%norbp==0
    !if we are at the end, nullify the iterator
    if ((it%ilr > it%ilr_max .and. it%ikpt > it%ikpt_max) .or. noorb)&
         call nullify_ket(it)

  end function ket_is_valid


  function ket_next(it,ilr,ikpt) result(ok)
    implicit none
    type(ket), intent(inout) :: it
    integer, intent(in), optional :: ilr,ikpt
    logical :: ok
    !local variables
    integer :: ikpt_tmp

    ok=ket_is_valid(it)
!print *,'ket next',ok
    if (.not. ok) return

    !this is the most particular case, everything should match
    if (present(ilr) .and. present(ikpt)) then
       ok=dosome(it,ilr,ikpt)
    !the ilr is provided, therefore we know the kpt
    !(at least it is the sole one)
    else if (present(ilr)) then
!print *,'here',ilr,it%ilr,it%ikpt
       ok=dosome(it,ilr,it%ikpt)
!if the locregs are over but there are more than one kpt then increase
       if (.not. ok .and. it%ikpt < it%ikpt_max) then
          !this means that next_locreg has not been called
          !therefore re-increase the locreg index
          it%ikpt=it%ikpt+1
          !this should be one as otherwise both the iterators should be called
          if (it%ilr /= it%ilr_min) &
               call f_err_throw('Internal error in ket_next',err_name='BIGDFT_RUNTIME_ERROR')
          ok=dosome(it,ilr,it%ikpt)
       end if
!print *,'there',ilr,it%ilr,it%ikpt,it%iorbp
    !if only the kpt is provided, we might have to find the first valid
    !locreg
    else if (present(ikpt)) then
!print *,'again',it%iorbp,it%ikpt,it%ilr
       ok = dosome_lr(it,ikpt)
       if (.not. ok .and. it%ilr < it%ilr_max) then
          !this means that next_locreg has not been called
          !therefore re-increase the locreg index
          it%ilr=it%ilr+1
          ok = dosome_lr(it,ikpt)
       end if
       if (.not. ok) it%ilr=it%ilr_min
!print *,'again',it%iorbp,it%ikpt,it%ilr,ok
    else
    !increment the localization region
    !first increment the orbital, otherwise the locreg, otherwise k-point
       ikpt_tmp=max(it%ikpt,minval(it%ob%orbs%iokpt)) !to avoid the first useless passage
!print *,'here',it%ilr,ikpt_tmp,it%iorbp
       find_next_ikpt: do while( .not. dosome_lr(it,ikpt_tmp) .and.&
            ikpt_tmp <= it%ikpt_max)
          ikpt_tmp=ikpt_tmp+1
          it%ilr=it%ilr_min
       end do find_next_ikpt
!print *,'there',it%ilr,ikpt_tmp,it%iorbp
       it%ikpt=ikpt_tmp
       ok= it%ikpt <= it%ikpt_max
       !the nullification of the ket here makes sense only for the unspecified case
       if (.not. ok) then
          call nullify_ket(it)
          return
       end if
    end if

    !at this point the iorbp and ilr are determined, the iterator can be updated
    if (ok) call update_ket(it)

  end function ket_next


  !> Find next valid iorb in this lr
  !! put iorbp to zero if ilr_tmp is not found
  function dosome(it,ilr_tmp,ikpt_tmp)
    implicit none
    type(ket), intent(inout) :: it
    integer, intent(in) :: ilr_tmp,ikpt_tmp
    logical :: dosome
    dosome=.false.
    find_iorb: do while(.not. dosome .and. it%iorbp < it%ob%orbs%norbp)
       it%iorbp=it%iorbp+1
       !check if this localisation region is used by one of the orbitals
       dosome = (it%ob%orbs%inwhichlocreg(it%iorbp+it%ob%orbs%isorb) == ilr_tmp) .and. &
            (it%ob%orbs%iokpt(it%iorbp) == ikpt_tmp)
!print *,'dosome',dosome,it%iorbp,ikpt_tmp,ilr_tmp,it%ob%orbs%iokpt(it%iorbp)
    end do find_iorb
    if (.not. dosome) it%iorbp=0
  end function dosome


  function dosome_lr(it,ikpt) result(ok)
    implicit none
    type(ket), intent(inout) :: it
    integer, intent(in) :: ikpt
    logical :: ok
    !local variables
    integer :: ilr_tmp

    ilr_tmp=it%ilr
    find_next_ilr_k: do while(.not. dosome(it,ilr_tmp,ikpt) .and. &
         ilr_tmp <= it%ilr_max)
       ilr_tmp=ilr_tmp+1
    end do find_next_ilr_k
    it%ilr=ilr_tmp
    ok= it%ilr <= it%ilr_max
    if (.not. ok) it%iorbp=0
  end function dosome_lr


  subroutine update_ket(k)
    use yaml_output, only: dump_progress_bar
    use locregs
    implicit none
    type(ket), intent(inout) :: k
    !local variables
    integer :: ikpt,iorbq,nvctr
    !the orbital id
    k%iorb=k%ob%orbs%isorb+k%iorbp
    k%nspin=k%ob%orbs%nspin
    k%nspinor=k%ob%orbs%nspinor
    !k-point, spin and confinement
    ikpt=k%ob%orbs%iokpt(k%iorbp)
    if (ikpt /= k%ikpt) call f_err_throw('Internal error in update ket',err_name='BIGDFT_RUNTIME_ERROR')
    k%kpoint=k%ob%orbs%kpts(:,ikpt)
    if (k%nspinor > 1) then !which means 2 or 4
       k%ncplx=2
       k%n_ket=k%nspinor/2
    else
       k%n_ket=1
       if (all(k%kpoint == 0.0_gp)) then
          k%ncplx=1
       else
          k%ncplx=2
       end if
    end if

    k%kwgt=k%ob%orbs%kwgts(ikpt)
    k%occup=k%ob%orbs%occup(k%iorb)
    k%spinval=k%ob%orbs%spinsgn(k%iorb)
    k%ispin=merge(1,2,k%spinval==1.0_gp)
    if (associated(k%ob%confdatarr)) k%confdata=k%ob%confdatarr(k%iorbp)
    !shifts metadata
    k%ispot=k%ob%orbs%ispot(k%iorbp)
    !find the psi shift for the association
    k%ispsi=1
    if (associated(k%ob%dd)) then
       do iorbq=1,k%iorbp-1
          nvctr=array_dim(k%ob%dd(iorbq)%lr)
          k%ispsi=k%ispsi+nvctr*k%nspinor
       end do
       k%lr=>k%ob%dd(k%iorbp)%lr
       k%nphidim=array_dim(k%lr)*k%nspinor
       k%ket_dims(1)=k%lr%bit%mesh%ndim
       k%ket_dims(2)=int(k%nspinor,f_long)
    end if
    if (associated(k%ob%phis_wvl)) k%phi_wvl=>ob_ket_map(k%ob%phis_wvl,k)
    if (k%pbunit /= NONE) then
       call dump_progress_bar(k%pbar,step=k%iorbp,unit=k%pbunit)
    end if
  end subroutine update_ket

  function ob_ket_map(ob_ptr,it,ispinor,ncplx)
    use f_precisions, only: f_address,f_loc
    use module_bigdft_arrays, only: f_subptr
    implicit none
    real(wp), dimension(:), target :: ob_ptr !<coming from orbital_basis
    type(ket), intent(in) :: it
    integer, intent(in), optional :: ispinor
    integer, intent(in), optional :: ncplx

    real(wp), dimension(:), pointer :: ob_ket_map

    !ob_ket_map => ob_ptr(it%ispsi:it%ispsi+it%nphidim-1)
    ob_ket_map => f_subptr(ob_ptr,from=it%ispsi,size=it%nphidim)
    if (present(ispinor)) then
       ob_ket_map=>suborbital_(ob_ket_map,it%lr,ispinor,ncplx)
    end if
  end function ob_ket_map
  !the iterator must go in order of localization regions

  function ob_subket_ptr(it,ispinor,ncplx) result(k)
    implicit none
    type(ket), intent(in) :: it
    integer, intent(in) :: ispinor
    integer, intent(in), optional :: ncplx
    real(wp), dimension(:), pointer :: k

    k => suborbital_(it%phi_wvl,it%lr,ispinor,ncplx)

  end function ob_subket_ptr

  function suborbital_(orb_ptr,lr,ispinor,ncplx) result(k)
    use module_bigdft_arrays
    use locregs
    implicit none
    real(wp), dimension(:), intent(in), target :: orb_ptr !<coming from orbital_basis
    type(locreg_descriptors), intent(in) :: lr
    integer, intent(in) :: ispinor
    integer, intent(in), optional :: ncplx
    real(wp), dimension(:), pointer :: k
    !local variables
    integer :: istart,nvctr,ncomp
    ncomp=1
    if (present(ncplx)) ncomp=ncplx
    nvctr=array_dim(lr)
    istart=(ispinor-1)*nvctr

    k => f_subptr(orb_ptr,istart+1 .to. istart+nvctr*ncomp)

  end function suborbital_

  !> This function gives the number of components
  !! if the ket is in non-colinear spin description, this value is four
  !! otherwise it counts the number of complex components of the key
  !! result is one for real functions
  pure function nspinor(spin_enum)
    implicit none
    type(f_enumerator), intent(in) :: spin_enum
    integer :: nspinor
!!$    if (spin_enum.hasattr. 'NONCOLL') then
!!$       nspinor=4
!!$    else
!!$    end if
    nspinor=1
  end function nspinor

  !>provides a zipped iterator. Verify that 
  !! zipping is possible. Then each of the iterator can be used 
  !! identically
  subroutine subspace_iterator_zip(ob1,ob2,ss1,ss2)
    implicit none
    type(orbital_basis), intent(in), target :: ob1,ob2
    type(subspace), intent(out), target :: ss1,ss2

    !first verify the compatibility
    if (ob1%orbs%nkpts /= ob2%orbs%nkpts) then
       call f_err_throw('Inconsistent kpoints',&
            err_name='BIGDFT_RUNTIME_ERROR')
       return
    end if
    if (ob1%td%nspin /= ob2%td%nspin) then
       call f_err_throw('Inconsistent nspin',&
            err_name='BIGDFT_RUNTIME_ERROR')
       return
    end if

    ss1=subspace_iterator(ob1)
    ss2=subspace_iterator(ob2)

    !associate mutually the pointers
    ss1%s2=>ss2
    ss2%s2=>ss1

    !define the zip size
    call zipped_offset(ss1%ob%orbs,ss2%ob%orbs,-1,ss1%ob%td%nspin,&
         -1,ss1%matrix_zip_size)

    ss1%matrix_zip_size=ss1%matrix_zip_size
    ss2%matrix_zip_size=ss1%matrix_zip_size

  end subroutine subspace_iterator_zip


  function subspace_iterator(ob) result(ss)
    implicit none
    type(orbital_basis), intent(in), target :: ob
    type(subspace) :: ss

    call nullify_subspace(ss)
    ss%ob => ob
    ss%ispin=0
    ss%ikptp=1
    ss%ispsi_prev=1
    ss%ise_prev=0
    ss%matrix_size=&
         ss%ob%td%ndim_ovrlp(ss%ob%td%nspin,ss%ob%orbs%nkpts)
  end function subspace_iterator

  !case of subspace iterators
  pure subroutine nullify_subspace(ss)
    implicit none
    type(subspace), intent(out) :: ss
    ss%ncplx      =f_none()
    ss%nvctr      =f_none()
    ss%norb       =f_none()
    ss%ispin      =f_none()
    ss%ikpt       =f_none()
    ss%kwgt       =f_none()
    ss%occup_ptr  =f_none()
    ss%ispsi      =f_none()
    ss%ispsi_prev =f_none()
    ss%ise        =f_none()
    ss%ise_prev   =f_none()
    ss%matrix_size=f_none()
    ss%matrix_zip_size=f_none()
    nullify(ss%ob)
    nullify(ss%phi_wvl)
    nullify(ss%s2)
  end subroutine nullify_subspace

  pure function subspace_is_valid(it) result(ok)
    implicit none
    type(subspace), intent(in) :: it
    logical :: ok

    ok=associated(it%ob)
  end function subspace_is_valid

  function ob_ss_psi_map(psi,ss) result(psi_ptr)
    use module_bigdft_arrays, only: f_subptr
    implicit none
    real(wp), dimension(:), intent(in), target :: psi
    type(subspace), intent(in) :: ss
    real(wp), dimension(:), pointer :: psi_ptr

    psi_ptr=>f_subptr(psi,from=ss%ispsi,&
       size=ss%nvctr*ss%ncplx*ss%norb)
  end function ob_ss_psi_map

  !>map the matrix pointer at the correct point
  function ob_ss_matrix_map(mat,ss,ss2) result(ptr)
    use module_bigdft_arrays, only: f_subptr
    implicit none
    real(wp), dimension(:), target, intent(in) :: mat
    type(subspace), intent(in) :: ss
    type(subspace), intent(in), optional :: ss2 !<in the acse of a zipped iterator
    real(wp), dimension(:), pointer :: ptr
    !local variables
    integer :: istart,size
    
    if (present(ss2)) then
       call zipped_offset(ss%ob%orbs,ss2%ob%orbs,&
            ss%ispin,ss%ob%td%nspin,ss%ikpt,istart)
       istart=istart+1
       size=ss%norb*ss2%norb*ss%ncplx
    else
       istart=ss%ob%td%ndim_ovrlp(ss%ispin,ss%ikpt-1)+1
       size=ss%norb*ss%norb*ss%ncplx
    end if
    !the change of shape might be verified, but the mechanism
    !of f_subptr implementation should pass to a substructure
    !but on this case the pointer association should be replaced 
    !by the assignment
    ptr=>f_subptr(mat,from=istart,size=size)!,&
              !shape=[ss%ncplx,ss%norb,ss%norb])

  end function ob_ss_matrix_map

  function subspace_next(it) result(ok)
    implicit none
    type(subspace), intent(inout) :: it
    logical  :: ok

    ok=subspace_is_valid(it)
    if (ok) call increment_subspace(it)
    ok=subspace_is_valid(it)
    if (ok .and. associated(it%s2)) then
       call increment_subspace(it%s2)
       if (.not. subspace_is_valid(it%s2)) &
            call f_err_throw('Error in zipped subspace iterator',&
            err_name='BIGDFT_RUNTIME_ERROR')
    end if
  end function subspace_next



  !pure 
  subroutine increment_subspace(it)
    use module_bigdft_mpi
    use module_bigdft_arrays, only: f_subptr
    implicit none
    type(subspace), intent(inout) :: it
    !local variables
    integer :: ncomp,nvctrp,nspinor,ist,norbs

    do
       if (it%ispin < it%ob%td%nspin) then
          it%ispin=it%ispin+1
       else if (it%ikptp < it%ob%orbs%nkptsp) then
          it%ikptp=it%ikptp+1
          it%ispin=1
       else
          !we should verify that the iterator ss2 is also at its end
          if (associated(it%s2)) call nullify_subspace(it%s2)
          call nullify_subspace(it)
          exit
       end if

       it%ispsi=it%ispsi_prev
       it%ikpt=it%ob%orbs%iskpts+it%ikptp

       call orbitals_and_components(bigdft_mpi%iproc,it%ikpt,it%ispin,&
            it%ob%orbs,it%ob%td%comms,&
            nvctrp,it%norb,norbs,ncomp,nspinor)
       if (nvctrp == 0) cycle

       if (it%ispin==1) then
          it%ise=0
       else
          it%ise=it%ise_prev
       end if

       it%ise_prev=it%norb

       it%ncplx=1
       it%nvctr=ncomp*nvctrp
       if (nspinor/=1) it%ncplx=2

       it%kwgt=it%ob%orbs%kwgts(it%ikpt)
       ist=(it%ikpt-1)*it%ob%orbs%norb+1+it%ise
       it%occup_ptr=>it%ob%orbs%occup(ist:ist+it%norb-1)

       it%ispsi_prev=it%ispsi_prev+nvctrp*it%norb*nspinor

       if (associated(it%ob%phis_wvl_t)) it%phi_wvl=> ob_ss_psi_map(it%ob%phis_wvl_t,it)
       !it%phi_wvl=>f_subptr(it%ob%phis_wvl_t,from=it%ispsi,&
       !     size=it%nvctr*it%ncplx*it%norb)
       
       exit
    end do

  end subroutine increment_subspace

  function local_potential_iter_new(lt, psi_ob, useConf) result(pot_it)
    use module_precisions
    use module_bigdft_arrays
    use rhopotential
    implicit none
    type(local_potential_iterator) :: pot_it
    type(local_operator), intent(in), target :: lt
    type(orbital_basis), intent(in) :: psi_ob
    logical, intent(in) :: useConf

    type(ket) :: psi_it
    integer(f_long) :: nsize, nspinor

    pot_it%parent => lt

    psi_it = orbital_basis_iterator(psi_ob)
    ! Get the maximal size of the work array psir
    nsize = 0_f_long
    nspinor = 0_f_long
    loop_lr_size: do while(ket_next_locreg(psi_it))
       nsize = max(nsize, psi_it%lr%mesh%ndim)
       nspinor = max(nspinor, psi_it%nspinor)
    end do loop_lr_size
    pot_it%psir = f_malloc_ptr(nsize * nspinor, id = 'psir')

    if (useConf) then
       pot_it%psir_noconf = f_malloc_ptr(nsize * nspinor, id = 'psir_noconf')
    else
       nullify(pot_it%psir_noconf)
    end if

    ! Just shallow copies
    if (lt%SIC%alpha /= 0._gp) then
       pot_it%vsicpsir = f_malloc_ptr(nsize * nspinor, id = 'vsicpsir')
    else
       nullify(pot_it%vsicpsir)
    end if
  end function local_potential_iter_new

  subroutine local_potential_iter_free(pot_it)
    use module_bigdft_arrays
    implicit none
    type(local_potential_iterator), intent(inout) :: pot_it

    call f_free_ptr(pot_it%psir)
    if (associated(pot_it%psir_noconf)) then
       call f_free_ptr(pot_it%psir_noconf)
    end if
    if (associated(pot_it%vsicpsir)) then
       call f_free_ptr(pot_it%vsicpsir)
    end if
  end subroutine local_potential_iter_free
  
  subroutine local_potential_iter_ensure_pot(pot, psi)
    use module_bigdft_arrays
    use rhopotential
    implicit none
    type(local_potential_iterator), intent(inout) :: pot
    type(ket), intent(in) :: psi

    integer(f_long) :: ispot

    pot%npot = psi%nspinor
    if (pot%npot == 2) pot%npot = 1
    pot%pot => f_subptr(pot%parent%pot(psi%ispot), &
         size = psi%lr%mesh%ndim * pot%npot)

    if ((pot%ilr /= psi%ilr .or. pot%ispin /= psi%ispin) .and. associated(pot%parent%comgp%recvBuf)) then
       call extract_potential(psi%ispin, psi%lr, pot%parent%glr, pot%pot, pot%parent%comgp)
    end if
    pot%ispin = psi%ispin
    pot%ilr = psi%ilr

    ispot = psi%lr%mesh%ndim * psi%nspin + 1

    if (pot%parent%SIC%alpha /= 0._gp .and. pot%parent%SIC%approach == 'NK') then
       pot%potSIC => f_subptr(pot%parent%pot(ispot + (psi%iorbp-1)*psi%lr%mesh%ndim*pot%npot), &
            size = psi%lr%mesh%ndim * pot%npot)
    else
       nullify(pot%potSIC)
    end if
    if (pot%parent%exctXcoeff /= 0._gp) then
       pot%potExctX => f_subptr(pot%parent%pot(ispot + (psi%iorbp-1)*psi%lr%mesh%ndim*pot%npot), &
            size = psi%lr%mesh%ndim * pot%npot)
    else
       nullify(pot%potExctX)
    end if
  end subroutine local_potential_iter_ensure_pot

  subroutine local_potential_iter_join(pot,psi,eSIC_DCi,epot,econf)
    use locregs
    use f_precisions
    use locreg_operations, only: psir_to_vpsi
    use module_bigdft_arrays
    use wrapper_linalg, only: axpy
    implicit none
    type(ket), intent(in) :: psi
    type(local_potential_iterator), intent(in) :: pot
    real(gp), intent(out) :: eSIC_DCi, epot
    real(gp), intent(out) :: econf
    !local variables
    integer :: npoints
    real(gp) :: eSICi, fi,hfac

    if (psi%iorbp==0) call f_err_throw('Illegal iorbp for local hamiltonian ket',err_name='BIGDFT_RUNTIME_ERROR')

    epot=0.d0
    econf = 0._gp

    !aliases
    npoints=int(psi%lr%mesh%ndim)
    fi=psi%kwgt*psi%occup

    !calculate the ODP, to be added to VPsi array

    !Perdew-Zunger SIC scheme
    eSIC_DCi=0.0_gp
    if (pot%parent%SIC%alpha /= 0._gp .and. pot%parent%SIC%approach == 'PZ' &
         .and. .not. associated(psi%ob%orbsocc)) then
       !in this scheme the application of the potential is already done
!!$       call PZ_SIC_potential(psi%iorb,psi%lr,psi%ob%orbs,xc,&
!!$            hh,pkernel,psir,vsicpsir,eSICi,eSIC_DCi)
!!$       hfac=fi/product(hh)
       hfac=fi/psi%lr%mesh%volume_element

       call PZ_SIC_potential(psi%nspin,psi%nspinor,hfac,psi%spinval,psi%lr,pot%parent%xc,&
            pot%parent%pkernel,pot%psir,pot%vsicpsir,eSICi,eSIC_DCi)

       !NonKoopmans' correction scheme
    else if (pot%parent%SIC%alpha /= 0._gp .and. pot%parent%SIC%approach == 'NK') then
       !in this scheme first we have calculated the potential then we apply it
!!$       call vcopy(Lzd%Llr(ilr)%d%n1i*Lzd%Llr(ilr)%d%n2i*Lzd%Llr(ilr)%d%n3i*orbs%nspinor,&
!!$            psir(1,1),1,vsicpsir(1,1),1)
       call f_memcpy(src=pot%psir(1),dest=pot%vsicpsir(1),n=npoints*psi%nspinor)
       !for the moment the ODP is supposed to be valid only with one lr
       call psir_to_vpsi(pot%npot,psi%nspinor,psi%lr,pot%potSIC,pot%vsicpsir,eSICi)
    end if

    if (associated(pot%psir_noconf)) then
       call f_memcpy(src = pot%psir(1), dest = pot%psir_noconf(1), n = npoints*psi%nspinor)
       call psir_to_vpsi(pot%npot,psi%nspinor,psi%lr, &
            pot%pot,pot%psir,epot,confdata=psi%confdata, &
            vpsir_noconf=pot%psir_noconf,econf=econf)
    else
       call psir_to_vpsi(pot%npot,psi%nspinor,psi%lr, &
            pot%pot,pot%psir,epot,confdata=psi%confdata)
    end if

    !ODP treatment (valid only for the nlr=1 case)
    if (pot%parent%exctXcoeff /= 0._gp) then !Exact Exchange
       !add to the psir function the part of the potential coming from the exact exchange
       call axpy(npoints,pot%parent%exctXcoeff,pot%potExctX(1),1,pot%psir(1),1)
    else if (pot%parent%SIC%alpha /= 0._gp .and. pot%parent%SIC%approach == 'PZ') then !PZ scheme
       !subtract the sic potential from the vpsi function
       call axpy(npoints*psi%nspinor,-pot%parent%SIC%alpha,pot%vsicpsir(1),1,pot%psir(1),1)
       !add the SIC correction to the potential energy
       epot=epot-pot%parent%SIC%alpha*eSICi
       !accumulate the Double-Counted SIC energy
       !>>>done outside eSIC_DC=eSIC_DC+alphaSIC*eSIC_DCi
    else if (pot%parent%SIC%alpha /= 0._gp .and. pot%parent%SIC%approach == 'NK') then !NK scheme
       !add the sic potential from the vpsi function
       call axpy(npoints*psi%nspinor,pot%parent%SIC%alpha,pot%vsicpsir(1),1,pot%psir(1),1)
       epot=epot+pot%parent%SIC%alpha*eSICi
       !accumulate the Double-Counted SIC energy
       eSIC_DCi=fi*eSICi
    end if
    epot = epot * fi
    econf = econf * fi
    eSIC_DCi = eSIC_DCi * pot%parent%SIC%alpha

  end subroutine local_potential_iter_join

  subroutine apply_local_potential(ob, lt, vpsi, epot, esic, eexctX, ekin, vpsi_noconf, econf)
    use module_precisions
    use locreg_operations
    use rhopotential
    use f_precisions
    use module_bigdft_mpi
    use module_interfaces, only: NK_SIC_potential
    implicit none
    type(orbital_basis), intent(in) :: ob
    type(local_operator), intent(inout) :: lt
    real(gp), intent(out) :: epot, esic
    real(gp), intent(inout) :: eexctX
    real(wp), dimension(:), intent(inout) :: vpsi
    real(gp), intent(out), optional :: ekin, econf
    real(wp), dimension(:), intent(inout), optional :: vpsi_noconf

    type(workarr_sumrho) :: w
    type(workarr_locham) :: wrk_lh
    type(ket) :: psi_it
    type(local_potential_iterator) :: pot_it
    integer :: nbox, ispinor, nlr
    integer(f_long) :: ispot
    real(gp) :: epot_psi, econf_psi, ekin_psi, eSIC_DCi, eNKSIC
    type(locreg_descriptors), dimension(:), allocatable :: llr
    real(wp), dimension(:), pointer :: vpsi_ptr
    real(wp), dimension(:), pointer :: vpsi_noconf_ptr
    
    epot = 0._gp
    eSIC = 0._gp
    if (present(econf)) econf = 0._gp
    if (present(ekin)) ekin = 0._gp

    if (lt%exctXcoeff /= 0._gp) then
       if (.not. associated(lt%pkernel%kernel)) call f_err_throw(&
            'ERROR(apply_local_potential): Poisson Kernel must be associated in Exct case',&
            err_name='BIGDFT_RUNTIME_ERROR')
       ispot = lt%Glr%mesh%ndim * ob%orbs%nspin + 1
       if (associated(ob%psirocc) .and. associated(ob%orbsocc)) then
          !exact exchange for virtual orbitals (needs psirocc)
          !here we have to add the round part
          call exact_exchange_potential_virt(bigdft_mpi%iproc,bigdft_mpi%nproc, &
               ob%orbs%nspin,lt%Glr,ob%orbsocc,ob%orbs,lt%dpbox,lt%pkernel,ob%psirocc,ob%phis_wvl_t,lt%pot(ispot))
          eexctX = 0._gp
       else
          !here the condition for the scheme should be chosen
          if (eexctX /= UNINITIALIZED(eexctX)) then
             call exact_exchange_potential(ob,bigdft_mpi%iproc,bigdft_mpi%nproc, &
                  lt%Glr,lt%dpbox,lt%pkernel,lt%pot(ispot),eexctX)
          else
             call exact_exchange_potential_op2p(ob, &
                  bigdft_mpi%iproc,bigdft_mpi%nproc, &
                  lt%glr,lt%pkernel,lt%pot(ispot),eexctX)
          end if
          eexctX = -lt%exctXcoeff * eexctX
       end if
    else
       eexctX = 0._gp
    end if

    eNKSIC = 0._gp
    if (lt%SIC%alpha /= 0._gp) then
       if (.not. associated(lt%pkernel%kernel)) call f_err_throw(&
            'ERROR(apply_local_potential): Poisson Kernel must be associated in SIC case',&
            err_name='BIGDFT_RUNTIME_ERROR')
       if (lt%SIC%approach == 'NK') then
          ispot = lt%Glr%mesh%ndim * ob%orbs%nspin + 1
          !put fref=1/2 for the moment
          if (associated(ob%orbsocc) .and. associated(ob%psirocc)) then
             call NK_SIC_potential(lt%Glr,ob%orbs,lt%xc,lt%SIC%fref,&
                  lt%glr%mesh%hgrids,&
                  lt%pkernel,ob%phis_wvl,lt%pot(ispot),eNKSIC,&
                  potandrho=ob%psirocc)
          else
             call NK_SIC_potential(lt%Glr,ob%orbs,lt%xc,lt%SIC%fref,&
                  lt%glr%mesh%hgrids,&
                  lt%pkernel,ob%phis_wvl,lt%pot(ispot),eNKSIC)
          end if
          eNKSIC = eNKSIC * lt%SIC%alpha
       end if
    end if
    
    if (.not. present(ekin)) then
       nlr = 0
       allocate(llr(ob%orbs%norbp))
       psi_it = orbital_basis_iterator(ob)
       loop_nlr: do while(ket_next_locreg(psi_it))
          nlr = nlr + 1
          llr(nlr) = psi_it%lr
       end do loop_nlr
       call initialize_work_arrays_sumrho(nlr, llr, .true., w)
       deallocate(llr)
    end if

    !loop on the localisation regions (so to create one work array set per lr)
    pot_it = local_potential_iter_new(lt, ob, present(vpsi_noconf))
    psi_it = orbital_basis_iterator(ob)
    loop_lr: do while(ket_next_locreg(psi_it))
       !initialise the work arrays
       if (present(ekin)) then
          call initialize_work_arrays_locham(psi_it%lr,psi_it%nspinor,wrk_lh)
       else
          call initialize_work_arrays_sumrho(psi_it%lr,.false.,w)
       end if

       pot_it%ilr = UNINITIALIZED(pot_it%ilr)
       pot_it%ispin = UNINITIALIZED(pot_it%ispin)

       loop_psi_lr: do while(ket_next(psi_it,ilr=psi_it%ilr))
          nbox = int(psi_it%lr%mesh%ndim)

          if (present(ekin)) then
             call daub_to_isf_locham(psi_it%nspinor,psi_it%lr,wrk_lh,psi_it%phi_wvl,pot_it%psir)
          else
             do ispinor=1,psi_it%nspinor
                call daub_to_isf(psi_it%lr,w,psi_it%phi_wvl(1+(ispinor-1) * nbox), &
                     pot_it%psir(1+(ispinor-1) * nbox))
             end do
          end if

          call local_potential_iter_ensure_pot(pot_it, psi_it)
          call local_potential_iter_join(pot_it, psi_it, eSIC_DCi, epot_psi, econf_psi)

          vpsi_ptr => ob_ket_map(vpsi,psi_it)
          if (present(ekin)) then
             call isf_to_daub_kinetic(psi_it%lr,&
                  psi_it%kpoint(1),psi_it%kpoint(2),psi_it%kpoint(3),psi_it%nspinor,wrk_lh,&
                  pot_it%psir,vpsi_ptr,ekin_psi)
          else
             do ispinor=1,psi_it%nspinor
                call isf_to_daub(psi_it%lr,w,pot_it%psir(1+nbox*(ispinor-1)), &
                     vpsi_ptr(1+nbox*(ispinor-1)))
             end do
          end if
          if (present(vpsi_noconf) .and. .not. present(ekin)) then
             vpsi_noconf_ptr => ob_ket_map(vpsi_noconf,psi_it)
             do ispinor=1,psi_it%nspinor
                call isf_to_daub(psi_it%lr,w,pot_it%psir_noconf(1+nbox*(ispinor-1)), &
                     vpsi_noconf_ptr(1+nbox*(ispinor-1)))
             end do
          end if

          epot = epot + epot_psi
          eSIC = eSIC + eSIC_DCi
          if (present(econf)) econf = econf + econf_psi
          if (present(ekin)) ekin = ekin + ekin_psi * psi_it%kwgt*psi_it%occup
       enddo loop_psi_lr

       if (present(ekin)) call deallocate_work_arrays_locham(wrk_lh)
    end do loop_lr
    call local_potential_iter_free(pot_it)

    if (.not. present(ekin)) call deallocate_work_arrays_sumrho(w)

    !sum the external and the BS double counting terms
    eSIC = eSIC - eNKSIC
  end subroutine apply_local_potential

  subroutine orbital_basis_associate(ob,orbs,Lzd,Glr,comms,confdatarr,&
       nspin,phis_wvl,orbsocc,psirocc,id)
    use module_bigdft_arrays
    use f_precisions
    use module_bigdft_errors
    use module_bigdft_profiling
    implicit none
    type(orbital_basis), intent(inout) :: ob
    integer, intent(in), optional :: nspin
    type(comms_cubic), intent(in), optional, target :: comms
    type(orbitals_data), intent(in), optional, target :: orbs
    type(local_zone_descriptors), intent(in), optional, target :: Lzd
    type(locreg_descriptors), intent(in), optional, target :: Glr !< in the case where only one Lrr is needed
    type(confpot_data), dimension(:), optional, intent(in), target :: confdatarr
    character(len=*), intent(in), optional :: id !<id of the calling routine
    real(wp), dimension(:), target, optional :: phis_wvl
    type(orbitals_data), intent(in), optional, target :: orbsocc
    real(wp), dimension(:), target, optional :: psirocc
    !other elements have to be added (comms etc)
    !local variables
    integer :: ilr,iorb

    call f_routine(id='orbital_basis_associate')

    !nullification
    call nullify_orbital_basis(ob)

    if (present(orbs)) then
       ob%orbs => orbs
       if (present(comms)) then
          ob%td%comms => comms
          ob%td%nspin=orbs%nspin
          if (present(nspin)) ob%td%nspin=nspin
          ob%td%ndim_ovrlp = f_malloc_ptr([1.to.ob%td%nspin, 0.to.orbs%nkpts],id='ndim_ovrlp')
          call dimension_ovrlp(ob%td%nspin,ob%orbs,ob%td%ndim_ovrlp)
       end if
    end if

    if (.not. present(orbs) .and. (present(Lzd) .or. present(Glr))) &
         call f_err_throw('orbs should be present with lzd or glr',err_name='BIGDFT_RUNTIME_ERROR')

    if (present(Lzd)) then
       allocate(ob%dd(orbs%norbp))
       !the allocation did not crashed therefore update the database
       if (present(id)) then
          call f_update_database(int(orbs%norbp,f_long),sizeof(ob%dd),1,&
               f_loc(ob%dd),'dd',id,info='')
       else
          call f_update_database(int(orbs%norbp,f_long),sizeof(ob%dd),1,&
               f_loc(ob%dd),'dd','orbital_basis_associate',info='')
       end if
       
       do iorb=1,orbs%norbp
          ilr=orbs%inwhichlocreg(iorb+orbs%isorb)
          ob%dd(iorb)%lr => Lzd%Llr(ilr)
       end do

       if (present(comms)) ob%td%Glr => Lzd%Glr
    else if (present(Glr)) then
       allocate(ob%dd(orbs%norbp))
       do iorb=1,orbs%norbp
          ob%dd(iorb)%lr => Glr
       end do
       if (present(comms)) ob%td%Glr => Glr
    end if

    if (present(confdatarr))  ob%confdatarr=>confdatarr

    if (present(phis_wvl)) ob%phis_wvl => phis_wvl

    if (present(orbsocc)) ob%orbsocc => orbsocc

    if (present(psirocc)) ob%psirocc => psirocc

    !before using any iterator whatsoever, let us probe
    !its behaviour
    call probe_iterator(ob)

    call f_release_routine()

  end subroutine orbital_basis_associate

  subroutine orbital_basis_release(ob)
    use module_bigdft_mpi
    use module_bigdft_arrays
    use f_precisions
    implicit none
    type(orbital_basis), intent(inout) :: ob
    !local variables
    integer(f_long) :: isize
    integer(f_address) :: iadd

    !nullification and reference counting (when available)
    if (associated(ob%dd)) then
       isize=int(size(ob%dd),f_long)
       iadd=f_loc(ob%dd)
       deallocate(ob%dd)
       nullify(ob%dd)
       call f_purge_database(isize,sizeof(ob%dd),iadd,'dd','orbital_basis_release')
    end if
    call f_free_ptr(ob%td%ndim_ovrlp)
    if (bigdft_mpi%nproc >1) call f_free_ptr(ob%phis_wvl_t)
    call nullify_orbital_basis(ob)
  end subroutine orbital_basis_release

  !ensure that the wavefunction is transposed
  subroutine ob_transpose(ob,psi)
    use communications, only: transpose_v
    use module_bigdft_mpi
    use module_bigdft_arrays
    use locregs
    implicit none
    type(orbital_basis), intent(inout) :: ob
    real(wp), dimension(:), target, optional :: psi
    !local variables
    integer :: psisize,wsize
    real(wp), dimension(:), allocatable :: work
    real(wp), dimension(:), pointer :: psi_data,psit_data

    if (present(psi)) then
       psit_data => psi
       psi_data => psi
       wsize=1
       if (bigdft_mpi%nproc > 1 ) then
          wsize=max(ob%orbs%npsidim_orbs,ob%orbs%npsidim_comp)
          psit_data=f_malloc_ptr(wsize,id='psit')
       end if
    else
       psisize=max(ob%orbs%npsidim_orbs,ob%orbs%npsidim_comp)
       wsize=1
       if (.not. associated(ob%phis_wvl_t)) then
          if (bigdft_mpi%nproc > 1 ) then
             ob%phis_wvl_t=f_malloc_ptr(psisize,id='phis_wvl_t')
             wsize=psisize
          else
             ob%phis_wvl_t=>ob%phis_wvl
          end if
       end if
       psi_data=>ob%phis_wvl
       psit_data => ob%phis_wvl_t
    end if

    work=f_malloc(wsize,id='work')

    call transpose_v(bigdft_mpi%iproc,bigdft_mpi%nproc,&
         ob%orbs,array_dim(ob%td%Glr),ob%td%comms,&
         psi_data,work,psit_data) !optional
    
    call f_free(work)

    if (present(psi) .and. bigdft_mpi%nproc >1) then
       call f_memcpy(src=psit_data,dest=psi)
       call f_free_ptr(psit_data)
    end if

  end subroutine ob_transpose

  !ensure that the wavefunction is transposed
  subroutine ob_untranspose(ob)
    use module_bigdft_arrays
    use module_bigdft_mpi
    use communications, only: untranspose_v
    use locregs
    implicit none
    type(orbital_basis), intent(inout) :: ob
    !local variables
    integer :: psisize,wsize
    real(wp), dimension(:), allocatable :: work

    psisize=max(ob%orbs%npsidim_orbs,ob%orbs%npsidim_comp)

    wsize=1
    if (bigdft_mpi%nproc> 1) wsize=psisize
    work=f_malloc(psisize,id='work')

    call untranspose_v(bigdft_mpi%iproc,bigdft_mpi%nproc,&
         ob%orbs,array_dim(ob%td%Glr),ob%td%comms,&
         ob%phis_wvl_t,work,ob%phis_wvl) !optional

    call f_free(work)

  end subroutine ob_untranspose




!!>  !here we should prepare the API to iterate on the transposed orbitals
!!>  !the orbitals should be arranged in terms of the quantum number
!!>  alag = f_malloc0(ob%nmatrix,id='alag')
!!>  qn=subspace_iterator(ob)
!!>  do while(subspace_next(qn))
!!>     psi_ptr=>ob_qn_map(psi,qn)
!!>     hpsi_ptr=>ob_qn_map(hpsi,qn)
!!>     lambda_ptr=>ob_qn_matrix_map(alag,qn)
!!>
!!>     call subspace_matrix(symm,psi_ptr,hpsi_ptr,&
!!>          qn%ncmplx,qn%nvctr,qn%norb,lambda_ptr)
!!>
!!>  end do
!!>
!!>  !allreduce
!!>  qn=subspace_iterator(ob)
!!>  do while(subspace_next(qn))
!!>     psi_ptr=>ob_qn_map(psi,qn)
!!>     hpsi_ptr=>ob_qn_map(hpsi,qn)
!!>
!!>     lambda_ptr=>ob_qn_matrix_map(alag,qn)
!!>
!!>     call lagrange_multiplier(symm,qn%occup_ptr,&
!!>          qn%ncmplx,qn%norb,lambda_ptr,trace)
!!>
!!>      if (qn%accumulate) then
!!>         occ=qn%kwgt*real(3-orbs%nspin,gp)
!!>         if (nspinor == 4) occ=qn%kwgt
!!>         scprsum=scprsum+occ*trace
!!>      end if
!!>
!!>      call subspace_update(qn%ncmplx,qn%nvctr,qn%norb,&
!!>           hpsi_ptr,lambda_ptr,psi_ptr)
!!>
!!>
!!>  end do
!!>

!!$
!!$  it=orbital_basis_iter(orb_basis,onatom='Pb')
!!$  do while(iter_next(it))
!!$
!!$  end do
!!$
!!$
!!$
!!$  call f_pointer_alias(start,end,src=phis_wvl,dest=phi_wvl,fallback=phi_add)
!!$
!!$  phi_wvl => phis_wvl(istart:iend)
!!$
!!$
!!$  subroutine overlap_matrix(phi,chi)
!!$ type(orbitals_basis), intent(inout) :: phi,chi
!!$
!!$ associated(phi%td%comms,target=chi%td%comms)
!!$
!!$  subroutine orthogonalize(orb_basis)

!!$  subroutine find_fragment_electrons(astruct_frag,nelpsp,astruct_glob)
!!$    use module_atoms
!!$    !iterate over the atoms of the fragment
!!$    !iterate above atoms
!!$    it=atoms_iter(astruct_frg)
!!$    !python metod
!!$    nelec=0
!!$    do while(atoms_iter_next(it))
!!$       it_glob=atoms_iter(astruct_glob,ontypes=.true.)
!!$       do while(atoms_iter_next(it_glob))
!!$          if (it_glob%name == it%name) then
!!$             nelec=nelec+nelpsp(it_glob%ityp)
!!$             exit
!!$          end if
!!$       end do
!!$    end do
!!$
!!$  end subroutine find_fragment_electrons
!!$
!!$  subroutine find_nn(astruct_frg,rxyz0,rxyz_nn)
!!$    dist = f_malloc(astruct_frg%nat,id='dist')
!!$    ipiv = f_malloc(astruct_frg%nat,id='ipiv')
!!$
!!$
!!$
!!$    !iterate over the atoms of the fragment
!!$    !iterate above atoms
!!$    it=atoms_iter(astruct_frg)
!!$    !python metod
!!$    do while(atoms_iter_next(it))
!!$       dist(it%iat)=-sqrt((it%rxyz-rxyz0)**2)
!!$    end do
!!$    ! sort atoms into neighbour order
!!$    call sort_positions(ref_frags(ifrag_ref)%astruct_frg%nat,dist,ipiv)
!!$
!!$    do iat=1,min(4,ref_frags(ifrag_ref)%astruct_frg%nat)
!!$       rxyz4_ref(:,iat)=rxyz_ref(:,ipiv(iat))
!!$       rxyz4_new(:,iat)=rxyz_new(:,ipiv(iat))
!!$    end do
!!$
!!$    call f_free(ipiv)
!!$    call f_free(dist)
!!$
!!$  end subroutine find_nn
!!$
!!$  !this loop fills the data of the support functions
!!$
!!$  if (cubic) then
!!$     call find_cubic_trans(cubic_tr)
!!$  end if
!!$
!!$  it=orbital_basis_iterator(orbs_basis)
!!$  do while(iter_is_valid(it))
!!$
!!$     !find transformation to apply to SF
!!$     if (linear) then
!!$        if (infrag) then
!!$           rxyz_ref
!!$           nat_frag
!!$        else
!!$           call find_nn(...,it%locregCenter,rxyz_ref)
!!$           nat_frag=min(4,astruct%nat)
!!$        end if
!!$        call find_frag_trans(nat_frag,rxyz_ref,rxyz_new,frag_trans)
!!$     else
!!$        frag_trans= cubic_tr
!!$     end if
!!$

!!$     if (disk) then
!!$        call readold()
!!$     end if
!!$
!!$     if (restart) then
!!$        call reformat_support_function(reformat_strategy,frag_trans,lr_old(it%ialpha),psi_old(it%ialpha),&
!!$             it%lr,it%sf)
!!$     end if
!!$
!!$  end do

  subroutine test_iterator(ob)
    use yaml_output
    implicit none
    type(orbital_basis), intent(in) :: ob
    type(ket) :: it

    !iterate over all the orbitals
    !iterate over the orbital_basis
    it=orbital_basis_iterator(ob)
    do while(ket_next(it))
       call yaml_map('Locreg, orbs',[it%ilr,it%iorb,it%iorbp])
       call yaml_map('associated lr',associated(it%lr))
    end do

    !iterate over the orbital_basis
    it=orbital_basis_iterator(ob)
    loop_lr: do while(ket_next_locreg(it))
       call yaml_map('Locreg2',it%ilr)
       call yaml_map('associated lr',associated(it%lr))
       loop_iorb: do while(ket_next(it,ilr=it%ilr))
          call yaml_map('Locreg2, orbs',[it%ilr,it%iorb,it%iorbp])
       end do loop_iorb
    end do loop_lr
  end subroutine test_iterator

  !>confirm the iterator coincides with the provided information
  function verify_subspace(ss,ispin,ikpt,ikptp,nvctr,&
       ncplx,norb,ispsi,ise,kwgt) result(ok)
    implicit none
    type(subspace), intent(in) :: ss
    integer, intent(in) :: ispin,ikpt,ikptp,nvctr,ncplx,norb,ispsi,ise
    real(gp), intent(in) :: kwgt
    logical :: ok
    !local variables
    logical, parameter :: debug_flag=.false.

    ok=.true.

    ok=ss%ispin==ispin
    if (debug_flag) print *,'ispin',ss%ispin,ispin,ok
    if (.not. ok) return
    ok=ss%ikpt==ikpt
    if (debug_flag) print *,'ikpt',ss%ikpt,ikpt,ok
    if (.not. ok) return
    ok=ss%ikptp==ikptp
    if (debug_flag) print *,'ikptp',ss%ikptp,ikptp,ok
    if (.not. ok) return
    ok=ss%nvctr==nvctr
    if (debug_flag) print *,'nvctr',ss%nvctr,nvctr,ok
    if (.not. ok) return
    ok=ss%ncplx==ncplx
    if (debug_flag) print *,'ncplx',ss%ncplx,ncplx,ok
    if (.not. ok) return
    ok=ss%norb==norb
    if (debug_flag) print *,'norb',ss%norb,norb,ok
    if (.not. ok) return
    ok=ss%ispsi==ispsi
    if (debug_flag) print *,'ispsi',ss%ispsi,ispsi,ok
    if (.not. ok) return
    ok=ss%ise==ise
    if (debug_flag) print *,'ise',ss%ise,ise,ok
    if (.not. ok) return
    ok=ss%kwgt==kwgt
    if (debug_flag) print *,'kwgt',ss%kwgt,kwgt,ok
    if (.not. ok) return
  end function verify_subspace

  !>confirm the iterator coincides with the provided information
  function verify_iterator(it,iorb,ilr,ikpt,ispsi) result(ok)
    implicit none
    type(ket), intent(in) :: it
    integer, intent(in), optional :: iorb,ilr,ispsi,ikpt
    logical :: ok
    !local variables
    logical, parameter :: debug_flag=.false.

    ok=.true.

    if (present(iorb)) then
       ok=it%iorbp==iorb
       if (debug_flag) print *,'iorb',it%iorbp,iorb,ok
    end if
    if (.not. ok) return
    if (present(ilr)) then
       ok= it%ilr==ilr
       if (debug_flag) print *,'ilr',it%ilr,ilr,ok
    end if
    if (.not. ok) return
    if (present(ikpt)) then
       ok= it%ikpt==ikpt
       if (debug_flag) print *,'ikpt',it%ikpt,ikpt,ok
    end if
    if (.not. ok) return
    if (present(ispsi)) then
       ok= it%ispsi == ispsi
       if (debug_flag) print *,'ispsi',it%ispsi,ispsi,ok
    end if
  end function verify_iterator


  !> verify that the iterator performs the same operations of the (nested) loops
  subroutine probe_iterator(ob)
    use yaml_strings
    use module_bigdft_arrays
    use module_bigdft_mpi
    use locregs
    implicit none
    type(orbital_basis), intent(in) :: ob
    type(ket) :: it
    type(subspace) :: ss
    !local variables
    !logical, parameter :: debug_flag=.true.
    logical :: doso,increase
    integer :: iorb,ikpt,ilr,isorb,ieorb,ispsi,ispsi_k,nsp,nkptp,ikptp
    integer :: ispin,ise,nvctrp,norb,norbs,ncomp,nspinor,ncomponents,ncomplex
    logical, dimension(:), allocatable :: totreat

    totreat=f_malloc(ob%orbs%norbp,id='totreat')

    !first test the different API of the iterators

    !loop over all the orbitals regardless of the order
    !this should always work
    totreat=.true.
    it=orbital_basis_iterator(ob)
    do while(ket_next(it))
       if (.not. totreat(it%iorbp)) &
            call f_err_throw('Error for iterator (1), iorb='+it%iorbp,err_name='BIGDFT_RUNTIME_ERROR')
       totreat(it%iorbp)=.false.
    end do
!print *,'totreat',totreat
    if (any(totreat)) &
         call f_err_throw('Error for iterator (1), not all orbitals treated',&
         err_name='BIGDFT_RUNTIME_ERROR')
    !other version of the loop, by locreg
    !this would only work if there is only one k-point
    if (ob%orbs%nkpts ==1 .or. maxval(ob%orbs%inwhichlocreg)==1) then
       totreat=.true.
       it=orbital_basis_iterator(ob)
       do while(ket_next_locreg(it))
          !this would cycle on the locreg of this kpoint
          do while(ket_next(it,ilr=it%ilr))
             if (.not. totreat(it%iorbp)) &
                  call f_err_throw('Error for iterator (2), iorb='+iorb,err_name='BIGDFT_RUNTIME_ERROR')
             totreat(it%iorbp)=.false.
          end do
       end do
       if (any(totreat)) &
            call f_err_throw('Error for iterator (2), not all orbitals treated',&
            err_name='BIGDFT_RUNTIME_ERROR')
    end if

    !this also should always work
    totreat=.true.
    it=orbital_basis_iterator(ob)
    do while(ket_next_kpt(it))
       !this loop would cycle into the orbitals of this kpoint
       !regardless of the locreg
       do while(ket_next(it,ikpt=it%ikpt))
!print *,'iorb',it%iorbp,it%ilr,it%ikpt
          if (.not. totreat(it%iorbp)) &
               call f_err_throw('Error for iterator (3), iorb='+iorb,err_name='BIGDFT_RUNTIME_ERROR')
          totreat(it%iorbp)=.false.
       end do
    end do
!print *,'totreat',totreat
    if (any(totreat)) &
         call f_err_throw('Error for iterator (3), not all orbitals treated',&
         err_name='BIGDFT_RUNTIME_ERROR')


    !this is the most explicit case and should always be OK
    totreat=.true.
    it=orbital_basis_iterator(ob)
    do while(ket_next_kpt(it))
       !this loop would cycle into the locreg of this kpoint
       do while (ket_next_locreg(it,ikpt=it%ikpt))
          !this loop would cycle into the orbitals of this kpoint
          !and of this locreg
          do while(ket_next(it,ikpt=it%ikpt,ilr=it%ilr))
             if (.not. totreat(it%iorbp)) &
                  call f_err_throw('Error for iterator (4), iorb='+iorb,err_name='BIGDFT_RUNTIME_ERROR')
             totreat(it%iorbp)=.false.
          end do
       end do
    end do
!print *,'totreat',totreat
    if (any(totreat)) &
         call f_err_throw('Error for iterator (4), not all orbitals treated',&
         err_name='BIGDFT_RUNTIME_ERROR')

    nkptp=0
    if (ob%orbs%norbp > 0) nkptp=ob%orbs%iokpt(ob%orbs%norbp)-ob%orbs%iokpt(1)+1
    totreat=.true.
    it=orbital_basis_iterator(ob)
    do while(ket_next_kpt(it))
       ikptp=it%ikpt-ob%orbs%iokpt(1)+1
       if (.not. totreat(ikptp)) &
            call f_err_throw('Error for iterator (5), iorb='+iorb,err_name='BIGDFT_RUNTIME_ERROR')
       totreat(ikptp)=.false.
    end do
    !print *,'totreat',totreat
    if (any(totreat(1:nkptp))) &
         call f_err_throw('Error for iterator (5), not all orbitals treated',&
         err_name='BIGDFT_RUNTIME_ERROR')

    !then there is also the case without the orbitals, iterate only on k_points

    !reverse testing

    totreat=.true.
    !iterate over all the orbitals
    it=orbital_basis_iterator(ob)
    !first test the behaviour of the iterator in the normal loop, unordered
    do iorb=1,ob%orbs%norbp
       increase=ket_next(it)
       !check that all the
       if (.not. totreat(it%iorbp) .and. increase) then
          call f_err_throw('Error for iterator, iorb='+iorb,err_name='BIGDFT_RUNTIME_ERROR')
          return
       end if
       totreat(it%iorbp)=.false.
    end do
    if (ket_next(it) .or. any(totreat)) then
       call f_err_throw('Error for iterator, still valid at the end of the number of iterations',&
            err_name='BIGDFT_RUNTIME_ERROR')
       return
    end if


    !then test the iterator by ordering the wavefunctions in terms of localisation regions, for only one kpoint
    if ((ob%orbs%nkpts == 1 .or. maxval(ob%orbs%inwhichlocreg)==1) .and. associated(ob%dd)) then
       isorb=1
       ieorb=ob%orbs%norbp
       ispsi_k=1
       totreat=.true.
       it=orbital_basis_iterator(ob)
       loop_lr: do ilr=1,it%ilr_max !here the traditional loop was up to nlr, but now we do not know it anymore
          !do something only if at least one of the orbitals lives in the ilr
          doso=.false.
          do iorb=isorb,ieorb
             doso = (ob%orbs%inwhichlocreg(iorb+ob%orbs%isorb) == ilr)
             if (doso) exit
          end do
          if (.not. doso) cycle loop_lr
          increase=ket_next_locreg(it)
          if (.not. (verify_iterator(it,ilr=ilr) .and. increase)) then
             call f_err_throw('Error for iterator, ilr='+ilr,err_name='BIGDFT_RUNTIME_ERROR')
             return
          end if
          ispsi=ispsi_k
          !loop for the wavefunctions
          do iorb=isorb,ieorb
             if (ob%orbs%inwhichlocreg(iorb+ob%orbs%isorb) /= ilr) then
                !increase ispsi to meet orbital index
                ispsi=ispsi+array_dim(ob%dd(iorb)%lr)*ob%orbs%nspinor
                cycle
             end if
             increase=ket_next(it,ilr=it%ilr)
             if (.not. (verify_iterator(it,iorb=iorb,ispsi=ispsi) .and. increase ) .and. .not. totreat(it%iorbp)) then
                call f_err_throw('Error for iterator, ilr='+ilr//' iorb='+iorb,err_name='BIGDFT_RUNTIME_ERROR')
                return
             end if
             totreat(it%iorbp)=.false.
             ispsi=ispsi+array_dim(ob%dd(iorb)%lr)*ob%orbs%nspinor
          end do
          if (ket_next(it,ilr=it%ilr)) then
             call f_err_throw('Error for iterator, still valid at the end of the number of iterations, ilr='+ilr,&
                  err_name='BIGDFT_RUNTIME_ERROR')
             return
          end if
          ispsi_k=ispsi
       end do loop_lr
       if (ket_next_locreg(it) .or. any(totreat)) then
          call f_err_throw('Error for iterator, still valid at the end of the number of ilr iterations, ilr='+ilr,&
               err_name='BIGDFT_RUNTIME_ERROR')
          return
       end if
    end if

    !let us now probe the behaviour of the iterator with respect to the
    !kpoints only
    if (associated(ob%dd)) then
       if (ob%orbs%norbp >0)ikpt=ob%orbs%iokpt(1)
       ispsi_k=1
       totreat=.true.
       it=orbital_basis_iterator(ob)
       loop_kpt: do
          !specialized treatment
          if (ob%orbs%norbp ==0) then
             increase=ket_next_kpt(it)
             increase=ket_next(it,ikpt=it%ikpt)
             if (increase) then
                call f_err_throw(&
                     'Error for iterator, still valid at the end of the zero number of kpt iterations, ikpt='+ikpt,&
                     err_name='BIGDFT_RUNTIME_ERROR')
                return
             end if
             exit loop_kpt
          end if
          call orbs_in_kpt(ikpt,ob%orbs,isorb,ieorb,nsp)

          increase=ket_next_kpt(it)
          if (.not. (verify_iterator(it,ikpt=ikpt) .and. increase)) then
             call f_err_throw('Error for iterator, ikpt='+ikpt,err_name='BIGDFT_RUNTIME_ERROR')
             return
          end if

          !localisation regions loop
          loop_lrk: do ilr=1,it%ilr_max
             !do something only if at least one of the orbitals lives in the ilr
             doso=.false.
             do iorb=isorb,ieorb
                doso = (ob%orbs%inwhichlocreg(iorb+ob%orbs%isorb) == ilr)
                if (doso) exit
             end do
             if (.not. doso) cycle loop_lrk
             ispsi=ispsi_k
             do iorb=isorb,ieorb
                if (ob%orbs%inwhichlocreg(iorb+ob%orbs%isorb) /= ilr) then
                   !increase ispsi to meet orbital index
                   ispsi=ispsi+array_dim(ob%dd(iorb)%lr)*nsp
                   cycle
                end if
                increase=ket_next(it,ikpt=it%ikpt)
                if (.not. (verify_iterator(it,iorb=iorb,ispsi=ispsi) .and. increase ) .and. .not. totreat(it%iorbp)) then
                   call f_err_throw('Error for iterator, ikpt='+ikpt//' iorb='+iorb,err_name='BIGDFT_RUNTIME_ERROR')
                   return
                end if
                totreat(it%iorbp)=.false.

                ispsi=ispsi+array_dim(ob%dd(iorb)%lr)*nsp
             end do

          end do loop_lrk

          !last k-point has been treated
          if (ieorb == ob%orbs%norbp) exit loop_kpt

          ikpt=ikpt+1
          ispsi_k=ispsi

       end do loop_kpt
       if (ket_next_kpt(it) .or. any(totreat)) then
          call f_err_throw('Error for iterator, still valid at the end of the number of kpt iterations, ikpt='+ikpt,&
               err_name='BIGDFT_RUNTIME_ERROR')
          return
       end if
    end if
    call f_free(totreat)

    !When it is possible, perform also the check for the transposed operations
    if (.not. associated(ob%td%comms)) return

    !do it for each of the k-points and separate also between up and down orbitals in the non-collinear case

    totreat=f_malloc(ob%orbs%nkptsp*ob%td%nspin,id='totreat')
    totreat=.true.

    ss=subspace_iterator(ob)
    !old format, check the values
    ispsi=1
    do ikptp=1,ob%orbs%nkptsp
       ikpt=ob%orbs%iskpts+ikptp
       do ispin=1,ob%td%nspin
          if (ispin==1) ise=0
          call orbitals_and_components(bigdft_mpi%iproc,ikpt,ispin,ob%orbs,ob%td%comms,&
               nvctrp,norb,norbs,ncomp,nspinor)
          totreat(ispin+(ikptp-1)*ob%td%nspin)=.false.
          if (nvctrp == 0) cycle

          ncomplex=1
          ncomponents=ncomp*nvctrp
          if (nspinor/=1) ncomplex=2

          increase=subspace_next(ss)
          if (.not. (verify_subspace(ss,ispin,ikpt,ikptp,ncomp*nvctrp,&
               ncomplex,norb,ispsi,ise,ob%orbs%kwgts(ikpt))) &
               .and. increase) then
               call f_err_throw('Error for direct subspace iterator, ikpt='+&
                ikpt+', ispin='+ispin,err_name='BIGDFT_RUNTIME_ERROR')
               return
          end if

          ise=norb
          ispsi=ispsi+nvctrp*norb*nspinor
       end do
    end do
    increase=subspace_next(ss)
    if (increase .or. any(totreat)) then
      call f_err_throw('Error for direct subspace iterator,'//&
      ' still valid at the end of the number of kpt iterations',&
           err_name='BIGDFT_RUNTIME_ERROR')
      return
    end if
    call f_free(totreat)

  end subroutine probe_iterator


end module orbitalbasis
