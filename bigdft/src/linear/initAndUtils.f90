!> @file
!!   Initializations
!! @author
!!   Copyright (C) 2011-2016 BigDFT group
!!   This file is distributed under the terms of the
!!   GNU General Public License, see ~/COPYING file
!!   or http://www.gnu.org/copyleft/gpl.txt .
!!   For the list of contributors, see ~/AUTHORS


subroutine init_foe_wrapper(iproc, nproc, input, orbs_KS, tmprtr, foe_obj)
  use foe_base, only: foe_data
  use foe_common, only: init_foe
  use module_types, only: input_variables, orbitals_data
  use module_bigdft_profiling
  use module_bigdft_errors
  implicit none
  ! Calling arguments
  integer, intent(in) :: iproc, nproc
  type(input_variables), intent(in) :: input
  type(orbitals_data), intent(in) :: orbs_KS
  real(kind=8),intent(in) :: tmprtr
  type(foe_data), intent(out) :: foe_obj
  ! Local variables
  integer :: iorb
  real(kind=8),dimension(2) :: charges

  call f_routine(id='init_foe_wrapper')

  ! lr408: this needs fixing to allow for FOE to have mpol/=0 imposed
  charges(1) = 0.d0
  do iorb=1,orbs_KS%norb
      charges(1) = charges(1) + orbs_KS%occup(iorb)
  end do
  !!if (input%nspin==2) then
  !!    charges(2) = 0.d0
  !!    do iorb=orbs_KS%norbu+1,orbs_KS%norb
  !!        charges(2) = charges(2) + orbs_KS%occup(iorb)
  !!    end do
  !!end if
  !!write(*,*) 'charges',charges,orbs_KS%norbu,orbs_KS%norbd,orbs_KS%norb
  if (input%nspin/=1 .and. input%nspin /=2) call f_err_throw('Wrong value for nspin')
  call init_foe(iproc, nproc, input%nspin, charges, foe_obj, &
       tmprtr=tmprtr, evbounds_nsatur=input%cp%foe%evbounds_nsatur, &
       evboundsshrink_nsatur=input%cp%foe%evboundsshrink_nsatur, &
       evlow=input%cp%foe%eval_range_foe(1), evhigh=input%cp%foe%eval_range_foe(2), fscale=input%cp%foe%fscale, &
       ef_interpol_det=input%cp%foe%ef_interpol_det, &
       ef_interpol_chargediff=input%cp%foe%ef_interpol_chargediff, &
       fscale_lowerbound=input%cp%foe%fscale_lowerbound, &
       fscale_upperbound=input%cp%foe%fscale_upperbound,  &
       eval_multiplicator=1.d0, &
       accuracy_function=input%cp%foe%accuracy_foe, accuracy_penalty=input%cp%foe%accuracy_penalty, &
       betax=input%cp%foe%betax_foe, occupation_function=input%cp%foe%occupation_function, &
       adjust_fscale=input%cp%foe%adjust_fscale, &
       fscale_ediff_low=input%cp%foe%fscale_ediff_low, &
       fscale_ediff_up=input%cp%foe%fscale_ediff_up)

  call f_release_routine()

end subroutine init_foe_wrapper


subroutine update_locreg(iproc, nproc, nlr, locrad, locrad_kernel, locrad_mult, locregCenter, glr_tmp, &
           useDerivativeBasisFunctions, nscatterarr, hx, hy, hz, astruct, input, &
           orbs_KS, orbs, lzd, npsidim_orbs, npsidim_comp, lbcomgp, lbcollcom, lfoe, lice, lbcollcom_sr)
  use module_types
  use communications_base, only: p2pComms, comms_linear_null, p2pComms_null, allocate_p2pComms_buffer
  use communications_init, only: init_comms_linear, init_comms_linear_sumrho, &
                                 initialize_communication_potential
  use foe_base, only: foe_data, foe_data_null
  use foe_common, only: init_foe
  use locregs
  use locregs_init, only: initLocregs
  use yaml_output
  use module_bigdft_arrays
  use module_bigdft_profiling
  implicit none

  ! Calling arguments
  integer, intent(in) :: iproc, nproc, nlr
  integer, intent(out) :: npsidim_orbs, npsidim_comp
  logical,intent(in) :: useDerivativeBasisFunctions
  integer, dimension(0:nproc-1,4), intent(in) :: nscatterarr !n3d,n3p,i3s+i3xcsh-1,i3xcsh
  real(kind=8), intent(in) :: hx, hy, hz
  type(atomic_structure), intent(in) :: astruct
  type(input_variables), intent(in) :: input
  real(kind=8),dimension(nlr), intent(in) :: locrad, locrad_kernel, locrad_mult
  type(orbitals_data), intent(in) :: orbs_KS, orbs
  real(kind=8),dimension(3,nlr), intent(in) :: locregCenter
  type(locreg_descriptors), intent(in) :: glr_tmp
  type(local_zone_descriptors), intent(inout) :: lzd !this is a intent(out)
  type(p2pComms), intent(inout) :: lbcomgp
  type(foe_data), intent(inout),optional :: lfoe
  type(comms_linear), intent(inout) :: lbcollcom
  type(comms_linear), intent(inout),optional :: lbcollcom_sr
  type(foe_data),intent(inout),optional :: lice


  ! Local variables
  integer :: iorb, ilr, npsidim, istat
  real(kind=8),dimension(:,:), allocatable :: locreg_centers
  real(kind=8),dimension(:), allocatable :: charge_fake
  character(len=*), parameter :: subname='update_locreg'

  call timing(iproc,'updatelocreg1','ON')

  call f_routine(id='update_locreg')

  !if (present(lfoe)) call nullify_foe(lfoe)
  if (present(lfoe)) lfoe = foe_data_null()
  !call nullify_comms_linear(lbcollcom)
  lbcollcom=comms_linear_null()
  if (present(lbcollcom_sr)) then
      !call nullify_comms_linear(lbcollcom_sr)
      lbcollcom_sr=comms_linear_null()
  end if
  lbcomgp = p2pComms_null()
  call nullify_local_zone_descriptors(lzd)
  !!tag=1

  ! Allocate the array of localisation regions
  lzd%nlr=nlr
  allocate(lzd%Llr(lzd%nlr),stat=istat)
  do ilr=1,lzd%nlr
     lzd%Llr(ilr)=locreg_null()
  end do
  do ilr=1,lzd%nlr
      lzd%llr(ilr)%locrad=locrad(ilr)
      lzd%llr(ilr)%locrad_kernel=locrad_kernel(ilr)
      lzd%llr(ilr)%locrad_mult=locrad_mult(ilr)
      lzd%llr(ilr)%locregCenter=locregCenter(:,ilr)
  end do
  call timing(iproc,'updatelocreg1','OF')
  call initLocregs(iproc, nproc, lzd, hx, hy, hz, astruct%rxyz,lzd%llr(:)%locrad, orbs, glr_tmp, 's')!, llborbs)
  call timing(iproc,'updatelocreg1','ON')
  call nullify_locreg_descriptors(lzd%glr)
  call copy_locreg_descriptors(glr_tmp, lzd%glr)
  lzd%hgrids(1)=hx
  lzd%hgrids(2)=hy
  lzd%hgrids(3)=hz

  npsidim = 0
  do iorb=1,orbs%norbp
   ilr=orbs%inwhichlocreg(iorb+orbs%isorb)
   npsidim = npsidim + array_dim(lzd%llr(ilr))
  end do

  npsidim_orbs=max(npsidim,1)
  ! set npsidim_comp here too?!
  npsidim_comp=1

!  ! don't really want to keep this unless we do so right from the start, but for now keep it to avoid updating refs
!  orbs%eval=-.5d0

  call timing(iproc,'updatelocreg1','OF')

  if (present(lfoe)) then
      locreg_centers = f_malloc((/3,lzd%nlr/),id='locreg_centers')
      do ilr=1,lzd%nlr
          locreg_centers(1:3,ilr)=lzd%llr(ilr)%locregcenter(1:3)
      end do
      call f_free(locreg_centers)
      call init_foe_wrapper(iproc, nproc, input, orbs_KS, 0.d0, lfoe)
      ! Do the same for the object which handles the calculation of the inverse.
      charge_fake = f_malloc0(input%nspin,id='charge_fake')
      call init_foe(iproc, nproc, input%nspin, charge_fake, lice, &
           tmprtr=0.d0, evbounds_nsatur=input%cp%foe%evbounds_nsatur, &
           evboundsshrink_nsatur=input%cp%foe%evboundsshrink_nsatur, &
           evlow=0.5d0, evhigh=1.5d0, fscale=input%cp%foe%fscale, &
           ef_interpol_det=input%cp%foe%ef_interpol_det, &
           ef_interpol_chargediff=input%cp%foe%ef_interpol_chargediff, &
           fscale_lowerbound=input%cp%foe%fscale_lowerbound, &
           fscale_upperbound=input%cp%foe%fscale_upperbound, &
           eval_multiplicator=1.d0, &
           accuracy_function=input%cp%foe%accuracy_ice, accuracy_penalty=input%cp%foe%accuracy_penalty, &
           betax=input%cp%foe%betax_ice, occupation_function=input%cp%foe%occupation_function, &
           adjust_fscale=input%cp%foe%adjust_fscale)
      call f_free(charge_fake)

  end if

  call init_comms_linear(iproc, nproc, input%imethod_overlap, npsidim_orbs, orbs, lzd, input%nspin, lbcollcom)
  if (iproc==0) then
      call yaml_map('Large locregs communication initialized',.true.)
  end if

  if (present(lbcollcom_sr)) then
      call init_comms_linear_sumrho(iproc, nproc, lzd, orbs, input%nspin, nscatterarr, lbcollcom_sr)
      if (iproc==0) then
          call yaml_map('Large locregs sumrho communication initialized',.true.)
      end if
  end if

  call initialize_communication_potential(iproc, nproc, nscatterarr, orbs, lzd, input%nspin, lbcomgp)
  call allocate_p2pComms_buffer(lbcomgp)

  call f_release_routine()

end subroutine update_locreg


subroutine update_ldiis_arrays(tmb, subname, ldiis)
  use module_bigdft_arrays
  use module_types
  use locregs
  implicit none

  ! Calling arguments
  type(DFT_wavefunction), intent(in) :: tmb
  character(len=*), intent(in) :: subname
  type(localizedDIISParameters), intent(inout) :: ldiis

  ! Local variables
  integer :: ii, iorb, ilr

  call f_free_ptr(ldiis%phiHist)
  call f_free_ptr(ldiis%hphiHist)

  ii=0
  do iorb=1,tmb%orbs%norbp
      ilr=tmb%orbs%inwhichlocreg(tmb%orbs%isorb+iorb)
      ii=ii+ldiis%isx*array_dim(tmb%lzd%llr(ilr))
  end do

  ldiis%phiHist = f_malloc_ptr(ii,id='ldiis%phiHist')
  ldiis%hphiHist = f_malloc_ptr(ii,id='ldiis%hphiHist')

end subroutine update_ldiis_arrays


subroutine allocate_auxiliary_basis_function(npsidim, subname, lphi, lhphi)
  use module_bigdft_arrays
  implicit none

  ! Calling arguments
  integer, intent(in) :: npsidim
  real(kind=8),dimension(:), pointer,intent(out) :: lphi, lhphi
  character(len=*), intent(in) :: subname

  lphi = f_malloc0_ptr(npsidim,id='lphi')
  lhphi = f_malloc0_ptr(npsidim,id='lhphi')

  !call to_zero(npsidim, lphi(1))
  !call to_zero(npsidim, lhphi(1))

end subroutine allocate_auxiliary_basis_function


subroutine deallocate_auxiliary_basis_function(subname, lphi, lhphi)
  use module_bigdft_arrays
  implicit none

  ! Calling arguments
  real(kind=8),dimension(:), pointer :: lphi, lhphi
  character(len=*), intent(in) :: subname

  call f_free_ptr(lphi)
  call f_free_ptr(lhphi)

end subroutine deallocate_auxiliary_basis_function


subroutine destroy_new_locregs(iproc, nproc, tmb)
  use module_types
  use communications_base, only: deallocate_comms_linear, deallocate_p2pComms
  use communications, only: synchronize_onesided_communication
  implicit none

  ! Calling arguments
  integer, intent(in) :: iproc, nproc
  type(DFT_wavefunction), intent(inout) :: tmb

  ! Local variables
  character(len=*), parameter :: subname='destroy_new_locregs'

  !!call wait_p2p_communication(iproc, nproc, tmb%comgp)
  call synchronize_onesided_communication(iproc, nproc, tmb%comgp)
  call deallocate_p2pComms(tmb%comgp)

  call deallocate_local_zone_descriptors(tmb%lzd)
  call deallocate_orbitals_data(tmb%orbs)

  call deallocate_comms_linear(tmb%collcom)
  call deallocate_comms_linear(tmb%collcom_sr)

end subroutine destroy_new_locregs


subroutine destroy_DFT_wavefunction(wfn)
  use module_bigdft_arrays
  use module_types
  use communications_base, only: deallocate_comms_linear, deallocate_p2pComms
  use sparsematrix_base, only: deallocate_sparse_matrix, deallocate_matrices, &
                               deallocate_sparse_matrix_metadata
  use foe_base, only: foe_data_deallocate
  implicit none

  ! Calling arguments
  type(DFT_wavefunction), intent(inout) :: wfn

  ! Local variables
  character(len=*), parameter :: subname='destroy_DFT_wavefunction'
  integer :: ispin, i

!  call f_routine(id=subname)

  call f_free_ptr(wfn%psi)
  call f_free_ptr(wfn%hpsi)
  call f_free_ptr(wfn%psit)
  call f_free_ptr(wfn%psit_c)
  call f_free_ptr(wfn%psit_f)
  call f_free_ptr(wfn%ham_descr%psi)
  call f_free_ptr(wfn%ham_descr%psit_c)
  call f_free_ptr(wfn%ham_descr%psit_f)

  call deallocate_p2pComms(wfn%comgp)
  call deallocate_p2pComms(wfn%ham_descr%comgp)
  !!if (associated(wfn%linmat%ks)) then
  !!    do ispin=1,wfn%linmat%smat(3)%nspin
  !!        call deallocate_sparse_matrix(wfn%linmat%ks(ispin))
  !!    end do
  !!    deallocate(wfn%linmat%ks)
  !!end if
  !!if (associated(wfn%linmat%ks_e)) then
  !!    do ispin=1,wfn%linmat%smat(3)%nspin
  !!        call deallocate_sparse_matrix(wfn%linmat%ks_e(ispin))
  !!    end do
  !!    deallocate(wfn%linmat%ks_e)
  !!end if
  !!call deallocate_sparse_matrix_metadata(wfn%linmat%smmd)
  !!call deallocate_sparse_matrix(wfn%linmat%smat(1))
  !!call deallocate_sparse_matrix(wfn%linmat%smat(2))
  !!call deallocate_sparse_matrix(wfn%linmat%smat(3))
  !!call deallocate_matrices(wfn%linmat%ovrlp_)
  !!call deallocate_matrices(wfn%linmat%ham_)
  !!call deallocate_matrices(wfn%linmat%kernel_)
  !!do i=1,size(wfn%linmat%ovrlppowers_)
  !!    call deallocate_matrices(wfn%linmat%ovrlppowers_(i))
  !!end do
  call deallocate_linear_matrices(wfn%linmat)
  call deallocate_orbitals_data(wfn%orbs)
  call deallocate_comms_linear(wfn%collcom)
  call deallocate_comms_linear(wfn%ham_descr%collcom)
  call deallocate_comms_linear(wfn%collcom_sr)
  call deallocate_local_zone_descriptors(wfn%lzd)
  call deallocate_local_zone_descriptors(wfn%ham_descr%lzd)
  call foe_data_deallocate(wfn%foe_obj)
  call foe_data_deallocate(wfn%ice_obj)

  call f_free_ptr(wfn%coeff)

!  call f_release_routine()

end subroutine destroy_DFT_wavefunction


subroutine update_wavefunctions_size(lzd,npsidim_orbs,npsidim_comp,orbs,iproc,nproc)
  use module_types
  use module_bigdft_mpi
  use module_bigdft_arrays
  use module_bigdft_profiling
  use locregs
  implicit none

  ! Calling arguments
  type(local_zone_descriptors), intent(in) :: lzd
  type(orbitals_data), intent(in) :: orbs
  integer, intent(in) :: iproc, nproc
  integer, intent(out) :: npsidim_orbs, npsidim_comp

  ! Local variables
  character(len = *), parameter :: subname = "update_wavefunctions_size"
  integer :: npsidim, ilr, iorb
  integer :: nvctr_tot,jproc
  integer, allocatable, dimension(:) :: ncntt
  integer, allocatable, dimension(:,:) :: nvctr_par

  call f_routine(id='update_wavefunctions_size')

  npsidim = 0
  do iorb=1,orbs%norbp
   ilr=orbs%inwhichlocreg(iorb+orbs%isorb)
   npsidim = npsidim + array_dim(lzd%Llr(ilr))
  end do
  npsidim_orbs=max(npsidim,1)

  nvctr_tot = 1
  do iorb=1,orbs%norbp
     ilr=orbs%inwhichlocreg(iorb+orbs%isorb)
     nvctr_tot = max(nvctr_tot,array_dim(lzd%llr(ilr)))
  end do
  if (nproc > 1) then
     call fmpi_allreduce(nvctr_tot, 1, FMPI_MAX, comm=bigdft_mpi%mpi_comm)
  end if

  nvctr_par = f_malloc((/ 0.to.nproc-1, 1.to.1 /),id='nvctr_par')

  call kpts_to_procs_via_obj(nproc,1,nvctr_tot,nvctr_par)

  ncntt = f_malloc(0.to.nproc-1,id='ncntt')

  ncntt(:) = 0
  do jproc=0,nproc-1
     ncntt(jproc)=ncntt(jproc)+&
          nvctr_par(jproc,1)*orbs%norbp*orbs%nspinor
  end do

  npsidim_comp=sum(ncntt(0:nproc-1))

  call f_free(nvctr_par)

  call f_free(ncntt)

  call f_release_routine()

end subroutine update_wavefunctions_size


subroutine create_large_tmbs(iproc, nproc, KSwfn, tmb, denspot,nlpsp,input, at, rxyz, lowaccur_converged)
  use module_precisions
  use module_bigdft_arrays
  use module_types
  use module_interfaces, only: allocate_auxiliary_basis_function, update_locreg
  use psp_projectors, only: update_nlpsp
  use module_bigdft_profiling
  implicit none

  ! Calling arguments
  integer, intent(in):: iproc, nproc
  type(DFT_Wavefunction), intent(inout):: KSwfn, tmb
  type(DFT_local_fields), intent(in):: denspot
  type(DFT_PSP_projectors), intent(inout) :: nlpsp
  type(input_variables), intent(in):: input
  type(atoms_data), intent(in):: at
  real(8),dimension(3,at%astruct%nat), intent(in):: rxyz
  logical,intent(in):: lowaccur_converged

  ! Local variables
  integer:: iorb, ilr, istat
  logical, dimension(:), allocatable :: lr_mask
  real(8),dimension(:,:), allocatable:: locrad_tmp
  real(8),dimension(:,:), allocatable:: locregCenter
  character(len=*), parameter:: subname='create_large_tmbs'

  call f_routine(id=subname)

  locregCenter=f_malloc((/3,tmb%lzd%nlr/),id='locregCenter')
  locrad_tmp=f_malloc((/tmb%lzd%nlr,3/),id='locrad_tmp')
  lr_mask=f_malloc0(tmb%lzd%nlr,id='lr_mask')

  do iorb=1,tmb%orbs%norb
      ilr=tmb%orbs%inwhichlocreg(iorb)
      locregCenter(:,ilr)=tmb%lzd%llr(ilr)%locregCenter
  end do
  do ilr=1,tmb%lzd%nlr
      locrad_tmp(ilr,1)=tmb%lzd%llr(ilr)%locrad+real(input%hamapp_radius_incr,kind=8)*maxval(tmb%lzd%hgrids(:))
      locrad_tmp(ilr,2)=tmb%lzd%llr(ilr)%locrad_kernel
      locrad_tmp(ilr,3)=tmb%lzd%llr(ilr)%locrad_mult
  end do

  !temporary,  moved from update_locreg
  tmb%orbs%eval=-0.5_gp
  call update_locreg(iproc, nproc, tmb%lzd%nlr, locrad_tmp(:,1), locrad_tmp(:,2), locrad_tmp(:,3), locregCenter, tmb%lzd%glr, &
       .false., denspot%dpbox%nscatterarr, tmb%lzd%hgrids(1), tmb%lzd%hgrids(2), tmb%lzd%hgrids(3), &
       at%astruct, input, KSwfn%orbs, tmb%orbs, tmb%ham_descr%lzd, tmb%ham_descr%npsidim_orbs, tmb%ham_descr%npsidim_comp, &
       tmb%ham_descr%comgp, tmb%ham_descr%collcom, lice=tmb%ice_obj)

  call allocate_auxiliary_basis_function(max(tmb%ham_descr%npsidim_comp,tmb%ham_descr%npsidim_orbs), subname, &
       tmb%ham_descr%psi, tmb%hpsi)

  tmb%ham_descr%can_use_transposed=.false.
  !!nullify(tmb%ham_descr%psit_c)
  !!nullify(tmb%ham_descr%psit_f)
  allocate(tmb%confdatarr(tmb%orbs%norbp), stat=istat)

  if(.not.lowaccur_converged) then
      call define_confinement_data(tmb%confdatarr,tmb%orbs,rxyz,at,&
           & tmb%ham_descr%lzd%hgrids(1),tmb%ham_descr%lzd%hgrids(2),tmb%ham_descr%lzd%hgrids(3),&
           & 4,input%lin%potentialPrefac_lowaccuracy,tmb%ham_descr%lzd,tmb%orbs%onwhichatom)
  else
      call define_confinement_data(tmb%confdatarr,tmb%orbs,rxyz,at,&
           & tmb%ham_descr%lzd%hgrids(1),tmb%ham_descr%lzd%hgrids(2),tmb%ham_descr%lzd%hgrids(3),&
           & 4,input%lin%potentialPrefac_highaccuracy,tmb%ham_descr%lzd,tmb%orbs%onwhichatom)
  end if

  call f_free(locregCenter)
  call f_free(locrad_tmp)

  call update_lrmask_array(tmb%lzd%nlr,tmb%orbs,lr_mask)

  !when the new tmbs are created the projector descriptors can be updated
  call update_nlpsp(nlpsp,tmb%ham_descr%lzd%nlr,tmb%ham_descr%lzd%llr,KSwfn%Lzd%Glr,lr_mask)
  if (iproc == 0) call print_nlpsp(nlpsp)
  call f_free(lr_mask)
  call f_release_routine()
end subroutine create_large_tmbs

!>create the masking array to determine which localization regions have to be
!! calculated
subroutine update_lrmask_array(nlr,orbs,lr_mask)
  use module_types, only: orbitals_data
  implicit none
  integer, intent(in) :: nlr
  type(orbitals_data), intent(in) :: orbs
  !> array of the masking, prior initialized to .false.
  logical, dimension(nlr), intent(inout) :: lr_mask
  !local variables
  integer :: ikpt,isorb,ieorb,nspinor,ilr,iorb

  !create the masking array according to the locregs which are known by the task
  if (orbs%norbp>0) then
      ikpt=orbs%iokpt(1)
      loop_kpt: do
         call orbs_in_kpt(ikpt,orbs,isorb,ieorb,nspinor)

         !activate all the localization regions which are present in the orbitals
         do iorb=isorb,ieorb
            ilr=orbs%inwhichlocreg(iorb+orbs%isorb)
            lr_mask(ilr)=.true.
         end do
         !last k-point has been treated
         if (ieorb == orbs%norbp) exit loop_kpt
         ikpt=ikpt+1
      end do loop_kpt
  end if

end subroutine update_lrmask_array

subroutine set_optimization_variables(input, at, lorbs, nlr, onwhichatom, confdatarr, &
     convCritMix, lowaccur_converged, nit_scc, mix_hist, alpha_mix, locrad, target_function, nit_basis, &
     convcrit_dmin, nitdmin, conv_crit_TMB)
  use module_bigdft_arrays
  use module_types
  use yaml_output
  use public_enums
  use locreg_operations, only: confpot_data
  implicit none

  ! Calling arguments
  integer, intent(in) :: nlr
  type(orbitals_data), intent(in) :: lorbs
  type(input_variables), intent(in) :: input
  type(atoms_data), intent(in) :: at
  integer, dimension(lorbs%norb), intent(in) :: onwhichatom
  type(confpot_data),dimension(lorbs%norbp), intent(inout) :: confdatarr
  real(kind=8), intent(out) :: convCritMix, alpha_mix, convcrit_dmin, conv_crit_TMB
  logical, intent(in) :: lowaccur_converged
  integer, intent(out) :: nit_scc, mix_hist, nitdmin
  real(kind=8), dimension(nlr), intent(out) :: locrad
  integer, intent(out) :: target_function, nit_basis

  ! Local variables
  integer :: iorb, ilr, iiat, iilr, itype
  real(kind=8) :: tt, prefac
  logical,dimension(:),allocatable :: written
  logical :: do_write
  character(len=20) :: atomname

  written = f_malloc(at%astruct%ntypes)
  written = .false.


  if(lowaccur_converged) then
      !!if (bigdft_mpi%iproc==0) call yaml_comment('Set the confinement prefactors',hfill='~')
      call set_confdatarr(input, at, lorbs, onwhichatom, input%lin%potentialPrefac_highaccuracy, &
           input%lin%locrad_highaccuracy, 'Confinement prefactor for high accuracy', .true., confdatarr)
      !!if (bigdft_mpi%iproc==0) call yaml_sequence(advance='no')
      !!if (bigdft_mpi%iproc==0) call yaml_sequence_open('Confinement prefactor for high accuracy')
      !!do iorb=1,lorbs%norb
      !!    iiat=onwhichatom(iorb)
      !!    itype=at%astruct%iatype(iiat)
      !!    tt = input%lin%potentialPrefac_highaccuracy(itype)
      !!    do_write = .not.written(itype)
      !!    written(itype) = .true.
      !!    if(do_write .and. bigdft_mpi%iproc==0) call yaml_sequence(advance='no')
      !!    if(do_write .and. bigdft_mpi%iproc==0) call yaml_mapping_open(flow=.true.)
      !!    atomname=trim(at%astruct%atomnames(itype))
      !!    if(do_write .and. bigdft_mpi%iproc==0) call yaml_map('atom type',atomname)
      !!    if (tt<0.d0) then
      !!        ! Take the default value, based on the cutoff radius
      !!        ilr = lorbs%inwhichlocreg(iorb)
      !!        prefac = 20.d0/input%lin%locrad_highaccuracy(ilr)**4
      !!        if(do_write .and. bigdft_mpi%iproc==0) call yaml_map('value',prefac,fmt='(es8.2)')
      !!        if(do_write .and. bigdft_mpi%iproc==0) call yaml_map('origin','automatic')

      !!    else
      !!        ! Take the specified value
      !!        prefac = tt
      !!        if(do_write .and. bigdft_mpi%iproc==0) call yaml_map('value',prefac,fmt='(es8.2)')
      !!        if(do_write .and. bigdft_mpi%iproc==0) call yaml_map('origin','from file')
      !!    end if
      !!    if (iorb>lorbs%isorb .and. iorb<=lorbs%isorb+lorbs%norbp) then
      !!        confdatarr(iorb-lorbs%isorb)%prefac=prefac
      !!    end if
      !!    if(do_write .and. bigdft_mpi%iproc==0) call yaml_mapping_close()
      !!end do
      !!if(bigdft_mpi%iproc==0) call yaml_sequence_close()
      target_function=TARGET_FUNCTION_IS_ENERGY
      nit_basis=input%lin%nItBasis_highaccuracy
      nit_scc=input%lin%nitSCCWhenFixed_highaccuracy
      mix_hist=input%lin%mixHist_highaccuracy
      do ilr=1,nlr
          iilr=mod(ilr-1,lorbs%norbu)+1 !correct value for a spin polarized system
          locrad(ilr)=input%lin%locrad_highaccuracy(iilr)
      end do
      alpha_mix=input%lin%alpha_mix_highaccuracy
      convCritMix=input%lin%convCritMix_highaccuracy
      convcrit_dmin=input%lin%convCritDmin_highaccuracy
      nitdmin=input%lin%nItdmin_highaccuracy
      conv_crit_TMB=input%lin%convCrit_lowaccuracy
  else
      call set_confdatarr(input, at, lorbs, onwhichatom, input%lin%potentialPrefac_lowaccuracy, &
           input%lin%locrad_lowaccuracy, 'Confinement prefactor for low accuracy', .true., confdatarr)
      !!if (bigdft_mpi%iproc==0) call yaml_sequence(advance='no')
      !!if (bigdft_mpi%iproc==0) call yaml_sequence_open('Confinement prefactor for low accuracy')
      !!do iorb=1,lorbs%norb
      !!    iiat=onwhichatom(iorb)
      !!    itype=at%astruct%iatype(iiat)
      !!    tt = input%lin%potentialPrefac_lowaccuracy(itype)
      !!    do_write = .not.written(itype)
      !!    written(itype) = .true.
      !!    if(do_write .and. bigdft_mpi%iproc==0) call yaml_sequence(advance='no')
      !!    if(do_write .and. bigdft_mpi%iproc==0) call yaml_mapping_open(flow=.true.)
      !!    atomname=trim(at%astruct%atomnames(itype))
      !!    if(do_write .and. bigdft_mpi%iproc==0) call yaml_map('atom type',atomname)
      !!    if (tt<0.d0) then
      !!        ! Take the default value, based on the cutoff radius
      !!        ilr = lorbs%inwhichlocreg(iorb)
      !!        prefac = 20.d0/input%lin%locrad_lowaccuracy(ilr)**4
      !!        if(do_write .and. bigdft_mpi%iproc==0) call yaml_map('value',prefac,fmt='(es8.2)')
      !!        if(do_write .and. bigdft_mpi%iproc==0) call yaml_map('origin','automatic')
      !!    else
      !!        ! Take the specified value
      !!        prefac = tt
      !!        if(do_write .and. bigdft_mpi%iproc==0) call yaml_map('value',prefac,fmt='(es8.2)')
      !!        if(do_write .and. bigdft_mpi%iproc==0) call yaml_map('origin','from file')
      !!    end if
      !!    if (iorb>lorbs%isorb .and. iorb<=lorbs%isorb+lorbs%norbp) then
      !!        confdatarr(iorb-lorbs%isorb)%prefac=prefac
      !!    end if
      !!    if(do_write .and. bigdft_mpi%iproc==0) call yaml_mapping_close()
      !!end do
      !!if(bigdft_mpi%iproc==0) call yaml_sequence_close()
      target_function=TARGET_FUNCTION_IS_TRACE
      nit_basis=input%lin%nItBasis_lowaccuracy
      nit_scc=input%lin%nitSCCWhenFixed_lowaccuracy
      mix_hist=input%lin%mixHist_lowaccuracy
      do ilr=1,nlr
          locrad(ilr)=input%lin%locrad_lowaccuracy(ilr)
      end do
      alpha_mix=input%lin%alpha_mix_lowaccuracy
      convCritMix=input%lin%convCritMix_lowaccuracy
      convcrit_dmin=input%lin%convCritDmin_lowaccuracy
      nitdmin=input%lin%nItdmin_lowaccuracy
      conv_crit_TMB=input%lin%convCrit_highaccuracy
  end if

  call f_free(written)

  !!! new hybrid version... not the best place here
  !!if (input%lin%nit_highaccuracy==-1) then
  !!    do iorb=1,lorbs%norbp
  !!        ilr=lorbs%inwhichlocreg(lorbs%isorb+iorb)
  !!        iiat=onwhichatom(lorbs%isorb+iorb)
  !!        confdatarr(iorb)%prefac=input%lin%potentialPrefac_lowaccuracy(at%astruct%iatype(iiat))
  !!    end do
  !!    wfnmd%bs%target_function=TARGET_FUNCTION_IS_HYBRID
  !!    wfnmd%bs%nit_basis_optimization=input%lin%nItBasis_lowaccuracy
  !!    wfnmd%bs%conv_crit=input%lin%convCrit_lowaccuracy
  !!    nit_scc=input%lin%nitSCCWhenFixed_lowaccuracy
  !!    mix_hist=input%lin%mixHist_lowaccuracy
  !!    do ilr=1,nlr
  !!        locrad(ilr)=input%lin%locrad_lowaccuracy(ilr)
  !!    end do
  !!    alpha_mix=input%lin%alpha_mix_lowaccuracy
  !!end if

end subroutine set_optimization_variables



subroutine adjust_locregs_and_confinement(iproc, nproc, hx, hy, hz, at, input, &
           rxyz, KSwfn, tmb, denspot, nlpsp,ldiis, locreg_increased, lowaccur_converged, &
           matmul_optimize_load_balancing, locrad)
  use module_precisions
  use module_types
  use yaml_output
  use communications_base, only: deallocate_comms_linear, deallocate_p2pComms
  use communications, only: synchronize_onesided_communication
  use sparsematrix_base, only: sparse_matrix_null, deallocate_sparse_matrix, allocate_matrices, deallocate_matrices, &
                               SPARSE_TASKGROUP, assignment(=), sparsematrix_malloc_ptr
  use sparsematrix_wrappers, only: init_sparse_matrix_wrapper, init_sparse_matrix_for_KSorbs, check_kernel_cutoff
  use sparsematrix_init, only: init_matrix_taskgroups_wrapper, sparse_matrix_metadata_init
  use bigdft_matrices, only: check_local_matrix_extents, init_matrixindex_in_compressed_fortransposed
  use foe_base, only: foe_data_deallocate
  use public_enums
  use locregs_init, only: small_to_large_locreg
  use module_interfaces, only: deallocate_auxiliary_basis_function, update_locreg
  use at_domain, only: domain_geocode
  use module_bigdft_mpi
  use module_bigdft_arrays
  use module_bigdft_profiling
  implicit none

  ! Calling argument
  integer, intent(in) :: iproc, nproc
  real(8), intent(in) :: hx, hy, hz
  type(atoms_data), intent(in) :: at
  type(input_variables), intent(in) :: input
  real(8),dimension(3,at%astruct%nat), intent(in):: rxyz
  type(DFT_wavefunction), intent(inout) :: KSwfn, tmb
  type(DFT_local_fields), intent(inout) :: denspot
  type(DFT_PSP_projectors), intent(inout) :: nlpsp
  type(localizedDIISParameters), intent(inout) :: ldiis
  logical, intent(out) :: locreg_increased
  logical, intent(in) :: lowaccur_converged, matmul_optimize_load_balancing
  real(8), dimension(tmb%lzd%nlr), intent(inout) :: locrad

  ! Local variables
  integer :: ilr, npsidim_orbs_tmp, npsidim_comp_tmp, ispin, i
  real(kind=8),dimension(:,:), allocatable :: locregCenter
  real(kind=8),dimension(:), allocatable :: lphilarge, locrad_kernel, locrad_mult
  type(local_zone_descriptors) :: lzd_tmp
  character(len=*), parameter :: subname='adjust_locregs_and_confinement'
  integer,dimension(2) :: irow, icol, iirow, iicol
  integer :: ind_min_s, ind_mas_s
  integer :: ind_min_m, ind_mas_m
  integer :: ind_min_l, ind_mas_l

  call f_routine(id='adjust_locregs_and_confinement')

  locreg_increased=.false.
  if(lowaccur_converged ) then
      do ilr = 1, tmb%lzd%nlr/input%nspin !for a spin polarized calculation, the remaining elements of input%lin%locrad_high/lowaccuracy are not meaningful
         if(input%lin%locrad_highaccuracy(ilr) /= input%lin%locrad_lowaccuracy(ilr)) then
             !!if(iproc==0) write(*,'(1x,a)') 'Increasing the localization radius for the high accuracy part.'
             if (iproc==0) call yaml_map('Increasing the localization radius for the high accuracy part',.true.)
             locreg_increased=.true.
             exit
         end if
      end do
  end if
  if (iproc==0) then
      if (locreg_increased) then
          call yaml_map('Locreg increased',.true.)
      else
          call yaml_map('Locreg increased',.false.)
      end if
  end if

  if(locreg_increased) then
     !tag=1
     !call wait_p2p_communication(iproc, nproc, tmb%comgp)
     call synchronize_onesided_communication(iproc, nproc, tmb%comgp)
     call deallocate_p2pComms(tmb%comgp)

     call deallocate_comms_linear(tmb%collcom)
     call deallocate_comms_linear(tmb%collcom_sr)

     call nullify_local_zone_descriptors(lzd_tmp)
     call copy_local_zone_descriptors(tmb%lzd, lzd_tmp, subname)
     call deallocate_local_zone_descriptors(tmb%lzd)

     call foe_data_deallocate(tmb%foe_obj)
     call foe_data_deallocate(tmb%ice_obj)

     npsidim_orbs_tmp = tmb%npsidim_orbs
     npsidim_comp_tmp = tmb%npsidim_comp


     !call deallocate_sparse_matrix(tmb%linmat%denskern_large)
     !call deallocate_sparse_matrix(tmb%linmat%inv_ovrlp_large)
     !call deallocate_sparse_matrix(tmb%linmat%ovrlp)
     !!call deallocate_sparse_matrix(tmb%linmat%ham)

     !!if (associated(tmb%linmat%ks)) then
     !!    do ispin=1,tmb%linmat%smat(3)%nspin
     !!        call deallocate_sparse_matrix(tmb%linmat%ks(ispin))
     !!    end do
     !!    deallocate(tmb%linmat%ks)
     !!end if
     !!if (associated(tmb%linmat%ks_e)) then
     !!    do ispin=1,tmb%linmat%smat(3)%nspin
     !!        call deallocate_sparse_matrix(tmb%linmat%ks_e(ispin))
     !!    end do
     !!    deallocate(tmb%linmat%ks_e)
     !!end if
     !!call deallocate_sparse_matrix(tmb%linmat%smat(1))
     !!call deallocate_sparse_matrix(tmb%linmat%smat(2))
     !!call deallocate_sparse_matrix(tmb%linmat%smat(3))
     !!call deallocate_matrices(tmb%linmat%ovrlp_)
     !!call deallocate_matrices(tmb%linmat%ham_)
     !!call deallocate_matrices(tmb%linmat%kernel_)
     !!do i=1,size(tmb%linmat%ovrlppowers_)
     !!    call deallocate_matrices(tmb%linmat%ovrlppowers_(i))
     !!end do
     call deallocate_linear_matrices(tmb%linmat)

     locregCenter = f_malloc((/ 3, lzd_tmp%nlr /),id='locregCenter')
     locrad_kernel = f_malloc(lzd_tmp%nlr,id='locrad_kernel')
     locrad_mult = f_malloc(lzd_tmp%nlr,id='locrad_mult')
     do ilr=1,lzd_tmp%nlr
        locregCenter(:,ilr)=lzd_tmp%llr(ilr)%locregCenter
        locrad_kernel(ilr)=lzd_tmp%llr(ilr)%locrad_kernel
        locrad_mult(ilr)=lzd_tmp%llr(ilr)%locrad_mult
     end do


     !temporary,  moved from update_locreg
     tmb%orbs%eval=-0.5_gp
     call update_locreg(iproc, nproc, lzd_tmp%nlr, locrad, locrad_kernel, &
          locrad_mult, locregCenter, lzd_tmp%glr, .false., &
          denspot%dpbox%nscatterarr, hx, hy, hz, at%astruct, &
          input, KSwfn%orbs, tmb%orbs, tmb%lzd, &
          tmb%npsidim_orbs, tmb%npsidim_comp, tmb%comgp, tmb%collcom, &
          lfoe=tmb%foe_obj, lice=tmb%ice_obj, lbcollcom_sr=tmb%collcom_sr)

     call f_free(locregCenter)
     call f_free(locrad_kernel)
     call f_free(locrad_mult)

     ! calculate psi in new locreg
     lphilarge = f_malloc0(tmb%npsidim_orbs,id='lphilarge')
     !call to_zero(tmb%npsidim_orbs, lphilarge(1))
     call small_to_large_locreg(iproc, tmb%orbs%norb, tmb%orbs%norbp, tmb%orbs%isorb, tmb%orbs%inwhichlocreg, &
          npsidim_orbs_tmp, tmb%npsidim_orbs, lzd_tmp, tmb%lzd, &
          tmb%psi, lphilarge)

     call deallocate_local_zone_descriptors(lzd_tmp)
     call f_free_ptr(tmb%psi)
     call f_free_ptr(tmb%psit_c)
     call f_free_ptr(tmb%psit_f)
     tmb%psi = f_malloc_ptr(tmb%npsidim_orbs,id='tmb%psi')
     tmb%psit_c = f_malloc_ptr(tmb%collcom%ndimind_c,id='tmb%psit_c')
     tmb%psit_f = f_malloc_ptr(7*tmb%collcom%ndimind_f,id='tmb%psit_f')

     call vcopy(tmb%npsidim_orbs, lphilarge(1), 1, tmb%psi(1), 1)
     call f_free(lphilarge)

     call update_ldiis_arrays(tmb, subname, ldiis)

     ! Emit that lzd has been changed.
     if (tmb%c_obj /= 0) then
        call kswfn_emit_lzd(tmb, iproc, nproc)
     end if

     ! Now update hamiltonian descriptors
     !call destroy_new_locregs(iproc, nproc, tmblarge)

     ! to eventually be better sorted - replace with e.g. destroy_hamiltonian_descriptors
     call synchronize_onesided_communication(iproc, nproc, tmb%ham_descr%comgp)
     call deallocate_p2pComms(tmb%ham_descr%comgp)
     call deallocate_local_zone_descriptors(tmb%ham_descr%lzd)
     call deallocate_comms_linear(tmb%ham_descr%collcom)

     call deallocate_auxiliary_basis_function(subname, tmb%ham_descr%psi, tmb%hpsi)
     if(tmb%ham_descr%can_use_transposed) then
        !call f_free_ptr(tmb%ham_descr%psit_c)
        !call f_free_ptr(tmb%ham_descr%psit_f)
        tmb%ham_descr%can_use_transposed=.false.
     end if

     deallocate(tmb%confdatarr)

     call create_large_tmbs(iproc, nproc, KSwfn, tmb, denspot,nlpsp, input, at, rxyz, lowaccur_converged)
     call f_free_ptr(tmb%ham_descr%psit_c)
     call f_free_ptr(tmb%ham_descr%psit_f)
     tmb%ham_descr%psit_c = f_malloc_ptr(tmb%ham_descr%collcom%ndimind_c,id='tmb%ham_descr%psit_c')
     tmb%ham_descr%psit_f = f_malloc_ptr(7*tmb%ham_descr%collcom%ndimind_f,id='tmb%ham_descr%psit_f')


     call sparse_matrix_metadata_init(domain_geocode(at%astruct%dom), at%astruct%cell_dim, tmb%orbs%norb, &
          at%astruct%nat, at%astruct%ntypes, at%astruct%units, &
          at%nzatom, at%nelpsp, at%astruct%atomnames, at%astruct%iatype, &
          at%astruct%rxyz, tmb%orbs%onwhichatom, tmb%linmat%smmd)


     ! check the extent of the kernel cutoff (must be at least shamop radius)
     call check_kernel_cutoff(iproc, tmb%orbs, at, input%hamapp_radius_incr, tmb%lzd)

     ! Update sparse matrices
     ! Do not initialize the matrix multiplication to save memory. The multiplications
     ! are always done with the tmb%linmat%smat(3) type.
     call init_sparse_matrix_wrapper(iproc, nproc, input%nspin, tmb%orbs, tmb%ham_descr%lzd, at%astruct, &
          input%store_index, init_matmul=.false., matmul_optimize_load_balancing=.false., &
          imode=1, smat=tmb%linmat%smat(2))
     !!call init_matrixindex_in_compressed_fortransposed(iproc, nproc, tmb%orbs, &
     !!     tmb%collcom, tmb%ham_descr%collcom, tmb%collcom_sr, tmb%linmat%ham)
     call init_matrixindex_in_compressed_fortransposed(iproc, nproc, &
          tmb%collcom, tmb%ham_descr%collcom, tmb%collcom_sr, tmb%linmat%smat(2), &
          tmb%linmat%auxm)

     ! Do not initialize the matrix multiplication to save memory. The multiplications
     ! are always done with the tmb%linmat%smat(3) type.
     call init_sparse_matrix_wrapper(iproc, nproc, input%nspin, tmb%orbs, tmb%lzd, at%astruct, &
          input%store_index, init_matmul=.false., matmul_optimize_load_balancing=.false., &
          imode=1, smat=tmb%linmat%smat(1))
     !call init_matrixindex_in_compressed_fortransposed(iproc, nproc, tmb%orbs, &
     !     tmb%collcom, tmb%ham_descr%collcom, tmb%collcom_sr, tmb%linmat%ovrlp)
     call init_matrixindex_in_compressed_fortransposed(iproc, nproc, &
          tmb%collcom, tmb%ham_descr%collcom, tmb%collcom_sr, tmb%linmat%smat(1), &
          tmb%linmat%auxs)

     call check_kernel_cutoff(iproc, tmb%orbs, at, input%hamapp_radius_incr, tmb%lzd)
     call init_sparse_matrix_wrapper(iproc, nproc, input%nspin, tmb%orbs, tmb%lzd, at%astruct, &
          input%store_index, init_matmul=.true., matmul_optimize_load_balancing=matmul_optimize_load_balancing, &
          imode=2, smat=tmb%linmat%smat(3), smat_ref=tmb%linmat%smat(2))
     !!call init_matrixindex_in_compressed_fortransposed(iproc, nproc, tmb%orbs, &
     !!     tmb%collcom, tmb%ham_descr%collcom, tmb%collcom_sr, tmb%linmat%denskern_large)
     call init_matrixindex_in_compressed_fortransposed(iproc, nproc, &
          tmb%collcom, tmb%ham_descr%collcom, tmb%collcom_sr, tmb%linmat%smat(3), &
          tmb%linmat%auxl)

     !tmb%linmat%inv_ovrlp_large=sparse_matrix_null()
     !call sparse_copy_pattern(tmb%linmat%smat(3), tmb%linmat%inv_ovrlp_large, iproc, subname)

     !!iirow(1) = tmb%linmat%smat(1)%nfvctr
     !!iirow(2) = 1
     !!iicol(1) = tmb%linmat%smat(1)%nfvctr
     !!iicol(2) = 1

     !!call get_sparsematrix_local_extent(iproc, nproc, tmb%linmat%smmd, tmb%linmat%smat(1), ind_min_s, ind_mas_s)
     call check_local_matrix_extents(iproc, nproc, tmb%collcom, &
          tmb%collcom_sr, tmb%orbs, tmb%linmat%smmd, tmb%linmat%smat(1), tmb%linmat%auxs, &
          ind_min_s, ind_mas_s)
     !!call get_sparsematrix_local_rows_columns(tmb%linmat%smat(1), ind_min_s, ind_mas_s, irow, icol)
     !!iirow(1) = min(irow(1),iirow(1))
     !!iirow(2) = max(irow(2),iirow(2))
     !!iicol(1) = min(icol(1),iicol(1))
     !!iicol(2) = max(icol(2),iicol(2))

     !!call get_sparsematrix_local_extent(iproc, nproc, tmb%linmat%smmd, tmb%linmat%smat(2), ind_min_m, ind_mas_m)
     call check_local_matrix_extents(iproc, nproc, tmb%ham_descr%collcom, &
          tmb%collcom_sr, tmb%orbs, tmb%linmat%smmd, tmb%linmat%smat(2), tmb%linmat%auxm, &
          ind_min_m, ind_mas_m)
     !!call get_sparsematrix_local_rows_columns(tmb%linmat%smat(2), ind_min_m, ind_mas_m, irow, icol)
     !!iirow(1) = min(irow(1),iirow(1))
     !!iirow(2) = max(irow(2),iirow(2))
     !!iicol(1) = min(icol(1),iicol(1))
     !!iicol(2) = max(icol(2),iicol(2))

     !!call get_sparsematrix_local_extent(iproc, nproc, tmb%linmat%smmd, tmb%linmat%smat(3), ind_min_l, ind_mas_l)
     call check_local_matrix_extents(iproc, nproc, tmb%ham_descr%collcom, &
          tmb%collcom_sr, tmb%orbs, tmb%linmat%smmd, tmb%linmat%smat(3), tmb%linmat%auxl, &
          ind_min_l, ind_mas_l)
     !!call get_sparsematrix_local_rows_columns(tmb%linmat%smat(3), ind_min_l, ind_mas_l, irow, icol)
     !!iirow(1) = min(irow(1),iirow(1))
     !!iirow(2) = max(irow(2),iirow(2))
     !!iicol(1) = min(icol(1),iicol(1))
     !!iicol(2) = max(icol(2),iicol(2))


     !!call init_matrix_taskgroups(iproc, nproc, bigdft_mpi%mpi_comm, &
     !!     input%enable_matrix_taskgroups, tmb%linmat%smat(1), &
     !!     ind_min_s, ind_mas_s, &
     !!     iirow, iicol)
     !!call init_matrix_taskgroups(iproc, nproc, bigdft_mpi%mpi_comm, &
     !!     input%enable_matrix_taskgroups, tmb%linmat%smat(2), &
     !!     ind_min_m, ind_mas_m, &
     !!     iirow, iicol)
     !!call init_matrix_taskgroups(iproc, nproc, bigdft_mpi%mpi_comm, &
     !!     input%enable_matrix_taskgroups, tmb%linmat%smat(3), &
     !!     ind_min_l, ind_mas_l, &
     !!     iirow, iicol)
     call init_matrix_taskgroups_wrapper(iproc, nproc, bigdft_mpi%mpi_comm, input%enable_matrix_taskgroups, &
          3, tmb%linmat%smat, &
          (/(/ind_min_s,ind_mas_s/),(/ind_min_m,ind_mas_m/),(/ind_min_l,ind_mas_l/)/))


     !call allocate_matrices(tmb%linmat%smat(2), allocate_full=.false., &
     !     matname='tmb%linmat%ham_', mat=tmb%linmat%ham_)
     tmb%linmat%ham_%matrix_compr = sparsematrix_malloc_ptr(tmb%linmat%smat(2), &
                  iaction=SPARSE_TASKGROUP,id='tmb%linmat%ham_%matrix_compr')
     !call allocate_matrices(tmb%linmat%smat(1), allocate_full=.false., &
     !     matname='tmb%linmat%ovrlp_', mat=tmb%linmat%ovrlp_)
     tmb%linmat%ovrlp_%matrix_compr = sparsematrix_malloc_ptr(tmb%linmat%smat(1), &
          iaction=SPARSE_TASKGROUP,id='tmb%linmat%ovrlp_%matrix_compr')
     !call allocate_matrices(tmb%linmat%smat(3), allocate_full=.false., &
     !     matname='tmb%linmat%kernel_', mat=tmb%linmat%kernel_)
     tmb%linmat%kernel_%matrix_compr = sparsematrix_malloc_ptr(tmb%linmat%smat(3), &
                    iaction=SPARSE_TASKGROUP,id='tmb%linmat%kernel_%matrix_compr')
     if (input%store_overlap_matrices) then
        do i=1,size(tmb%linmat%ovrlppowers_)
            tmb%linmat%ovrlppowers_(i)%matrix_compr = &
                 sparsematrix_malloc_ptr(tmb%linmat%smat(3), iaction=SPARSE_TASKGROUP, id='tmb%linmat%ovrlppowers_(i)%matrix_comp')

        end do
     end if

     nullify(tmb%linmat%ks)
     nullify(tmb%linmat%ks_e)
     if (input%lin%scf_mode/=LINEAR_FOE .or. &
         (mod(input%lin%plotBasisFunctions,10) /= WF_FORMAT_NONE) .or. input%lin%diag_end) then
         call init_sparse_matrix_for_KSorbs(iproc, nproc, KSwfn%orbs, input, domain_geocode(at%astruct%dom), &
              at%astruct%cell_dim, input%lin%extra_states, tmb%linmat%ks, tmb%linmat%ks_e)
     end if



  else ! no change in locrad, just confining potential that needs updating

     call define_confinement_data(tmb%confdatarr,tmb%orbs,rxyz,at,&
          & tmb%ham_descr%lzd%hgrids(1),tmb%ham_descr%lzd%hgrids(2),tmb%ham_descr%lzd%hgrids(3),&
          & 4,input%lin%potentialPrefac_highaccuracy,tmb%ham_descr%lzd,tmb%orbs%onwhichatom)

  end if

  call f_release_routine()

end subroutine adjust_locregs_and_confinement



subroutine adjust_DIIS_for_high_accuracy(input, denspot, lowaccur_converged, ldiis_coeff_hist, ldiis_coeff_changed)
  use module_types
  use public_enums
  implicit none

  ! Calling arguments
  type(input_variables), intent(in) :: input
  type(DFT_local_fields), intent(inout) :: denspot
  logical, intent(in) :: lowaccur_converged
  integer, intent(inout) :: ldiis_coeff_hist
  logical, intent(out) :: ldiis_coeff_changed

  if(lowaccur_converged) then
     if (input%lin%scf_mode==LINEAR_DIRECT_MINIMIZATION) then
        ! check whether ldiis_coeff_hist arrays will need reallocating due to change in history length
        if (ldiis_coeff_hist /= input%lin%dmin_hist_highaccuracy) then
           ldiis_coeff_changed=.true.
        else
           ldiis_coeff_changed=.false.
        end if
        ldiis_coeff_hist=input%lin%dmin_hist_highaccuracy
     end if
  else
     if (input%lin%scf_mode==LINEAR_DIRECT_MINIMIZATION) then
        ldiis_coeff_changed=.false.
     end if
  end if

end subroutine adjust_DIIS_for_high_accuracy


subroutine check_whether_lowaccuracy_converged(itout, nit_lowaccuracy, lowaccuracy_convcrit, &
     lowaccur_converged, pnrm_out)
  use module_types
  implicit none

  ! Calling arguments
  integer, intent(in) :: itout
  integer, intent(in) :: nit_lowaccuracy
  real(8), intent(in) :: lowaccuracy_convcrit
  logical, intent(inout) :: lowaccur_converged
  real(kind=8), intent(in) :: pnrm_out

  if(.not.lowaccur_converged .and. &
       (itout>=nit_lowaccuracy+1 .or. pnrm_out<lowaccuracy_convcrit)) then
     lowaccur_converged=.true.
     !cur_it_highaccuracy=0
  end if

end subroutine check_whether_lowaccuracy_converged



subroutine set_variables_for_hybrid(iproc, nlr, input, at, orbs, lowaccur_converged, damping_factor, confdatarr, &
           target_function, nit_basis, nit_scc, mix_hist, locrad, alpha_mix, convCritMix, &
           conv_crit_TMB)
  use module_bigdft_arrays
  use module_types
  use yaml_output
  use public_enums
  use locreg_operations, only: confpot_data
  implicit none

  ! Calling arguments
  integer, intent(in) :: iproc, nlr
  type(input_variables), intent(in) :: input
  type(atoms_data), intent(in) :: at
  type(orbitals_data), intent(in) :: orbs
  logical,intent(out) :: lowaccur_converged
  real(kind=8),intent(in) :: damping_factor
  type(confpot_data),dimension(orbs%norbp), intent(inout) :: confdatarr
  integer, intent(out) :: target_function, nit_basis, nit_scc, mix_hist
  real(kind=8),dimension(nlr), intent(out) :: locrad
  real(kind=8), intent(out) :: alpha_mix, convCritMix, conv_crit_TMB

  ! Local variables
  integer :: iorb, ilr, iiat, itype
  real(kind=8) :: tt, prefac
  logical,dimension(:),allocatable :: written
  logical :: do_write
  character(len=20) :: atomname

  written = f_malloc(at%astruct%ntypes)
  written = .false.

  !if (iproc==0) call yaml_map('damping factor for the confinement',damping_factor,fmt='(es9.2)')
  !if (iproc==0) call yaml_comment('Set the confinement prefactors',hfill='~')
  lowaccur_converged=.false.
  !if (bigdft_mpi%iproc==0) call yaml_comment('Set the confinement prefactors',hfill='~')
  call set_confdatarr(input, at, orbs, orbs%onwhichatom, input%lin%potentialPrefac_lowaccuracy, &
       input%lin%locrad_lowaccuracy, 'Confinement prefactor for hybrid mode', .true., confdatarr)
  !!if (iproc==0) call yaml_sequence(advance='no')
  !!if (iproc==0) call yaml_sequence_open('Confinement prefactor for hybrid mode')
  !!do iorb=1,orbs%norb
  !!    iiat=orbs%onwhichatom(iorb)
  !!    itype=at%astruct%iatype(iiat)
  !!    tt = input%lin%potentialPrefac_lowaccuracy(itype)
  !!    do_write = .not.written(itype)
  !!    written(itype) = .true.
  !!    if(do_write .and. iproc==0) call yaml_sequence(advance='no')
  !!    if(do_write .and. iproc==0) call yaml_mapping_open(flow=.true.)
  !!    atomname=trim(at%astruct%atomnames(itype))
  !!    if(do_write .and. iproc==0) call yaml_map('atom type',atomname)
  !!    if (tt<0.d0) then
  !!        ! Take the default value, based on the cutoff radius
  !!        ilr = orbs%inwhichlocreg(iorb)
  !!        prefac = 20.d0/input%lin%locrad_lowaccuracy(ilr)**4
  !!        if(do_write .and. iproc==0) call yaml_map('value',prefac,fmt='(es8.2)')
  !!        if(do_write .and. iproc==0) call yaml_map('origin','automatic')
  !!    else
  !!        ! Take the specified value
  !!        prefac = tt
  !!        if(do_write .and. iproc==0) call yaml_map('value',prefac,fmt='(es8.2)')
  !!        if(do_write .and. iproc==0) call yaml_map('origin','from file')
  !!    end if
  !!    if (iorb>orbs%isorb .and. iorb<=orbs%isorb+orbs%norbp) then
  !!        confdatarr(iorb-orbs%isorb)%prefac=prefac*damping_factor
  !!    end if
  !!    if(do_write .and. iproc==0) call yaml_mapping_close()
  !!end do
  !!if(iproc==0) call yaml_sequence_close()
  target_function=TARGET_FUNCTION_IS_HYBRID
  nit_basis=input%lin%nItBasis_lowaccuracy
  nit_scc=input%lin%nitSCCWhenFixed_lowaccuracy
  mix_hist=input%lin%mixHist_lowaccuracy
  do ilr=1,nlr
      locrad(ilr)=input%lin%locrad_lowaccuracy(ilr)
  end do
  alpha_mix=input%lin%alpha_mix_lowaccuracy
  convCritMix=input%lin%convCritMix_lowaccuracy
  conv_crit_TMB=input%lin%convCrit_lowaccuracy

  call f_free(written)

end subroutine set_variables_for_hybrid




!SM probably not needed any more
!!subroutine increase_FOE_cutoff(iproc, nproc, lzd, astruct, input, orbs_KS, orbs, foe_obj, init)
!!  use module_base
!!  use module_types
!!  use yaml_output
!!  use foe_base, only: foe_data
!!  implicit none
!!
!!  ! Calling arguments
!!  integer, intent(in) :: iproc, nproc
!!  type(local_zone_descriptors), intent(in) :: lzd
!!  type(atomic_structure), intent(in) :: astruct
!!  type(input_variables), intent(in) :: input
!!  type(orbitals_data), intent(in) :: orbs_KS, orbs
!!  type(foe_data), intent(out) :: foe_obj
!!  logical,intent(in) :: init
!!  ! Local variables
!!  integer :: ilr
!!  real(kind=8),save :: cutoff_incr
!!  real(kind=8),dimension(:,:), allocatable :: locreg_centers
!!
!!  call f_routine(id='increase_FOE_cutoff')
!!
!!  ! Just initialize the save variable
!!  if (init) then
!!      cutoff_incr=0.d0
!!      call f_release_routine()
!!      return
!!  end if
!!
!!
!!  ! How much should the cutoff be increased
!!  cutoff_incr=cutoff_incr+1.d0
!!
!!  if (iproc==0) then
!!      call yaml_newline()
!!      call yaml_map('Need to re-initialize FOE cutoff',.true.)
!!      call yaml_newline()
!!      call yaml_map('Total increase of FOE cutoff wrt input values',cutoff_incr,fmt='(f5.1)')
!!  end if
!!
!!  ! Re-initialize the foe data
!!  locreg_centers = f_malloc((/3,lzd%nlr/),id='locreg_centers')
!!  do ilr=1,lzd%nlr
!!      locreg_centers(1:3,ilr)=lzd%llr(ilr)%locregcenter(1:3)
!!  end do
!!  call init_foe(iproc, nproc, input, orbs_KS, foe_obj,.false.)
!!  call f_free(locreg_centers)
!!
!!  call f_release_routine()
!!
!!end subroutine increase_FOE_cutoff




subroutine set_confdatarr(input, at, lorbs, onwhichatom, potential_prefac, locrad, text, add_sequence, confdatarr)
  use module_bigdft_arrays
  use module_types
  use yaml_output
  use locreg_operations, only: confpot_data
  use module_bigdft_mpi
  implicit none

  ! Calling arguments
  type(orbitals_data), intent(in) :: lorbs
  type(input_variables), intent(in) :: input
  type(atoms_data), intent(in) :: at
  integer, dimension(lorbs%norb), intent(in) :: onwhichatom
  real(kind=8),dimension(at%astruct%ntypes),intent(in) :: potential_prefac
  real(kind=8),dimension(lorbs%norb),intent(in) :: locrad
  character(len=*) :: text
  logical,intent(in) :: add_sequence
  type(confpot_data),dimension(lorbs%norbp), intent(inout) :: confdatarr

  ! Local variables
  integer :: iorb, ilr, iiat, itype, jorb
  real(kind=8) :: tt, prefac, damping_diff
  logical,dimension(:),allocatable :: written
  logical :: do_write
  character(len=20) :: atomname

  written = f_malloc(at%astruct%ntypes)
  written = .false.

  ! Check that the damping factor is the same on all processes
  tt = 0.d0
  do iorb=1,lorbs%norbp
      do jorb=1,lorbs%norbp-1
          tt = max(tt,abs(confdatarr(iorb)%damping-confdatarr(jorb)%damping))
      end do
  end do
  damping_diff = fmpi_maxdiff(1, tt)

  if (bigdft_mpi%iproc==0) call yaml_comment('Set the confinement prefactors',hfill='~')
  if (bigdft_mpi%iproc==0 .and. add_sequence) call yaml_sequence(advance='no')
  if (bigdft_mpi%iproc==0) call yaml_sequence_open(trim(text))
  if(bigdft_mpi%iproc==0) call yaml_sequence(advance='no')
  if(bigdft_mpi%iproc==0) call yaml_mapping_open(flow=.true.)
  if(bigdft_mpi%iproc==0) call yaml_map('max diff damping',damping_diff,fmt='(es8.2)')
  if(bigdft_mpi%iproc==0) call yaml_map('damping value',confdatarr(1)%damping,fmt='(es8.2)')
  if(bigdft_mpi%iproc==0) call yaml_mapping_close()
  do iorb=1,lorbs%norb
      iiat=onwhichatom(iorb)
      itype=at%astruct%iatype(iiat)
      tt = potential_prefac(itype)
      do_write = .not.written(itype)
      written(itype) = .true.
      if(do_write .and. bigdft_mpi%iproc==0) call yaml_sequence(advance='no')
      if(do_write .and. bigdft_mpi%iproc==0) call yaml_mapping_open(flow=.true.)
      atomname=trim(at%astruct%atomnames(itype))
      if(do_write .and. bigdft_mpi%iproc==0) call yaml_map('atom type',atomname)
      if (tt<0.d0) then
          ! Take the default value, based on the cutoff radius
          ilr = lorbs%inwhichlocreg(iorb)
          prefac = 20.d0/locrad(ilr)**4
          if(do_write .and. bigdft_mpi%iproc==0) call yaml_map('value',prefac,fmt='(es8.2)')
          if(do_write .and. bigdft_mpi%iproc==0) call yaml_map('origin','automatic')

      else
          ! Take the specified value
          prefac = tt
          if(do_write .and. bigdft_mpi%iproc==0) call yaml_map('value',prefac,fmt='(es8.2)')
          if(do_write .and. bigdft_mpi%iproc==0) call yaml_map('origin','from file')
      end if
      if (iorb>lorbs%isorb .and. iorb<=lorbs%isorb+lorbs%norbp) then
          confdatarr(iorb-lorbs%isorb)%prefac = prefac*confdatarr(iorb-lorbs%isorb)%damping
      end if
      if(do_write .and. bigdft_mpi%iproc==0) call yaml_mapping_close()
  end do
  if(bigdft_mpi%iproc==0) call yaml_sequence_close()

  call f_free(written)

end subroutine set_confdatarr
