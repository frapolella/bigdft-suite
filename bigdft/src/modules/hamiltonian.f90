module module_bigdft_scf_cycle
  implicit none
  private

  public :: FullHamiltonianApplication
  public :: LocalHamiltonianApplication
  public :: NonLocalHamiltonianApplication
  public :: SynchronizeHamiltonianApplication

contains
  !> Application of the Full Hamiltonian
  subroutine FullHamiltonianApplication(iproc,nproc,lt,at,orbs,&
       Lzd,nlpsp,confdatarr,psi,hpsi,paw,&
       eH_KS,GPU,orbsocc,psirocc)
    use module_precisions
    use module_types
    use public_enums, only: PSPCODE_PAW
    use yaml_output
    use orbitalbasis
    use rhopotential
    use locreg_operations, only: confpot_data
    use module_bigdft_profiling
    use module_bigdft_arrays
    use module_bigdft_errors
    use gpu_utils_interfaces, only: synchronize_interface
    implicit none
    !Arguments
    integer, intent(in) :: iproc,nproc
    type(local_operator), intent(inout) :: lt
    type(atoms_data), intent(in) :: at
    type(orbitals_data), intent(in) :: orbs
    type(local_zone_descriptors),intent(in) :: Lzd
    type(DFT_PSP_projectors), intent(inout) :: nlpsp
    real(wp), dimension(orbs%npsidim_orbs), intent(in) :: psi
    type(confpot_data), dimension(orbs%norbp), intent(in) :: confdatarr
    type(band_structure_energies), intent(inout) :: eH_KS
    !Local variables
    !real(gp), intent(out) :: ekin_sum,epot_sum,eexctX,eproj_sum,evsic
    real(wp), target, dimension(max(1,orbs%npsidim_orbs)), intent(out) :: hpsi
    type(GPU_pointers), intent(inout) :: GPU
    type(orbitals_data), intent(in), optional :: orbsocc
    real(wp), dimension(:), pointer, optional :: psirocc
    !PAW variables:
    type(paw_objects),intent(inout)::paw
    type(orbital_basis) :: psi_ob

    call f_routine(id='FullHamiltonianApplication')

    !put to zero hpsi array (now important since any of the pieces of the hamiltonian is accumulating)
    if (orbs%npsidim_orbs > 0) call f_zero(hpsi(1),orbs%npsidim_orbs)

    !write(*,*) 'lzd%ndimpotisf', lzd%ndimpotisf
    !do i=1,lzd%ndimpotisf
    !    write(210,*) pot(i)
    !end do

    call orbital_basis_associate(psi_ob,orbs=orbs,confdatarr=confdatarr,&
         phis_wvl=psi,Lzd=Lzd,orbsocc=orbsocc,psirocc=psirocc,id='LochamPotKin')
    call LocalHamiltonianApplication(psi_ob,lt,hpsi,eH_KS,GPU)
    call orbital_basis_release(psi_ob)

    !these two sections have to be inverted to profit of overlapping in GPU accelerated case
    call NonLocalHamiltonianApplication(iproc,at,orbs%npsidim_orbs,orbs,&
         Lzd,nlpsp,psi,hpsi,eH_KS%eproj,paw)

    call SynchronizeHamiltonianApplication(nproc,orbs%npsidim_orbs,orbs,Lzd,GPU,hpsi,&
         eH_KS)

    call energies_ensure(eH_KS)

    call f_release_routine()
  END SUBROUTINE FullHamiltonianApplication


  !> Application of the Local Hamiltonian
  subroutine LocalHamiltonianApplication(psi_ob,lt,hpsi,eH_KS,GPU)
    use module_precisions
    use module_dpbox, only: denspot_distribution
    use module_types
    use module_xc
    use module_bigdft_output
    use locreg_operations
    use module_bigdft_mpi
    use module_bigdft_errors
    use module_bigdft_arrays
    use module_bigdft_profiling
    use rhopotential
    use orbitalbasis
    use locregs
    use communications_base
    implicit none
    !logical, intent(in) :: onlypot !< if true, only the potential operator is applied
    type(orbital_basis), intent(in) :: psi_ob
    type(local_operator), intent(inout) :: lt
    type(band_structure_energies), intent(inout) :: eH_KS
    real(wp), dimension(max(1,psi_ob%orbs%npsidim_orbs)), intent(inout) :: hpsi
    type(GPU_pointers), intent(inout) :: GPU
    !local variables
    character(len=*), parameter :: subname='LocalHamiltonianApplication'

    call f_routine(id=subname)

    if (GPU%OCLconv) then
       !pin potential
       !call timing(iproc,'ApplyLocPotKin','ON')
       GPU%hpsi_ASYNC = f_malloc_ptr(max(1, psi_ob%orbs%npsidim_orbs),id='GPU%hpsi_ASYNC')
       call local_hamiltonian_OCL(psi_ob%orbs,psi_ob%dd(1)%lr,&
            psi_ob%orbs%nspin,lt%pot,psi_ob%phis_wvl,GPU%hpsi_ASYNC,eH_KS%ekin,eH_KS%epot,GPU)
       !call timing(iproc,'ApplyLocPotKin','OF')
    else
       call timing(bigdft_mpi%iproc,'ApplyLocPotKin','ON')
       call apply_local_potential(psi_ob, lt, hpsi, &
            eH_KS%epot, eH_KS%evsic, eH_KS%eexctX, ekin = eH_KS%ekin)
       call timing(bigdft_mpi%iproc,'ApplyLocPotKin','OF')
       if (bigdft_mpi%iproc == 0 .and. eH_KS%eexctX /= 0._gp) &
            call yaml_map('Exact Exchange Energy',eH_KS%eexctX,fmt='(1pe18.11)')
    end if

    call f_release_routine()

  END SUBROUTINE LocalHamiltonianApplication

  subroutine NonLocalHamiltonianApplication(iproc,at,npsidim_orbs,orbs,&
       Lzd,nl,psi,hpsi,eproj_sum,paw)
    use module_precisions
    use module_types
    use yaml_output
    use psp_projectors
    use module_atoms
    use orbitalbasis
    use ao_inguess, only: lmax_ao
    use module_bigdft_profiling
    use module_bigdft_arrays
    implicit none
    integer, intent(in) :: iproc, npsidim_orbs
    type(atoms_data), intent(in) :: at
    type(orbitals_data),  intent(in) :: orbs
    type(local_zone_descriptors), intent(in) :: Lzd
    type(DFT_PSP_projectors), intent(inout) :: nl
    real(wp), dimension(npsidim_orbs), intent(in) :: psi
    real(wp), dimension(npsidim_orbs), intent(inout) :: hpsi
    type(paw_objects),intent(inout)::paw
    real(gp), intent(out) :: eproj_sum
    !local variables
    character(len=*), parameter :: subname='NonLocalHamiltonianApplication'
    integer :: nwarnings
    type(ket) :: psi_it
    type(orbital_basis) :: psi_ob
    type(DFT_PSP_projector_iter) :: psp_it
    real(wp) :: eproj

    !integer :: ierr
    !real(kind=4) :: tr0, tr1, t0, t1
    !real(kind=8) :: time0, time1, time2, time3, time4, time5, ttime
    !real(kind=8), dimension(0:4) :: times

    call f_routine(id=subname)

    eproj_sum=0.0_gp

    ! apply all PSP projectors for all orbitals belonging to iproc
    call timing(iproc,'ApplyProj     ','ON')

    !initialize the orbital basis object, for psi and hpsi
    call orbital_basis_associate(psi_ob,orbs=orbs,phis_wvl=psi,Lzd=Lzd,id='nonlocalham')
    !should we calculate the density matrix we have to zero it
    if (associated(nl%iagamma)) call f_zero(nl%gamma_mmp)
    !here we might rework the value of gamma in case we would like to apply some extra

    nwarnings=0
    !if(paw%usepaw) call f_zero(orbs%npsidim_orbs, paw%spsi(1))
    if(paw%usepaw) call f_zero(paw%spsi)

    !here the localisation region should be changed, temporary only for cubic approach

    !apply the projectors  k-point of the processor
    !iterate over the orbital_basis
    psi_it=orbital_basis_iterator(psi_ob)
    loop_kpt: do while(ket_next_kpt(psi_it))
       loop_lr: do while(ket_next_locreg(psi_it,ikpt=psi_it%ikpt))
          call DFT_PSP_projectors_iter_new(psp_it, nl)
          loop_proj: do while (DFT_PSP_projectors_iter_next(psp_it, ilr = psi_it%ilr, &
               & lr = psi_it%lr, glr = lzd%glr))
             call DFT_PSP_projectors_iter_ensure(psp_it, psi_it%kpoint, 0, nwarnings, Lzd%Glr)
             loop_psi_kpt: do while(ket_next(psi_it,ikpt=psi_it%ikpt,ilr=psi_it%ilr))
                call DFT_PSP_projectors_iter_apply(psp_it, psi_it, at, eproj, hpsi, paw)
                eproj_sum = eproj_sum + psi_it%kwgt * psi_it%occup * eproj
             end do loop_psi_kpt
          end do loop_proj
       end do loop_lr
    end do loop_kpt

    call orbital_basis_release(psi_ob)

    !used on the on-the-fly projector creation
    if (nwarnings /= 0 .and. iproc == 0) then
       call yaml_map('Calculating wavelets expansion of projectors. Found warnings',nwarnings,fmt='(i0)')
       call yaml_newline()
       call yaml_warning('Projectors too rough: Consider modifying hgrid and/or the localisation radii.')
    end if

    call timing(iproc,'ApplyProj     ','OF')

    call f_release_routine()
  end subroutine NonLocalHamiltonianApplication

!!$subroutine NonLocalHamiltonianApplication_new(iproc,at,npsidim_orbs,orbs,&
!!$     Lzd,nl,psi,hpsi,eproj_sum,paw)
!!$  use module_base
!!$  use module_types
!!$  use yaml_output
!!$  !  use module_interfaces
!!$  use psp_projectors_base, only: PSP_APPLY_SKIP
!!$  use psp_projectors, only: projector_has_overlap,get_proj_locreg
!!$  use public_enums, only: PSPCODE_PAW
!!$  use module_atoms
!!$  use orbitalbasis
!!$  implicit none
!!$  integer, intent(in) :: iproc, npsidim_orbs
!!$  type(atoms_data), intent(in) :: at
!!$  type(orbitals_data),  intent(in) :: orbs
!!$  type(local_zone_descriptors), intent(in) :: Lzd
!!$  type(DFT_PSP_projectors), intent(inout) :: nl
!!$  real(wp), dimension(npsidim_orbs), intent(in) :: psi
!!$  real(wp), dimension(npsidim_orbs), intent(inout) :: hpsi
!!$  type(paw_objects),intent(inout)::paw
!!$  real(gp), intent(out) :: eproj_sum
!!$  !local variables
!!$  character(len=*), parameter :: subname='NonLocalHamiltonianApplication'
!!$  logical :: overlap
!!$  integer :: istart_ck,nwarnings
!!$  integer :: iproj,istart_c,mproj,iilr
!!$  type(ket) :: psi_it
!!$  type(orbital_basis) :: psi_ob
!!$  type(atoms_iterator) :: atit
!!$  real(wp), dimension(:), pointer :: hpsi_ptr,spsi_ptr
!!$
!!$  !integer :: ierr
!!$  !real(kind=4) :: tr0, tr1, t0, t1
!!$  !real(kind=8) :: time0, time1, time2, time3, time4, time5, ttime
!!$  !real(kind=8), dimension(0:4) :: times
!!$
!!$  call f_routine(id='NonLocalHamiltonianApplication')
!!$
!!$  eproj_sum=0.0_gp
!!$
!!$  ! apply all PSP projectors for all orbitals belonging to iproc
!!$  call timing(iproc,'ApplyProj     ','ON')
!!$
!!$  !initialize the orbital basis object, for psi and hpsi
!!$  call orbital_basis_associate(psi_ob,orbs=orbs,phis_wvl=psi,Lzd=Lzd)
!!$
!!$  nwarnings=0
!!$  if(paw%usepaw) call f_zero(orbs%npsidim_orbs, paw%spsi(1))
!!$
!!$  !here the localisation region should be changed, temporary only for cubic approach
!!$
!!$  !apply the projectors following the strategy (On-the-fly calculation or not)
!!$
!!$  !apply the projectors  k-point of the processor
!!$  !iterate over the orbital_basis
!!$  psi_it=orbital_basis_iterator(psi_ob)
!!$
!!$  !iterate over the projectors
!!$  prit=projector_iterator(nl)
!!$
!!$  loop_kpt: do while(ket_next_kpt(psi_it))
!!$     loop_lr: do while(ket_next_locreg(psi_it,ikpt=psi_it%ikpt))
!!$        if (nl%on_the_fly) then
!!$           loop_proj: do while(projector_next(prit,ilr=psi_it%ilr,lr=psi_it%lr))
!!$              loop_psi_kpt: do while(ket_next(psi_it,ikpt=psi_it%ikpt,ilr=psi_it%ilr))
!!$                 hpsi_ptr => ob_ket_map(hpsi,psi_it)
!!$                 if (paw%usepaw) then
!!$                    spsi_ptr => ob_ket_map(paw%spsi,psi_it)
!!$                    call apply_atproj_iorb_paw(prit%iat,psi_it%iorbp,prit%istart_c,&
!!$                         at,psi_it%ob%orbs,psi_it%lr,nl,&
!!$                         psi_it%phi_wvl,hpsi_ptr,spsi_ptr,eproj_sum,&
!!$                         paw)
!!$                 else
!!$                    if (psi_it%nspinor > 1) then !which means 2 or 4
!!$                       ncplx_w=2
!!$                       n_w=psi_it%nspinor/2
!!$                    else
!!$                       ncplx_w=1
!!$                       n_w=1
!!$                    end if
!!$                    call NL_HGH_application(prit%hij,&
!!$                         prit%ncplx,prit%mproj,prit%lr,prit%proj,&
!!$                         ncplx_w,n_w,psi_it%lr,prit%tolr,prit%nl%wpack,prit%nl%scpr,prit%nl%cproj,prit%nl%hcproj,&
!!$                         psi_it%phi_wvl,hpsi_ptr,eproj)
!!$                    eproj_sum=eproj_sum+psi_it%kwgt*psi_it%occup*eproj
!!$                 end if
!!$              end do loop_psi_kpt
!!$           end do loop_proj
!!$        else
!!$           loop_psi_kpt2: do while(ket_next(psi_it,ikpt=psi_it%ikpt,ilr=psi_it%ilr))
!!$              loop_proj_2: do while(projector_next(prit,ilr=psi_it%ilr,lr=psi_it%lr))
!!$                 hpsi_ptr => ob_ket_map(hpsi,psi_it)
!!$                 if (paw%usepaw) then
!!$                    spsi_ptr => ob_ket_map(paw%spsi,psi_it)
!!$                    call apply_atproj_iorb_paw(prit%iat,psi_it%iorbp,prit%istart_c,&
!!$                         at,psi_it%ob%orbs,psi_it%lr,nl,&
!!$                         psi_it%phi_wvl,hpsi_ptr,spsi_ptr,eproj_sum,&
!!$                         paw)
!!$                 else
!!$                    if (psi_it%nspinor > 1) then !which means 2 or 4
!!$                       ncplx_w=2
!!$                       n_w=psi_it%nspinor/2
!!$                    else
!!$                       ncplx_w=1
!!$                       n_w=1
!!$                    end if
!!$                    call NL_HGH_application(prit%hij,&
!!$                         prit%ncplx,prit%mproj,prit%lr,prit%proj,&
!!$                         ncplx_w,n_w,psi_it%lr,prit%tolr,prit%nl%wpack,prit%nl%scpr,prit%nl%cproj,prit%nl%hcproj,&
!!$                         psi_it%phi_wvl,hpsi_ptr,eproj)
!!$                    eproj_sum=eproj_sum+psi_it%kwgt*psi_it%occup*eproj
!!$                 end if
!!$              end do loop_proj_2
!!$           end do loop_psi_kpt2
!!$        end if
!!$     end do loop_lr
!!$  end do loop_kpt
!!$
!!$  call orbital_basis_release(psi_ob)
!!$
!!$  if (.not. nl%on_the_fly .and. Lzd%nlr==1) then !TO BE REMOVED WITH NEW PROJECTOR APPLICATION
!!$     if (prit%istart_ck-1 /= nl%nprojel .and. orbs%norbp>0) then
!!$        call f_err_throw('Incorrect once-and-for-all psp application, istart_ck, nprojel= '+&
!!$             yaml_toa([prit%istart_ck,nl%nprojel]),err_name='BIGDFT_RUNTIME_ERROR')
!!$     end if
!!$  end if
!!$
!!$  !used on the on-the-fly projector creation
!!$  if (prit%nwarnings /= 0 .and. iproc == 0) then
!!$     call yaml_map('Calculating wavelets expansion of projectors. Found warnings',nwarnings,fmt='(i0)')
!!$     call yaml_newline()
!!$     call yaml_warning('Projectors too rough: Consider modifying hgrid and/or the localisation radii.')
!!$  end if
!!$
!!$  call timing(iproc,'ApplyProj     ','OF')
!!$
!!$  call f_release_routine()
!!$
!!$end subroutine NonLocalHamiltonianApplication_new


  !> routine which puts a barrier to ensure that both local and nonlocal hamiltonians have been applied
  !! in the GPU case puts a barrier to end the overlapped Local and nonlocal applications
  subroutine SynchronizeHamiltonianApplication(nproc,npsidim_orbs,orbs,Lzd,GPU,&
       hpsi,eH_KS)
    use module_precisions
    use module_types
    use module_bigdft_mpi
    use module_bigdft_profiling
    use module_bigdft_arrays
    use wrapper_linalg
    use locregs
    implicit none
    integer, intent(in) :: nproc,npsidim_orbs
    type(orbitals_data), intent(in) :: orbs
    type(local_zone_descriptors), intent(in) :: Lzd
    type(GPU_pointers), intent(inout) :: GPU
    type(band_structure_energies), intent(inout) :: eH_KS
    !real(gp), intent(inout) :: ekin_sum,epot_sum,eproj_sum,evsic,eexctX
    real(wp), dimension(npsidim_orbs), intent(inout) :: hpsi
    !local variables
    character(len=*), parameter :: subname='SynchronizeHamiltonianApplication'
    integer :: iorb,ispsi,ilr
    real(gp), dimension(4) :: wrkallred

    call f_routine(id='SynchronizeHamiltonianApplication')

    if(GPU%OCLconv) then! needed also in the non_ASYNC since now NlPSP is before .and. ASYNCconv)) then
       call finish_hamiltonian_OCL(orbs,eH_KS%ekin,eH_KS%epot,GPU)
       ispsi=1
       do iorb=1,orbs%norbp
          ilr=orbs%inWhichLocreg(orbs%isorb+iorb)
          call axpy(array_dim(Lzd%Llr(ilr))*orbs%nspinor,&
               1.0_wp,GPU%hpsi_ASYNC(ispsi),1,hpsi(ispsi),1)
          ispsi=ispsi+array_dim(Lzd%Llr(ilr))*orbs%nspinor
       end do
       call f_free_ptr(GPU%hpsi_ASYNC)
    endif

    call energies_synchronization(eH_KS,nproc,bigdft_mpi%mpi_comm)
    call f_release_routine()

  END SUBROUTINE SynchronizeHamiltonianApplication
end module module_bigdft_scf_cycle
