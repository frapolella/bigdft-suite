!> @file
!!  ensemble of routines needed to apply the local potential to the real-space wavefunction
!! @author
!!   Copyright (C) 2005-2013 BigDFT group 
!!   This file is distributed under the terms of the
!!   GNU General Public License, see ~/COPYING file
!!   or http://www.gnu.org/copyleft/gpl.txt .
!!   For the list of contributors, see ~/AUTHORS 

module liborbs_potentials
  use liborbs_precisions
  implicit none
  private

  !> Information for the confining potential to be used in TMB scheme
  !! The potential is supposed to be defined as prefac*(r-rC)**potorder
  type, public :: confpot_data
     integer :: potorder                !< Order of the confining potential
     integer, dimension(3) :: ioffset   !< Offset for the coordinates of potential lr in global region
     real(gp) :: prefac                 !< Prefactor
     real(gp), dimension(3) :: hh       !< Grid spacings in ISF grid
     real(gp), dimension(3) :: rxyzConf !< Confining potential center in global coordinates
     real(gp) :: damping                !< Damping factor to be used after the restart
  end type confpot_data

  public :: nullify_confpot_data
  public :: confinement_data

  interface pot_to_lr
     module procedure global_to_local, global_to_local_parallel, global_to_local_parallel_add
  end interface pot_to_lr
  
  public :: pot_to_lr

  public psir_to_vpsi

contains
  
  pure subroutine nullify_confpot_data(c)
    use f_precisions, only: UNINITIALIZED
    implicit none
    type(confpot_data), intent(out) :: c
    c%potorder = 0
    !the rest is not useful
    c%prefac      = UNINITIALIZED(c%prefac)
    c%hh(1)       = UNINITIALIZED(c%hh(1))
    c%hh(2)       = UNINITIALIZED(c%hh(2))
    c%hh(3)       = UNINITIALIZED(c%hh(3))
    c%rxyzConf(1) = UNINITIALIZED(c%rxyzConf(1))
    c%rxyzConf(2) = UNINITIALIZED(c%rxyzConf(2))
    c%rxyzConf(3) = UNINITIALIZED(c%rxyzConf(3))
    c%ioffset(1)  = UNINITIALIZED(c%ioffset(1))
    c%ioffset(2)  = UNINITIALIZED(c%ioffset(2))
    c%ioffset(3)  = UNINITIALIZED(c%ioffset(3))
    c%damping     = UNINITIALIZED(c%damping)

  end subroutine nullify_confpot_data
  
  function confinement_data(confpotorder, potentialprefac, lr, rxyz) result(confdata)
    use liborbs_precisions
    use locregs
    use box, only: cell
    implicit none
    integer, intent(in) :: confpotorder
    real(gp), intent(in) :: potentialprefac
    type(locreg_descriptors), intent(in) :: lr
    real(gp), dimension(3), intent(in) :: rxyz
    type(confpot_data) :: confdata

    confdata%potorder = confpotorder
    confdata%prefac = potentialprefac
    confdata%hh = lr%mesh%hgrids
    confdata%rxyzConf = rxyz
    confdata%ioffset = lr%nboxi(1,:) - 1
    confdata%damping = 1.0_gp
  end function confinement_data
  
  !> Projects a quantity stored with the global indexes (i1,i2,i3) within the localisation region.
  !! @warning: The quantity must not be stored in a compressed form.
  subroutine global_to_local(Glr,Llr,npot,rho,Lrho)
    use liborbs_precisions
    use at_domain, only: domain_geocode
    use locregs
    implicit none

    ! Arguments
    type(locreg_descriptors),intent(in) :: Llr   ! Local localization region
    type(locreg_descriptors),intent(in) :: Glr   ! Global localization region
    integer, intent(in) :: npot  !number of spins
    real(wp),dimension(glr%mesh%ndim * npot),intent(in) :: rho  ! quantity in global region
    real(wp),dimension(Llr%mesh%ndim * npot),intent(out) :: Lrho ! piece of quantity in local region

    ! Local variable
    integer :: ispin,i1,i2,i3,ii1,ii2,ii3  !integer for loops
    integer :: indSmall, indSpin, indLarge ! indexes for the arrays
    logical:: z_inside, y_inside, x_inside
    integer:: iz, iy, m

    ! Cut out a piece of the quantity (rho) from the global region (rho) and
    ! store it in a local region (Lrho).

!!$     if(Glr%geocode == 'F') then
    if(domain_geocode(Glr%mesh%dom) == 'F') then
       ! Use loop unrolling here
       indSmall=0
       indSpin=0
       do ispin=1,npot
          ! WARNING: I added the factors 2.
          do i3=Llr%nboxi(1,3)+1,Llr%nboxi(2,3)
             iz=(i3-Glr%nboxi(1,3)-1)*Glr%mesh%ndims(2)*Glr%mesh%ndims(1)
             do i2=Llr%nboxi(1,2)+1,Llr%nboxi(2,2)
                iy=(i2-Glr%nboxi(1,2)-1)*Glr%mesh%ndims(1)
                m=mod(Llr%nboxi(2,1)-Llr%nboxi(1,1),4)
                if(m/=0) then
                   do i1=Llr%nboxi(1,1)+1,Llr%nboxi(1,1)+m
                      indSmall=indSmall+1
                      indLarge=iz+iy+i1-Glr%nboxi(1,1)
                      Lrho(indSmall)=rho(indLarge+indSpin)
                   end do
                end if
                do i1=Llr%nboxi(1,1)+1+m,Llr%nboxi(2,1),4
                   Lrho(indSmall+1)=rho(iz+iy+i1-Glr%nboxi(1,3)+0+indSpin)
                   Lrho(indSmall+2)=rho(iz+iy+i1-Glr%nboxi(1,3)+1+indSpin)
                   Lrho(indSmall+3)=rho(iz+iy+i1-Glr%nboxi(1,3)+2+indSpin)
                   Lrho(indSmall+4)=rho(iz+iy+i1-Glr%nboxi(1,3)+3+indSpin)
                   indSmall=indSmall+4
                end do
             end do
          end do
          indSpin=indSpin+int(Glr%mesh%ndim)
       end do
    else
       ! General case
       indSmall=0
       indSpin=0
       do ispin=1,npot
          ! WARNING: I added the factors 2.
          do ii3=Llr%nboxi(1,3)+1,Llr%nboxi(2,3)
             i3 = mod(ii3-Glr%nboxi(1,3)-1,Glr%mesh%ndims(3))+1
             z_inside = (i3>0 .and. i3<=Glr%mesh%ndims(3)+1)
             iz=(i3-1)*Glr%mesh%ndims(2)*Glr%mesh%ndims(1)
             do ii2=Llr%nboxi(1,2)+1,Llr%nboxi(2,2)
                i2 = mod(ii2-Glr%nboxi(1,2)-1,Glr%mesh%ndims(2))+1
                y_inside = (i2>0 .and. i2<=Glr%mesh%ndims(2)+1)
                iy=(i2-1)*Glr%mesh%ndims(1)
                do ii1=Llr%nboxi(1,1)+1,Llr%nboxi(2,1)
                   i1 = mod(ii1-Glr%nboxi(1,1)-1,Glr%mesh%ndims(1))+1
                   x_inside = (i1 > 0 .and. i1 <= Glr%mesh%ndims(1)+1)
                   ! indSmall is the index in the local localization region
                   indSmall=indSmall+1
                   !!if (i3 > 0 .and. i2 > 0 .and. i1 > 0 .and.&                                       !This initializes the buffers of locreg to zeros if outside the simulation box.
                   !!    i3 <= Glr%d%n3i+1 .and. i2 <= Glr%d%n2i+1 .and. i1 <= Glr%d%n1i+1) then       !Should use periodic image instead... MUST FIX THIS.
                   !!   ! indLarge is the index in the global localization region.
                   !!   indLarge=(i3-1)*Glr%d%n2i*Glr%d%n1i + (i2-1)*Glr%d%n1i + i1
                   if(z_inside .and. y_inside .and. x_inside) then
                      indLarge=iz+iy+i1
                      Lrho(indSmall)=rho(indLarge+indSpin)
                   else
                      Lrho(indSmall)= 0.0_wp
                   end if
                end do
             end do
          end do
          indSpin=indSpin+int(Glr%mesh%ndim)
       end do
    end if

  END SUBROUTINE global_to_local
  
  !> Projects a quantity stored with the global indexes (i1,i2,i3) within the localisation region.
  !! @warning
  !!    The quantity must not be stored in a compressed form.
  subroutine global_to_local_parallel(Glr,Llr,size_rho,rho,Lrho,nbox)
    use liborbs_precisions
    use locregs
    use dynamic_memory
    implicit none

    ! Arguments
    type(locreg_descriptors),intent(in) :: Llr   !< Local localization region
    type(locreg_descriptors),intent(in) :: Glr   !< Global localization region
    integer, dimension(2,3), intent(in) :: nbox
    integer, intent(in) :: size_rho  ! size of rho array
    real(wp),dimension(size_rho),intent(in) :: rho  !< quantity in global region
    real(wp),dimension(Llr%mesh%ndim),intent(out) :: Lrho !< piece of quantity in local region

    ! Local variable
    integer :: i1s, i1e, i2s, i2e
    integer :: i3s, i3e ! starting and ending indices on z direction (related to distribution of rho when parallel)
    integer :: ni1, ni2 ! x and y extent of rho
    integer :: i1shift, i2shift, i3shift
    integer :: ispin,ii1,ii2,ii3  !integer for loops
    !integer :: i1,i2,i3
    integer :: indSmall, indSpin, indLarge ! indexes for the arrays
    integer :: ist2S,ist3S, ist2L, ist3L, istsa, ists, istl
    integer :: ii1shift, ii2shift, ii3shift, i1glob, i2glob, i3glob
    integer :: iii1, iii2, iii3

    call f_routine(id='global_to_local_parallel')

    !THIS ROUTINE NEEDS OPTIMIZING
    ! Extract the part of the potential which is needed for the current localization region.
    i3s=modulo(Llr%nboxi(1,3)-Glr%nboxi(1,3)-1,glr%mesh%ndims(3))+1-nbox(1,3)+2 ! starting index of localized  potential with respect to total potential in recvBuf
    i3e=i3s+Llr%mesh%ndims(3)-1 ! ending index of localized potential with respect to total potential in recvBuf
    i2s=modulo(Llr%nboxi(1,2)-Glr%nboxi(1,2)-1,glr%mesh%ndims(2))+1-nbox(1,2)+2
    i2e=i2s+Llr%mesh%ndims(2)-1
    i1s=modulo(Llr%nboxi(1,1)-Glr%nboxi(1,1)-1,glr%mesh%ndims(1))+1-nbox(1,1)+2
    i1e=i1s+Llr%mesh%ndims(1)-1
!!!! Make sure that the length is not larger than the global box (only possible for non-free BC)
    if (nbox(2,1)>=nbox(1,1)) then
       ni1=nbox(2,1)-nbox(1,1)+1
    else
       ! This is the case with aperiodic wrap around
       ni1=nbox(2,1)+glr%mesh%ndims(1)-nbox(1,1)+1
    end if
    if (nbox(2,2)>=nbox(1,2)) then
       ni2=nbox(2,2)-nbox(1,2)+1
    else
       ! This is the case with aperiodic wrap around
       ni2=nbox(2,2)+glr%mesh%ndims(2)-nbox(1,2)+1
    end if

    if (nbox(2,3)<nbox(1,3)) then
       i3shift=nbox(2,3)
    else
       i3shift=0
    end if
    if (nbox(2,2)<nbox(1,2)) then
       i2shift=nbox(2,2)
    else
       i2shift=0
    end if
    if (nbox(2,1)<nbox(1,1)) then
       i1shift=nbox(2,1)
    else
       i1shift=0
    end if

    !!write(*,'(a,8i8)') 'in global_to_local_parallel: i1s, i1e, i2s, i2e, i3s, i3e, ni1, ni2', i1s, i1e, i2s, i2e, i3s, i3e, ni1, ni2

    ! Cut out a piece of the quantity (rho) from the global region (rho) and
    ! store it in a local region (Lrho).
    indSmall=0
    indSpin=0
    ! Deactivate the spin for the moment
    do ispin=1,1!nspin
       !$omp parallel default(none) &
       !$omp shared(Glr, Llr, Lrho, rho, indSpin, i1s, i1e, i2s, i2e, i3s, i3e) &
       !$omp shared(i1shift, i2shift, i3shift, ni1, ni2, nbox) &
       !$omp private(ii1, ii2, ii3, i1glob, i2glob, i3glob, ii1shift, ii2shift, ii3shift) &
       !$omp private(ist3S, ist3L, istsa, ist2S, ist2L, ists, istl, indSmall, indLarge) &
       !$omp private(iii1, iii2, iii3)
       !$omp do
       do ii3=i3s,i3e
          i3glob = ii3+nbox(1,3)-1
          !i3=modulo(i3glob-1,glr%d%n3i)+1
          if (modulo(ii3-1,glr%mesh%ndims(3))+1>modulo(i3e-1,glr%mesh%ndims(3))+1) then
             !This is a line before the wrap around, i.e. one needs a shift since
             ii3shift = i3shift
          else
             ii3shift = 0
          end if
          if (i3glob<=glr%mesh%ndims(3)) then
             iii3=ii3+i3shift
          else
             iii3=modulo(i3glob-1,glr%mesh%ndims(3))+1
          end if
          ist3S = (ii3-i3s)*Llr%mesh%ndims(2)*Llr%mesh%ndims(1)
          ist3L = (iii3-1)*ni2*ni1
          istsa=ist3S-i1s+1
          do ii2=i2s,i2e
             i2glob = ii2+nbox(1,2)-1
             !i2=modulo(i2glob-1,glr%d%n2i)+1
             if (modulo(ii2-1,glr%mesh%ndims(2))+1>modulo(i2e-1,glr%mesh%ndims(2))+1) then
                !This is a line before the wrap around, i.e. one needs a shift since
                !the potential in the global region starts with the wrapped around part
                ii2shift = i2shift
             else
                ii2shift = 0
             end if
             if (i2glob<=glr%mesh%ndims(2)) then
                iii2=ii2+i2shift
             else
                iii2=modulo(i2glob-1,glr%mesh%ndims(2))+1
             end if
             ist2S = (ii2-i2s)*Llr%mesh%ndims(1)
             ist2L = (iii2-1)*ni1
             ists=istsa+ist2S
             istl=ist3L+ist2L
             do ii1=i1s,i1e
                i1glob = ii1+nbox(1,1)-1
                !i1=modulo(i1glob-1,glr%d%n1i)+1
                if (modulo(ii1-1,glr%mesh%ndims(1))+1>modulo(i1e-1,glr%mesh%ndims(1))+1) then
                   !This is a line before the wrap around, i.e. one needs a shift since
                   !the potential in the global region starts with the wrapped around part
                   ii1shift = i1shift
                else
                   ii1shift = 0
                end if
                if (i1glob<=glr%mesh%ndims(1)) then
                   iii1=ii1+i1shift
                else
                   iii1=modulo(i1glob-1,glr%mesh%ndims(1))+1
                end if
                ! indSmall is the index in the local localization region
                indSmall=ists+ii1
                ! indLarge is the index in the global localization region.
                indLarge= iii1+istl
                Lrho(indSmall)=rho(indLarge+indSpin)
                !write(600+bigdft_mpi%iproc,'(a,14i7,2es16.8)') 'i1glob, i2glob, i3glob, i1, i2, i3, iii1, iii2, iii3, i1shift, i2shift, i3shift, indsmall, indlarge, val, testval', &
                !    i1glob, i2glob, i3glob, i1, i2, i3, iii1, iii2, iii3, i1shift, i2shift, i3shift, indsmall, indlarge, Lrho(indSmall), real((i1+(i2-1)*glr%d%n1i+(i3-1)*glr%d%n1i*glr%d%n2i),kind=8)
                !if (abs(Lrho(indSmall)-real((i1+(i2-1)*glr%d%n1i+(i3-1)*glr%d%n1i*glr%d%n2i),kind=8))>1.d-3) then
                !    write(700+bigdft_mpi%iproc,'(a,11i7,2es16.8)') 'i1glob, i2glob, i3glob, i1, i2, i3, iii1, iii2, iii3, indsmall, indlarge, val, testval', &
                !        i1glob, i2glob, i3glob, i1, i2, i3, iii1, iii2, iii3, indsmall, indlarge, Lrho(indSmall), real((i1+(i2-1)*glr%d%n1i+(i3-1)*glr%d%n1i*glr%d%n2i),kind=8)
                !end if
             end do
          end do
       end do
       !$omp end do
       !$omp end parallel
       indSpin=indSpin+size_rho
    end do

    call f_release_routine()

  END SUBROUTINE global_to_local_parallel

  subroutine global_to_local_parallel_add(Glr,Llr,size_rho,rhoadd,Lrho,nbox)
    use liborbs_precisions
    use locregs
    use dynamic_memory
    implicit none

    ! Arguments
    type(locreg_descriptors),intent(in) :: Llr   !< Local localization region
    type(locreg_descriptors),intent(in) :: Glr   !< Global localization region
    integer, dimension(2,3), intent(in) :: nbox
    integer, intent(in) :: size_rho  ! size of rho array
    real(wp),intent(in) :: rhoadd  !< quantity in global region
    real(wp),dimension(Llr%mesh%ndim),intent(out) :: Lrho !< piece of quantity in local region

    real(wp), dimension(:), pointer :: rho

    rho => f_subptr(rhoadd, size = size_rho)
    call global_to_local_parallel(Glr, Llr, size_rho, rho, Lrho, nbox)
  end subroutine global_to_local_parallel_add

  !> apply the potential to the psir wavefunction and calculate potential energy
  subroutine psir_to_vpsi(npot,nspinor,lr,pot,vpsir,epot,confdata,vpsir_noconf,econf)
    use dynamic_memory
    use at_domain, only: domain_geocode
    use locregs
    implicit none
    integer, intent(in) :: npot,nspinor
    type(locreg_descriptors), intent(in) :: lr !< localization region of the wavefunction
    real(wp), dimension(lr%mesh%ndim,npot), intent(in) :: pot
    real(wp), dimension(lr%mesh%ndim,nspinor), intent(inout) :: vpsir
    real(gp), intent(out) :: epot
    type(confpot_data), intent(in), optional :: confdata !< data for the confining potential
    real(wp), dimension(lr%mesh%ndim,nspinor), intent(inout), optional :: vpsir_noconf !< wavefunction with  the potential without confinement applied
    real(gp), intent(out),optional :: econf !< confinement energy
    !local variables
    logical :: confining
    integer, dimension(3) :: ishift !temporary variable in view of wavefunction creation

    call f_routine(id='psir_to_vpsi')

    !write(*,'(a,a4,2l5)') 'in psir_to_vpsi: lr%geocode, present(vpsir_noconf), present(econf)', lr%geocode, present(vpsir_noconf), present(econf)

    epot=0.0_gp
    ishift=(/0,0,0/)
    confining=present(confdata)
    if (confining) confining= (confdata%potorder /=0)

    if (confining) then
!!$         if (lr%geocode == 'F') then
       if (domain_geocode(lr%mesh%dom) == 'F') then
          if (present(vpsir_noconf)) then
             if (.not.present(econf)) stop 'ERROR: econf must be present when vpsir_noconf is present!'
             !call apply_potential_lr(lr%d%n1i,lr%d%n2i,lr%d%n3i,&
             call apply_potential_lr_conf_noconf(lr%mesh%ndims(1),lr%mesh%ndims(2),lr%mesh%ndims(3),&
                  lr%mesh%ndims(1),lr%mesh%ndims(2),lr%mesh%ndims(3),&
                  ishift,lr%mesh_coarse%ndims(2)-1,lr%mesh_coarse%ndims(3)-1,&
                  nspinor,npot,vpsir,pot,epot,&
                  confdata,lr%bounds%ibyyzz_r,vpsir_noconf,econf)
             !confdata=confdata,ibyyzz_r=lr%bounds%ibyyzz_r,psir_noconf=vpsir_noconf,econf=econf)
          else
             !call apply_potential_lr(lr%d%n1i,lr%d%n2i,lr%d%n3i,&
             call apply_potential_lr_conf(lr%mesh%ndims(1),lr%mesh%ndims(2),lr%mesh%ndims(3),&
                  lr%mesh%ndims(1),lr%mesh%ndims(2),lr%mesh%ndims(3),&
                  ishift,lr%mesh_coarse%ndims(2)-1,lr%mesh_coarse%ndims(3)-1,&
                  nspinor,npot,vpsir,pot,epot,&
                  confdata,lr%bounds%ibyyzz_r)
             !confdata=confdata,ibyyzz_r=lr%bounds%ibyyzz_r)
          end if
       else
!!!if (present(vpsir_noconf)) then
!!!if (.not.present(econf)) stop 'ERROR: econf must be present when vpsir_noconf is present!'
!!!!call apply_potential_lr(lr%d%n1i,lr%d%n2i,lr%d%n3i,&
!!!    call apply_potential_lr_conf_noconf_nobounds(lr%d%n1i,lr%d%n2i,lr%d%n3i,&
!!!         lr%d%n1i,lr%d%n2i,lr%d%n3i,&
!!!         ishift,lr%d%n2,lr%d%n3,&
!!!         nspinor,npot,vpsir,pot,epot,&
!!!         confdata,vpsir_noconf,econf)
!!!         !confdata=confdata)
!!!else
          call apply_potential_lr_conf_nobounds(lr%mesh%ndims(1),lr%mesh%ndims(2),lr%mesh%ndims(3),&
               lr%mesh%ndims(1),lr%mesh%ndims(2),lr%mesh%ndims(3),&
               ishift,&
               nspinor,npot,vpsir,pot,epot,&
               confdata)
          !confdata=confdata)
!!! end if
       end if

    else

!!$         if (lr%geocode == 'F') then
       if (domain_geocode(lr%mesh%dom) == 'F') then
          !call apply_potential_lr(lr%d%n1i,lr%d%n2i,lr%d%n3i,&
          call apply_potential_lr_bounds(lr%mesh%ndims(1),lr%mesh%ndims(2),lr%mesh%ndims(3),&
               lr%mesh%ndims(1),lr%mesh%ndims(2),lr%mesh%ndims(3),&
               ishift,lr%mesh_coarse%ndims(2)-1,lr%mesh_coarse%ndims(3)-1,&
               nspinor,npot,vpsir,pot,epot,&
               lr%bounds%ibyyzz_r)
          !     ibyyzz_r=lr%bounds%ibyyzz_r)
       else
          !call apply_potential_lr(lr%d%n1i,lr%d%n2i,lr%d%n3i,&
          call apply_potential_lr_nobounds(lr%mesh%ndims(1),lr%mesh%ndims(2),lr%mesh%ndims(3),&
               lr%mesh%ndims(1),lr%mesh%ndims(2),lr%mesh%ndims(3),&
               ishift,&
               nspinor,npot,vpsir,pot,epot)
       end if
    end if

    call f_release_routine()

  end subroutine psir_to_vpsi

end module liborbs_potentials

!> Routine for applying the local potential
!! Support the adding of a confining potential and the localisation region of the potential
subroutine apply_potential_lr_conf_noconf(n1i,n2i,n3i,n1ip,n2ip,n3ip,ishift,n2,n3,&
     nspinor,npot,psir,pot,epot,confdata,ibyyzz_r,psir_noconf,econf)
  use liborbs_precisions
  use dynamic_memory
  use dictionaries, only: f_err_raise
  use liborbs_potentials, only: confpot_data
  implicit none
  integer, intent(in) :: n1i,n2i,n3i,n1ip,n2ip,n3ip,n2,n3,nspinor,npot
  integer, dimension(3), intent(in) :: ishift !<offset of potential box in wfn box coords.
  real(wp), dimension(n1i,n2i,n3i,nspinor), intent(inout) :: psir !< real-space wfn in lr
  real(wp), dimension(n1ip,n2ip,n3ip,npot), intent(in) :: pot !< real-space pot in lrb
  type(confpot_data), intent(in) :: confdata !< data for the confining potential
  integer, dimension(2,-14:2*n2+16,-14:2*n3+16), intent(in) :: ibyyzz_r !< bounds in lr
  real(gp), intent(out) :: epot
  real(wp),dimension(n1i,n2i,n3i,nspinor),intent(inout) :: psir_noconf !< real-space wfn in lr where only the potential (without confinement) will be applied
  real(gp), intent(out) :: econf
  !local variables
  integer :: i1,i2,i3,ispinor,i1s,i1e,i2s,i2e,i3s,i3e,i1st,i1et,ii1,ii2,ii3,potorder_half
  real(wp) :: tt11,tt11_noconf,cp,r2,z2,y2
  real(wp) :: psir1,pot1,pot1_noconf,x,y,z
  real(gp) :: epot_p,econf_p!,ierr

  call f_routine(id='apply_potential_lr_conf_noconf')

  if (f_err_raise(nspinor==4,'nspinor=4 not supported with noconf')) return

  epot=0.0_wp
  econf=0.d0

  !loop on wavefunction
  !calculate the limits in all the directions
  !regions in which both the potential and wavefunctions are defined
  i3s=max(1,ishift(3)+1)
  i3e=min(n3i,n3ip+ishift(3))
  i2s=max(1,ishift(2)+1)
  i2e=min(n2i,n2ip+ishift(2))
  i1s=max(1,ishift(1)+1)
  i1e=min(n1i,n1ip+ishift(1))

  potorder_half=confdata%potorder/2

  !$omp parallel default(private)&
  !$omp shared(pot,psir,n1i,n2i,n3i,n1ip,n2ip,n3ip,n2,n3,epot,ibyyzz_r,nspinor)&
  !$omp shared(i1s,i1e,i2s,i2e,i3s,i3e,ishift,psir_noconf,econf,confdata,potorder_half)&
  !$omp private(ispinor,i1,i2,i3,epot_p,i1st,i1et,pot1_noconf,tt11_noconf,econf_p)&
  !$omp private(tt11,psir1,pot1,ii1,ii2,ii3)

  !case without bounds
  epot_p=0._gp
  econf_p=0._gp

  !put to zero the external part of psir if the potential is more little than the wavefunction
  !first part of the array
  do ispinor=1,nspinor
     !$omp do 
     do i3=1,i3s-1
        do i2=1,n2i
           do i1=1,n1i
             psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
     end do
     !$omp end do
  end do

  !central part of the array
  do ispinor=1,nspinor
     !$omp do 
     do i3=i3s,i3e

        !first part
        do i2=1,i2s-1
           do i1=1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
        !central part
        do i2=i2s,i2e
           do i1=1,i1s-1
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
           do i1=i1e+1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
        !last part
        do i2=i2e+1,n2i
           do i1=1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do

     end do
     !$omp end do
  end do

  !last part of the array
  do ispinor=1,nspinor
     !$omp do 
     do i3=i3e+1,n3i
        do i2=1,n2i
           do i1=1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
     end do
     !$omp end do
  end do

  !important part of the array
  do ispinor=1,nspinor
     !$omp do reduction(+:epot,econf)
     do i3=i3s,i3e
        z=confdata%hh(3)*real(i3+confdata%ioffset(3),wp)-confdata%rxyzConf(3)
        z2=z**2
        ii3=i3-ishift(3)
        do i2=i2s,i2e
           y=confdata%hh(2)*real(i2+confdata%ioffset(2),wp)-confdata%rxyzConf(2)
           y2=y**2
           ii2=i2-ishift(2)

           i1st=max(i1s,ibyyzz_r(1,i2-15,i3-15)+1) !in bounds coordinates
           i1et=min(i1e,ibyyzz_r(2,i2-15,i3-15)+1) !in bounds coordinates

           !no need of setting up to zero values outside wavefunction bounds
           do i1=i1st,i1et
              x=confdata%hh(1)*real(i1+confdata%ioffset(1),wp)-confdata%rxyzConf(1)
              r2=x**2+y2+z2
              cp=confdata%prefac*r2**potorder_half

              psir1=psir(i1,i2,i3,ispinor)
              !the local potential is always real (npot=1) + confining term
              ii1=i1-ishift(1)
              pot1=pot(ii1,ii2,ii3,1)+cp
              tt11=pot1*psir1

              pot1_noconf=pot(ii1,ii2,ii3,1)
              tt11_noconf=pot1_noconf*psir1
              psir_noconf(i1,i2,i3,ispinor) = tt11_noconf
              econf=econf+real(cp*psir1*psir1,wp)

              epot=epot+tt11*psir1
              psir(i1,i2,i3,ispinor)=tt11
           end do
        end do
     end do
     !$omp end do
  end do
  !$omp end parallel

  
!!!>  !$omp parallel default(private) &
!!!>  !$omp shared(psir,pot1,epot,potorder_half,confdata,econf,ntasks) &
!!!>  !$omp firstprivate(bit)
!!!>  !$omp do reduction(+:epot,econf) (case 0)
!!!>  !$omp taskloop (case(2))
!!!>  do itask=1,ntasks
!!!>     call box_iter_split(bit,ntasks,split_dim=2,itask=itask)
!!!>     !$omp task (case(1))
!!!>     do while(box_next_point(bit))
!!!>        r=distance(bit%mesh,bit%rxyz,confdata%rxyzConf)
!!!>        r2=r**2
!!!>        cp=confdata%prefac*r2**potorder_half
!!!>        psir1=psir(bit%ind,ispinor)
!!!>        !the local potential is always real (npot=1) + confining term
!!!>        ii3=i3-ishift(3)
!!!>        ii2=i2-ishift(2)
!!!>        ii1=i1-ishift(1)
!!!>        pot1=pot(ii1,ii2,ii3,1)+cp
!!!>        tt11=pot1*psir1
!!!>
!!!>        pot1_noconf=pot(ii1,ii2,ii3,1)
!!!>        tt11_noconf=pot1_noconf*psir1
!!!>        psir_noconf(bit%ind,ispinor) = tt11_noconf
!!!>        econf=econf+cp*psir1*psir1
!!!>        epot=epot+tt11*psir1
!!!>        psir(bit%ind,ispinor)=tt11
!!!>     end do
!!!>  end do
!!!>  !$omp taskwait (case(1))
!!!>  !call box_iter_merge(bit) !not necessary for the declaration as firstprivate (in principle)
!!!>  !$omp end parallel
!!!>

  call f_release_routine()

END SUBROUTINE apply_potential_lr_conf_noconf

!> routine for applying the local potential
!! Support the adding of a confining potential and the localisation region of the potential
subroutine apply_potential_lr_conf(n1i,n2i,n3i,n1ip,n2ip,n3ip,ishift,n2,n3,&
     nspinor,npot,psir,pot,epot,confdata,ibyyzz_r)
  use liborbs_precisions
  use dynamic_memory
  use dictionaries, only: f_err_raise 
  use liborbs_potentials, only: confpot_data
  implicit none
  integer, intent(in) :: n1i,n2i,n3i,n1ip,n2ip,n3ip,n2,n3,nspinor,npot
  integer, dimension(3), intent(in) :: ishift !<offset of potential box in wfn box coords.
  real(wp), dimension(n1i,n2i,n3i,nspinor), intent(inout) :: psir !< real-space wfn in lr
  real(wp), dimension(n1ip,n2ip,n3ip,npot), intent(in) :: pot !< real-space pot in lrb
  type(confpot_data), intent(in) :: confdata !< data for the confining potential
  integer, dimension(2,-14:2*n2+16,-14:2*n3+16), intent(in) :: ibyyzz_r !< bounds in lr
  real(gp), intent(out) :: epot
  !local variables
  integer :: i1,i2,i3,ispinor,i1s,i1e,i2s,i2e,i3s,i3e,i1st,i1et,ii1,ii2,ii3,potorder_half
  real(wp) :: tt11,cp,r2,z2,y2
  real(wp) :: psir1,pot1,x,y,z
  real(gp) :: epot_p!,ierr

  call f_routine(id='apply_potential_lr_conf')

  if (f_err_raise(nspinor==4,&
       'nspinor=4 not supported with confining potential')) return

  epot=0.0_wp

  !loop on wavefunction
  !calculate the limits in all the directions
  !regions in which both the potential and wavefunctions are defined
  i3s=max(1,ishift(3)+1)
  i3e=min(n3i,n3ip+ishift(3))
  i2s=max(1,ishift(2)+1)
  i2e=min(n2i,n2ip+ishift(2))
  i1s=max(1,ishift(1)+1)
  i1e=min(n1i,n1ip+ishift(1))

  potorder_half=confdata%potorder/2

  !$omp parallel default(private)&
  !$omp shared(pot,psir,n1i,n2i,n3i,n1ip,n2ip,n3ip,n2,n3,epot,ibyyzz_r,nspinor)&
  !$omp shared(i1s,i1e,i2s,i2e,i3s,i3e,ishift,confdata,potorder_half)&
  !$omp private(ispinor,i1,i2,i3,epot_p,i1st,i1et)&
  !$omp private(tt11,psir1,pot1,ii1,ii2,ii3)

  !case without bounds
  epot_p=0._gp

  !put to zero the external part of psir if the potential is more little than the wavefunction
  !first part of the array
  do ispinor=1,nspinor
     !$omp do 
     do i3=1,i3s-1
        do i2=1,n2i
           do i1=1,n1i
             psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
     end do
     !$omp end do
  end do

  !central part of the array
  do ispinor=1,nspinor
     !$omp do 
     do i3=i3s,i3e

        !first part
        do i2=1,i2s-1
           do i1=1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
        !central part
        do i2=i2s,i2e
           do i1=1,i1s-1
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
           do i1=i1e+1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
        !last part
        do i2=i2e+1,n2i
           do i1=1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do

     end do
     !$omp end do
  end do

  !last part of the array
  do ispinor=1,nspinor
     !$omp do 
     do i3=i3e+1,n3i
        do i2=1,n2i
           do i1=1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
     end do
     !$omp end do
  end do

  !important part of the array
  do ispinor=1,nspinor
     !$omp do reduction(+:epot)
     do i3=i3s,i3e
        z=confdata%hh(3)*real(i3+confdata%ioffset(3),wp)-confdata%rxyzConf(3)
        z2=z**2
        ii3=i3-ishift(3)
        do i2=i2s,i2e
           y=confdata%hh(2)*real(i2+confdata%ioffset(2),wp)-confdata%rxyzConf(2)
           y2=y**2
           ii2=i2-ishift(2)

           i1st=max(i1s,ibyyzz_r(1,i2-15,i3-15)+1) !in bounds coordinates
           i1et=min(i1e,ibyyzz_r(2,i2-15,i3-15)+1) !in bounds coordinates

           !no need of setting up to zero values outside wavefunction bounds
           do i1=i1st,i1et
              x=confdata%hh(1)*real(i1+confdata%ioffset(1),wp)-confdata%rxyzConf(1)
              r2=x**2+y2+z2
              !if (r2>57.76d0) write(*,'(a,6i6, 7f9.2)') 'too large: i1, i2, i3, ishift, x, y, z, conf, r2', i1, i2, i3, confdata%ioffset, x, y, z, confdata%rxyzConf, r2
              !!if (x>7.6d0 .or. y>7.6d0 .or. z>7.6d0) then
              !!    write(*,'(a,6i6, 7f9.2)') 'too large: i1, i2, i3, ishift, x, y, z, conf, r2', i1, i2, i3, confdata%ioffset, x, y, z, confdata%rxyzConf, r2
              !!end if
              cp=confdata%prefac*r2**potorder_half

              psir1=psir(i1,i2,i3,ispinor)
              !the local potential is always real (npot=1) + confining term
              ii1=i1-ishift(1)
              pot1=pot(ii1,ii2,ii3,1)+cp
              tt11=pot1*psir1

              epot=epot+tt11*psir1
              psir(i1,i2,i3,ispinor)=tt11
           end do
        end do
     end do
     !$omp end do
  end do
  
  !!!$omp critical
  !!epot=epot+epot_p
  !!!$omp end critical
  
  !$omp end parallel

  call f_release_routine()

END SUBROUTINE apply_potential_lr_conf


!> Routine for applying the local potential
!! Support the adding of a confining potential and the localisation region of the potential
subroutine apply_potential_lr_conf_nobounds(n1i,n2i,n3i,n1ip,n2ip,n3ip,ishift,nspinor,npot,psir,pot,epot,confdata)
  use liborbs_precisions
  use dynamic_memory
  use liborbs_potentials, only: confpot_data
  implicit none
  integer, intent(in) :: n1i,n2i,n3i,n1ip,n2ip,n3ip,nspinor,npot
  integer, dimension(3), intent(in) :: ishift !<offset of potential box in wfn box coords.
  real(wp), dimension(n1i,n2i,n3i,nspinor), intent(inout) :: psir !< real-space wfn in lr
  real(wp), dimension(n1ip,n2ip,n3ip,npot), intent(in) :: pot !< real-space pot in lrb
  type(confpot_data), intent(in) :: confdata !< data for the confining potential
  real(gp), intent(out) :: epot
  !local variables
  integer :: i1,i2,i3,ispinor,i1s,i1e,i2s,i2e,i3s,i3e,ii1,ii2,ii3,potorder_half
  real(wp) :: tt11,tt22,tt33,tt44,tt13,tt14,tt23,tt24,tt31,tt32,tt41,tt42,r2
  real(wp) :: psir1,psir2,psir3,psir4,pot1,pot2,pot3,pot4,x,y,z,cp,z2,y2,tt
  real(gp) :: epot_p!,ierr

  call f_routine(id='apply_potential_lr_conf_nobounds')

  epot=0.0_wp

  !loop on wavefunction
  !calculate the limits in all the directions
  !regions in which both the potential and wavefunctions are defined
  i3s=max(1,ishift(3)+1)
  i3e=min(n3i,n3ip+ishift(3))
  i2s=max(1,ishift(2)+1)
  i2e=min(n2i,n2ip+ishift(2))
  i1s=max(1,ishift(1)+1)
  i1e=min(n1i,n1ip+ishift(1))

  potorder_half=confdata%potorder/2

  !$omp parallel default(private)&
  !$omp shared(pot,psir,n1i,n2i,n3i,n1ip,n2ip,n3ip,epot,nspinor)&
  !$omp shared(i1s,i1e,i2s,i2e,i3s,i3e,ishift,confdata,potorder_half)&
  !$omp private(ispinor,i1,i2,i3,epot_p)&
  !$omp private(tt11,tt22,tt33,tt44,tt13,tt14,tt23,tt24,tt31,tt32,tt41,tt42)&
  !$omp private(psir1,psir2,psir3,psir4,pot1,pot2,pot3,pot4,ii1,ii2,ii3,tt)

  !case without bounds

  epot_p=0._gp

  !put to zero the external part of psir if the potential is more little than the wavefunction
  !first part of the array
  do ispinor=1,nspinor
     !$omp do 
     do i3=1,i3s-1
        do i2=1,n2i
           do i1=1,n1i
             psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
     end do
     !$omp end do
  end do

  !central part of the array
  do ispinor=1,nspinor
     !$omp do 
     do i3=i3s,i3e

        !first part
        do i2=1,i2s-1
           do i1=1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
        !central part
        do i2=i2s,i2e
           do i1=1,i1s-1
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
           do i1=i1e+1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
        !last part
        do i2=i2e+1,n2i
           do i1=1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
     end do
     !$omp end do
  end do

  !last part of the array
  do ispinor=1,nspinor
     !$omp do 
     do i3=i3e+1,n3i
        do i2=1,n2i
           do i1=1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
     end do
     !$omp end do
  end do

  !important part of the array
  if (nspinor==4) then
     !$omp do reduction(+:epot)
     do i3=i3s,i3e
        z=confdata%hh(3)*real(i3+confdata%ioffset(3),wp)-confdata%rxyzConf(3)
        z2=z**2
        do i2=i2s,i2e
           y=confdata%hh(2)*real(i2+confdata%ioffset(2),wp)-confdata%rxyzConf(2)
           y2=y**2
           !thanks to the optional argument the conditional is done at compile time

           !no need of setting up to zero values outside wavefunction bounds
           do i1=i1s,i1e
              x=confdata%hh(1)*real(i1+confdata%ioffset(1),wp)-confdata%rxyzConf(1)
              r2=x**2+y2+z2
              cp=confdata%prefac*r2**potorder_half

              !wavefunctions
              psir1=psir(i1,i2,i3,1)
              psir2=psir(i1,i2,i3,2)
              psir3=psir(i1,i2,i3,3)
              psir4=psir(i1,i2,i3,4)
              !potentials + confining term
              pot1=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),1)+cp
              pot2=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),2)+cp
              pot3=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),3)+cp
              pot4=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),4)+cp

              !diagonal terms
              tt11=pot1*psir1 !p1
              tt22=pot1*psir2 !p2
              tt33=pot4*psir3 !p3
              tt44=pot4*psir4 !p4
              !Rab*Rb
              tt13=pot2*psir3 !p1
              !Iab*Ib
              tt14=pot3*psir4 !p1
              !Rab*Ib
              tt23=pot2*psir4 !p2
              !Iab*Rb
              tt24=pot3*psir3 !p2
              !Rab*Ra
              tt31=pot2*psir1 !p3
              !Iab*Ia
              tt32=pot3*psir2 !p3
              !Rab*Ia
              tt41=pot2*psir2 !p4
              !Iab*Ra
              tt42=pot3*psir1 !p4

              !value of the potential energy
              tt=tt11*psir1+tt22*psir2+tt33*psir3+tt44*psir4+&
                   2.0_gp*tt31*psir3-2.0_gp*tt42*psir4+2.0_gp*tt41*psir4+2.0_gp*tt32*psir3 
              epot=epot+tt

              !wavefunction update
              !p1=h1p1+h2p3-h3p4
              !p2=h1p2+h2p4+h3p3
              !p3=h2p1+h3p2+h4p3
              !p4=h2p2-h3p1+h4p4
              psir(i1,i2,i3,1)=tt11+tt13-tt14
              psir(i1,i2,i3,2)=tt22+tt23+tt24
              psir(i1,i2,i3,3)=tt33+tt31+tt32
              psir(i1,i2,i3,4)=tt44+tt41-tt42
           end do
        end do
     end do
     !$omp end do

  else !case with nspinor /=4
     do ispinor=1,nspinor
        !$omp do reduction(+:epot)
        do i3=i3s,i3e
           z=confdata%hh(3)*real(i3+confdata%ioffset(3),wp)-confdata%rxyzConf(3)
           z2=z**2
           ii3=i3-ishift(3)
           do i2=i2s,i2e
              y=confdata%hh(2)*real(i2+confdata%ioffset(2),wp)-confdata%rxyzConf(2)
              y2=y**2
              ii2=i2-ishift(2)
              !thanks to the optional argument the conditional is done at compile time
              !no need of setting up to zero values outside wavefunction bounds
              do i1=i1s,i1e
                 x=confdata%hh(1)*real(i1+confdata%ioffset(1),wp)-confdata%rxyzConf(1)
                 r2=x**2+y2+z2
                 cp=confdata%prefac*r2**potorder_half

                 psir1=psir(i1,i2,i3,ispinor)
                 !the local potential is always real (npot=1) + confining term
                 ii1=i1-ishift(1)
                 pot1=pot(ii1,ii2,ii3,1)+cp
                 tt11=pot1*psir1

                 epot=epot+tt11*psir1
                 psir(i1,i2,i3,ispinor)=tt11
              end do
           end do
        end do
        !$omp end do
     end do
  end if
  
  !!!$omp critical
  !!epot=epot+epot_p
  !!!$omp end critical
  
  !$omp end parallel

  call f_release_routine()

END SUBROUTINE apply_potential_lr_conf_nobounds




!!!!!!!> Routine for applying the local potential
!!!!!!!! Support the adding of a confining potential and the localisation region of the potential
!!!!!!subroutine apply_potential_lr_conf_noconf_nobounds(n1i,n2i,n3i,n1ip,n2ip,n3ip,ishift,n2,n3,&
!!!!!!        nspinor,npot,psir,pot,epot,confdata,psir_noconf,econf)
!!!!!!  use module_base
!!!!!!  use module_types
!!!!!!  implicit none
!!!!!!  integer, intent(in) :: n1i,n2i,n3i,n1ip,n2ip,n3ip,n2,n3,nspinor,npot
!!!!!!  integer, dimension(3), intent(in) :: ishift !<offset of potential box in wfn box coords.
!!!!!!  real(wp), dimension(n1i,n2i,n3i,nspinor), intent(inout) :: psir !< real-space wfn in lr
!!!!!!  real(wp), dimension(n1ip,n2ip,n3ip,npot), intent(in) :: pot !< real-space pot in lrb
!!!!!!  type(confpot_data), intent(in) :: confdata !< data for the confining potential
!!!!!!  real(gp), intent(out) :: epot
!!!!!!  real(wp), dimension(n1i,n2i,n3i,nspinor), intent(inout) :: psir_noconf !< real-space wfn in lr where only the potential (without confinement) will be applied
!!!!!!  real(gp), intent(out) :: econf
!!!!!!  !local variables
!!!!!!  integer :: i1,i2,i3,ispinor,i1s,i1e,i2s,i2e,i3s,i3e,ii1,ii2,ii3,potorder_half
!!!!!!  real(wp) :: tt11,tt22,tt33,tt44,tt13,tt14,tt23,tt24,tt31,tt32,tt41,tt42,r2
!!!!!!  real(wp) :: tt11_noconf,tt22_noconf,tt33_noconf,tt44_noconf,tt13_noconf,tt14_noconf
!!!!!!  real(wp) :: tt23_noconf,tt24_noconf,tt31_noconf,tt32_noconf,tt41_noconf,tt42_noconf
!!!!!!  real(wp) :: psir1,psir2,psir3,psir4,pot1,pot2,pot3,pot4,x,y,z,cp,z2,y2,tt
!!!!!!  real(wp) :: pot1_noconf,pot2_noconf,pot3_noconf,pot4_noconf, tt_noconf
!!!!!!  real(gp) :: epot_p, econf_p!,ierr
!!!!!!
!!!!!!  call f_routine(id='apply_potential_lr_conf_nobounds')
!!!!!!
!!!!!!  epot=0.0_wp
!!!!!!  econf=0.0_wp
!!!!!!
!!!!!!  !loop on wavefunction
!!!!!!  !calculate the limits in all the directions
!!!!!!  !regions in which both the potential and wavefunctions are defined
!!!!!!  i3s=max(1,ishift(3)+1)
!!!!!!  i3e=min(n3i,n3ip+ishift(3))
!!!!!!  i2s=max(1,ishift(2)+1)
!!!!!!  i2e=min(n2i,n2ip+ishift(2))
!!!!!!  i1s=max(1,ishift(1)+1)
!!!!!!  i1e=min(n1i,n1ip+ishift(1))
!!!!!!
!!!!!!  potorder_half=confdata%potorder/2
!!!!!!
!!!!!!  !$omp parallel default(private)&
!!!!!!  !$omp shared(pot,psir,n1i,n2i,n3i,n1ip,n2ip,n3ip,n2,n3,epot,nspinor)&
!!!!!!  !$omp
!!!!!!  !shared(i1s,i1e,i2s,i2e,i3s,i3e,ishift,confdata,potorder_half,econf,psir_noconf)&
!!!!!!  !$omp private(ispinor,i1,i2,i3,epot_p)&
!!!!!!  !$omp private(tt11,tt22,tt33,tt44,tt13,tt14,tt23,tt24,tt31,tt32,tt41,tt42)&
!!!!!!  !$omp private(tt11_noconf,tt22_noconf,tt33_noconf,tt44_noconf,tt13_noconf,tt14_noconf)&
!!!!!!  !$omp private(tt23_noconf,tt24_noconf,tt31_noconf,tt32_noconf,tt41_noconf,tt42_noconf)&
!!!!!!  !$omp
!!!!!!  !private(psir1,psir2,psir3,psir4,pot1,pot2,pot3,pot4,ii1,ii2,ii3,tt,tt_noconf)&
!!!!!!  !$omp private(pot1_noconf,pot2_noconf,pot3_noconf,pot4_noconf)
!!!!!!
!!!!!!  !case without bounds
!!!!!!
!!!!!!  epot_p=0._gp
!!!!!!  econf_p=0._gp
!!!!!!
!!!!!!  !put to zero the external part of psir if the potential is more little than the wavefunction
!!!!!!  !first part of the array
!!!!!!  do ispinor=1,nspinor
!!!!!!     !$omp do 
!!!!!!     do i3=1,i3s-1
!!!!!!        do i2=1,n2i
!!!!!!           do i1=1,n1i
!!!!!!             psir(i1,i2,i3,ispinor)=0.0_wp 
!!!!!!           end do
!!!!!!        end do
!!!!!!     end do
!!!!!!     !$omp end do
!!!!!!  end do
!!!!!!
!!!!!!  !central part of the array
!!!!!!  do ispinor=1,nspinor
!!!!!!     !$omp do 
!!!!!!     do i3=i3s,i3e
!!!!!!
!!!!!!        !first part
!!!!!!        do i2=1,i2s-1
!!!!!!           do i1=1,n1i
!!!!!!              psir(i1,i2,i3,ispinor)=0.0_wp 
!!!!!!           end do
!!!!!!        end do
!!!!!!        !central part
!!!!!!        do i2=i2s,i2e
!!!!!!           do i1=1,i1s-1
!!!!!!              psir(i1,i2,i3,ispinor)=0.0_wp 
!!!!!!           end do
!!!!!!           do i1=i1e+1,n1i
!!!!!!              psir(i1,i2,i3,ispinor)=0.0_wp 
!!!!!!           end do
!!!!!!        end do
!!!!!!        !last part
!!!!!!        do i2=i2e+1,n2i
!!!!!!           do i1=1,n1i
!!!!!!              psir(i1,i2,i3,ispinor)=0.0_wp 
!!!!!!           end do
!!!!!!        end do
!!!!!!     end do
!!!!!!     !$omp end do
!!!!!!  end do
!!!!!!
!!!!!!  !last part of the array
!!!!!!  do ispinor=1,nspinor
!!!!!!     !$omp do 
!!!!!!     do i3=i3e+1,n3i
!!!!!!        do i2=1,n2i
!!!!!!           do i1=1,n1i
!!!!!!              psir(i1,i2,i3,ispinor)=0.0_wp 
!!!!!!           end do
!!!!!!        end do
!!!!!!     end do
!!!!!!     !$omp end do
!!!!!!  end do
!!!!!!
!!!!!!  !important part of the array
!!!!!!  if (nspinor==4) then
!!!!!!     !$omp do reduction(+:epot,econf)
!!!!!!     do i3=i3s,i3e
!!!!!!        z=confdata%hh(3)*real(i3+confdata%ioffset(3),wp)-confdata%rxyzConf(3)
!!!!!!        z2=z**2
!!!!!!        do i2=i2s,i2e
!!!!!!           y=confdata%hh(2)*real(i2+confdata%ioffset(2),wp)-confdata%rxyzConf(2)
!!!!!!           y2=y**2
!!!!!!           !thanks to the optional argument the conditional is done at compile time
!!!!!!
!!!!!!           !no need of setting up to zero values outside wavefunction bounds
!!!!!!           do i1=i1s,i1e
!!!!!!              x=confdata%hh(1)*real(i1+confdata%ioffset(1),wp)-confdata%rxyzConf(1)
!!!!!!              r2=x**2+y2+z2
!!!!!!              if (r2>4.d0) write(*,*) 'r2 too large',r2
!!!!!!              write(200+bigdft_mpi%iproc,*) 'r2',r2
!!!!!!              cp=confdata%prefac*r2**potorder_half
!!!!!!
!!!!!!              !wavefunctions
!!!!!!              psir1=psir(i1,i2,i3,1)
!!!!!!              psir2=psir(i1,i2,i3,2)
!!!!!!              psir3=psir(i1,i2,i3,3)
!!!!!!              psir4=psir(i1,i2,i3,4)
!!!!!!              !potentials + confining term
!!!!!!              pot1=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),1)+cp
!!!!!!              pot2=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),2)+cp
!!!!!!              pot3=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),3)+cp
!!!!!!              pot4=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),4)+cp
!!!!!!
!!!!!!              !diagonal terms
!!!!!!              tt11=pot1*psir1 !p1
!!!!!!              tt22=pot1*psir2 !p2
!!!!!!              tt33=pot4*psir3 !p3
!!!!!!              tt44=pot4*psir4 !p4
!!!!!!              !Rab*Rb
!!!!!!              tt13=pot2*psir3 !p1
!!!!!!              !Iab*Ib
!!!!!!              tt14=pot3*psir4 !p1
!!!!!!              !Rab*Ib
!!!!!!              tt23=pot2*psir4 !p2
!!!!!!              !Iab*Rb
!!!!!!              tt24=pot3*psir3 !p2
!!!!!!              !Rab*Ra
!!!!!!              tt31=pot2*psir1 !p3
!!!!!!              !Iab*Ia
!!!!!!              tt32=pot3*psir2 !p3
!!!!!!              !Rab*Ia
!!!!!!              tt41=pot2*psir2 !p4
!!!!!!              !Iab*Ra
!!!!!!              tt42=pot3*psir1 !p4
!!!!!!
!!!!!!              !value of the potential energy
!!!!!!              tt=tt11*psir1+tt22*psir2+tt33*psir3+tt44*psir4+&
!!!!!!                   2.0_gp*tt31*psir3-2.0_gp*tt42*psir4+2.0_gp*tt41*psir4+2.0_gp*tt32*psir3 
!!!!!!              epot=epot+tt
!!!!!!
!!!!!!              !wavefunction update
!!!!!!              !p1=h1p1+h2p3-h3p4
!!!!!!              !p2=h1p2+h2p4+h3p3
!!!!!!              !p3=h2p1+h3p2+h4p3
!!!!!!              !p4=h2p2-h3p1+h4p4
!!!!!!              psir(i1,i2,i3,1)=tt11+tt13-tt14
!!!!!!              psir(i1,i2,i3,2)=tt22+tt23+tt24
!!!!!!              psir(i1,i2,i3,3)=tt33+tt31+tt32
!!!!!!              psir(i1,i2,i3,4)=tt44+tt41-tt42
!!!!!!
!!!!!!              ! Now without confinement
!!!!!!
!!!!!!              pot1_noconf=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),1)
!!!!!!              pot2_noconf=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),2)
!!!!!!              pot3_noconf=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),3)
!!!!!!              pot4_noconf=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),4)
!!!!!!
!!!!!!              !diagonal terms
!!!!!!              tt11_noconf=pot1_noconf*psir1 !p1
!!!!!!              tt22_noconf=pot1_noconf*psir2 !p2
!!!!!!              tt33_noconf=pot4_noconf*psir3 !p3
!!!!!!              tt44_noconf=pot4_noconf*psir4 !p4
!!!!!!              !Rab*Rb
!!!!!!              tt13_noconf=pot2_noconf*psir3 !p1
!!!!!!              !Iab*Ib
!!!!!!              tt14_noconf=pot3_noconf*psir4 !p1
!!!!!!              !Rab*Ib
!!!!!!              tt23_noconf=pot2_noconf*psir4 !p2
!!!!!!              !Iab*Rb
!!!!!!              tt24_noconf=pot3_noconf*psir3 !p2
!!!!!!              !Rab*Ra
!!!!!!              tt31_noconf=pot2_noconf*psir1 !p3
!!!!!!              !Iab*Ia
!!!!!!              tt32_noconf=pot3_noconf*psir2 !p3
!!!!!!              !Rab*Ia
!!!!!!              tt41_noconf=pot2_noconf*psir2 !p4
!!!!!!              !Iab*Ra
!!!!!!              tt42_noconf=pot3_noconf*psir1 !p4
!!!!!!
!!!!!!              !value of the potential energy
!!!!!!              tt_noconf=tt11_noconf*psir1+tt22_noconf*psir2+tt33_noconf*psir3+tt44_noconf*psir4+&
!!!!!!                   2.0_gp*tt31_noconf*psir3-2.0_gp*tt42_noconf*psir4+2.0_gp*tt41_noconf*psir4+2.0_gp*tt32_noconf*psir3 
!!!!!!              econf=econf+tt_noconf
!!!!!!
!!!!!!              psir_noconf(i1,i2,i3,1)=tt11_noconf+tt13_noconf-tt14_noconf
!!!!!!              psir_noconf(i1,i2,i3,2)=tt22_noconf+tt23_noconf+tt24_noconf
!!!!!!              psir_noconf(i1,i2,i3,3)=tt33_noconf+tt31_noconf+tt32_noconf
!!!!!!              psir_noconf(i1,i2,i3,4)=tt44_noconf+tt41_noconf-tt42_noconf
!!!!!!           end do
!!!!!!        end do
!!!!!!     end do
!!!!!!     !$omp end do
!!!!!!
!!!!!!  else !case with nspinor /=4
!!!!!!     do ispinor=1,nspinor
!!!!!!        !$omp do reduction(+:epot)
!!!!!!        do i3=i3s,i3e
!!!!!!           z=confdata%hh(3)*real(i3+confdata%ioffset(3),wp)-confdata%rxyzConf(3)
!!!!!!           z2=z**2
!!!!!!           ii3=i3-ishift(3)
!!!!!!           do i2=i2s,i2e
!!!!!!              y=confdata%hh(2)*real(i2+confdata%ioffset(2),wp)-confdata%rxyzConf(2)
!!!!!!              y2=y**2
!!!!!!              ii2=i2-ishift(2)
!!!!!!              !thanks to the optional argument the conditional is done at compile time
!!!!!!              !no need of setting up to zero values outside wavefunction bounds
!!!!!!              do i1=i1s,i1e
!!!!!!                 x=confdata%hh(1)*real(i1+confdata%ioffset(1),wp)-confdata%rxyzConf(1)
!!!!!!                 r2=x**2+y2+z2
!!!!!!                 cp=confdata%prefac*r2**potorder_half
!!!!!!
!!!!!!                 psir1=psir(i1,i2,i3,ispinor)
!!!!!!                 !the local potential is always real (npot=1) + confining term
!!!!!!                 ii1=i1-ishift(1)
!!!!!!                 pot1=pot(ii1,ii2,ii3,1)+cp
!!!!!!                 tt11=pot1*psir1
!!!!!!
!!!!!!                 epot=epot+tt11*psir1
!!!!!!                 psir(i1,i2,i3,ispinor)=tt11
!!!!!!              end do
!!!!!!           end do
!!!!!!        end do
!!!!!!        !$omp end do
!!!!!!     end do
!!!!!!  end if
!!!!!!  
!!!!!!  !!!$omp critical
!!!!!!  !!epot=epot+epot_p
!!!!!!  !!!$omp end critical
!!!!!!  
!!!!!!  !$omp end parallel
!!!!!!
!!!!!!  call f_release_routine()
!!!!!!
!!!!!!END SUBROUTINE apply_potential_lr_conf_noconf_nobounds


!>   routine for applying the local potential
!! Support the adding of a confining potential and the localisation region of the potential
subroutine apply_potential_lr_nobounds(n1i,n2i,n3i,n1ip,n2ip,n3ip,ishift,nspinor,npot,psir,pot,epot)
  use liborbs_precisions
  use dynamic_memory
  use liborbs_potentials, only: confpot_data
  implicit none
  integer, intent(in) :: n1i,n2i,n3i,n1ip,n2ip,n3ip,nspinor,npot
  integer, dimension(3), intent(in) :: ishift !<offset of potential box in wfn box coords.
  real(wp), dimension(n1i,n2i,n3i,nspinor), intent(inout) :: psir !< real-space wfn in lr
  real(wp), dimension(n1ip,n2ip,n3ip,npot), intent(in) :: pot !< real-space pot in lrb
  real(gp), intent(out) :: epot
  !local variables
  integer :: i1,i2,i3,ispinor,i1s,i1e,i2s,i2e,i3s,i3e,ii1,ii2,ii3
  real(wp) :: tt11,tt22,tt33,tt44,tt13,tt14,tt23,tt24,tt31,tt32,tt41,tt42
  real(wp) :: psir1,psir2,psir3,psir4,pot1,pot2,pot3,pot4,tt
  real(gp) :: epot_p!,ierr

  call f_routine(id='apply_potential_lr_nobounds')

  epot=0.0_wp

  !loop on wavefunction
  !calculate the limits in all the directions
  !regions in which both the potential and wavefunctions are defined
  i3s=max(1,ishift(3)+1)
  i3e=min(n3i,n3ip+ishift(3))
  i2s=max(1,ishift(2)+1)
  i2e=min(n2i,n2ip+ishift(2))
  i1s=max(1,ishift(1)+1)
  i1e=min(n1i,n1ip+ishift(1))

  !$omp parallel default(private)&
  !$omp shared(pot,psir,n1i,n2i,n3i,n1ip,n2ip,n3ip,epot,nspinor)&
  !$omp shared(i1s,i1e,i2s,i2e,i3s,i3e,ishift)&
  !$omp private(ispinor,i1,i2,i3,epot_p)&
  !$omp private(tt11,tt22,tt33,tt44,tt13,tt14,tt23,tt24,tt31,tt32,tt41,tt42)&
  !$omp private(psir1,psir2,psir3,psir4,pot1,pot2,pot3,pot4,ii1,ii2,ii3,tt)

  !case without bounds

  epot_p=0._gp

  !put to zero the external part of psir if the potential is more little than the wavefunction
  !first part of the array
  do ispinor=1,nspinor
     !$omp do 
     do i3=1,i3s-1
        do i2=1,n2i
           do i1=1,n1i
             psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
     end do
     !$omp end do
  end do

  !central part of the array
  do ispinor=1,nspinor
     !$omp do 
     do i3=i3s,i3e

        !first part
        do i2=1,i2s-1
           do i1=1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
        !central part
        do i2=i2s,i2e
           do i1=1,i1s-1
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
           do i1=i1e+1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
        !last part
        do i2=i2e+1,n2i
           do i1=1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
     end do
     !$omp end do
  end do

  !last part of the array
  do ispinor=1,nspinor
     !$omp do 
     do i3=i3e+1,n3i
        do i2=1,n2i
           do i1=1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
     end do
     !$omp end do
  end do

  !important part of the array
  if (nspinor==4) then
     !$omp do reduction(+:epot)
     do i3=i3s,i3e
        do i2=i2s,i2e
           !thanks to the optional argument the conditional is done at compile time

           !no need of setting up to zero values outside wavefunction bounds
           do i1=i1s,i1e

              !wavefunctions
              psir1=psir(i1,i2,i3,1)
              psir2=psir(i1,i2,i3,2)
              psir3=psir(i1,i2,i3,3)
              psir4=psir(i1,i2,i3,4)
              !potentials + confining term
              pot1=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),1)
              pot2=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),2)
              pot3=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),3)
              pot4=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),4)

              !diagonal terms
              tt11=pot1*psir1 !p1
              tt22=pot1*psir2 !p2
              tt33=pot4*psir3 !p3
              tt44=pot4*psir4 !p4
              !Rab*Rb
              tt13=pot2*psir3 !p1
              !Iab*Ib
              tt14=pot3*psir4 !p1
              !Rab*Ib
              tt23=pot2*psir4 !p2
              !Iab*Rb
              tt24=pot3*psir3 !p2
              !Rab*Ra
              tt31=pot2*psir1 !p3
              !Iab*Ia
              tt32=pot3*psir2 !p3
              !Rab*Ia
              tt41=pot2*psir2 !p4
              !Iab*Ra
              tt42=pot3*psir1 !p4

              !value of the potential energy
              tt=tt11*psir1+tt22*psir2+tt33*psir3+tt44*psir4+&
                   2.0_gp*tt31*psir3-2.0_gp*tt42*psir4+2.0_gp*tt41*psir4+2.0_gp*tt32*psir3
              epot=epot+tt

              !wavefunction update
              !p1=h1p1+h2p3-h3p4
              !p2=h1p2+h2p4+h3p3
              !p3=h2p1+h3p2+h4p3
              !p4=h2p2-h3p1+h4p4
              psir(i1,i2,i3,1)=tt11+tt13-tt14
              psir(i1,i2,i3,2)=tt22+tt23+tt24
              psir(i1,i2,i3,3)=tt33+tt31+tt32
              psir(i1,i2,i3,4)=tt44+tt41-tt42
           end do
        end do
     end do
     !$omp end do

  else !case with nspinor /=4
     do ispinor=1,nspinor
        !$omp do reduction(+:epot)
        do i3=i3s,i3e
           ii3=i3-ishift(3)
           do i2=i2s,i2e
              ii2=i2-ishift(2)
              !thanks to the optional argument the conditional is done at compile time
              !no need of setting up to zero values outside wavefunction bounds
              do i1=i1s,i1e

                 psir1=psir(i1,i2,i3,ispinor)
                 !the local potential is always real (npot=1) + confining term
                 ii1=i1-ishift(1)
                 pot1=pot(ii1,ii2,ii3,1)
                 tt11=pot1*psir1

                 epot=epot+tt11*psir1
                 psir(i1,i2,i3,ispinor)=tt11
              end do
           end do
        end do
        !$omp end do
     end do
  end if
  
  !!!$omp critical
  !!epot=epot+epot_p
  !!!$omp end critical
  
  !$omp end parallel

  call f_release_routine()

END SUBROUTINE apply_potential_lr_nobounds

!>   routine for applying the local potential
!! Support the adding of a confining potential and the localisation region of the potential
subroutine apply_potential_lr_bounds(n1i,n2i,n3i,n1ip,n2ip,n3ip,ishift,n2,n3,nspinor,npot,psir,pot,epot,ibyyzz_r)
  use liborbs_precisions
  use dynamic_memory
  implicit none
  integer, intent(in) :: n1i,n2i,n3i,n1ip,n2ip,n3ip,n2,n3,nspinor,npot
  integer, dimension(3), intent(in) :: ishift !<offset of potential box in wfn box coords.
  real(wp), dimension(n1i,n2i,n3i,nspinor), intent(inout) :: psir !< real-space wfn in lr
  real(wp), dimension(n1ip,n2ip,n3ip,npot), intent(in) :: pot !< real-space pot in lrb
  integer, dimension(2,-14:2*n2+16,-14:2*n3+16), intent(in) :: ibyyzz_r !< bounds in lr
  real(gp), intent(out) :: epot
  !local variables
  integer :: i1,i2,i3,ispinor,i1s,i1e,i2s,i2e,i3s,i3e,ii1,ii2,ii3,i1st,i1et
  real(wp) :: tt11,tt22,tt33,tt44,tt13,tt14,tt23,tt24,tt31,tt32,tt41,tt42
  real(wp) :: psir1,psir2,psir3,psir4,pot1,pot2,pot3,pot4,eptmp
  real(gp) :: epot_p!,ierr

  call f_routine(id='apply_potential_lr_bounds')

  epot=0.0_wp

  !loop on wavefunction
  !calculate the limits in all the directions
  !regions in which both the potential and wavefunctions are defined
  i3s=max(1,ishift(3)+1)
  i3e=min(n3i,n3ip+ishift(3))
  i2s=max(1,ishift(2)+1)
  i2e=min(n2i,n2ip+ishift(2))
  i1s=max(1,ishift(1)+1)
  i1e=min(n1i,n1ip+ishift(1))

  !$omp parallel default(private)&
  !$omp shared(pot,psir,n1i,n2i,n3i,n1ip,n2ip,n3ip,n2,n3,epot,ibyyzz_r,nspinor)&
  !$omp shared(i1s,i1e,i2s,i2e,i3s,i3e,ishift)&
  !$omp private(ispinor,i1,i2,i3,epot_p,eptmp)&
  !$omp private(tt11,tt22,tt33,tt44,tt13,tt14,tt23,tt24,tt31,tt32,tt41,tt42)&
  !$omp private(psir1,psir2,psir3,psir4,pot1,pot2,pot3,pot4,ii1,ii2,ii3)

  !case without bounds

  epot_p=0._gp

  !put to zero the external part of psir if the potential is more little than the wavefunction
  !first part of the array
  do ispinor=1,nspinor
     !$omp do 
     do i3=1,i3s-1
        do i2=1,n2i
           do i1=1,n1i
             psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
     end do
     !$omp end do
  end do

  !central part of the array
  do ispinor=1,nspinor
     !$omp do 
     do i3=i3s,i3e

        !first part
        do i2=1,i2s-1
           do i1=1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
        !central part
        do i2=i2s,i2e
           do i1=1,i1s-1
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
           do i1=i1e+1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
        !last part
        do i2=i2e+1,n2i
           do i1=1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
     end do
     !$omp end do
  end do

  !last part of the array
  do ispinor=1,nspinor
     !$omp do 
     do i3=i3e+1,n3i
        do i2=1,n2i
           do i1=1,n1i
              psir(i1,i2,i3,ispinor)=0.0_wp 
           end do
        end do
     end do
     !$omp end do
  end do

  !important part of the array
  if (nspinor==4) then
     !$omp do reduction(+:epot)
     do i3=i3s,i3e
        do i2=i2s,i2e
           !thanks to the optional argument the conditional is done at compile time
           i1st=max(i1s,ibyyzz_r(1,i2-15,i3-15)+1) !in bounds coordinates
           i1et=min(i1e,ibyyzz_r(2,i2-15,i3-15)+1) !in bounds coordinates

           !no need of setting up to zero values outside wavefunction bounds
           do i1=i1st,i1et

              !wavefunctions
              psir1=psir(i1,i2,i3,1)
              psir2=psir(i1,i2,i3,2)
              psir3=psir(i1,i2,i3,3)
              psir4=psir(i1,i2,i3,4)
              !potentials + confining term
              pot1=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),1)
              pot2=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),2)
              pot3=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),3)
              pot4=pot(i1-ishift(1),i2-ishift(2),i3-ishift(3),4)

              !diagonal terms
              tt11=pot1*psir1 !p1
              tt22=pot1*psir2 !p2
              tt33=pot4*psir3 !p3
              tt44=pot4*psir4 !p4
              !Rab*Rb
              tt13=pot2*psir3 !p1
              !Iab*Ib
              tt14=pot3*psir4 !p1
              !Rab*Ib
              tt23=pot2*psir4 !p2
              !Iab*Rb
              tt24=pot3*psir3 !p2
              !Rab*Ra
              tt31=pot2*psir1 !p3
              !Iab*Ia
              tt32=pot3*psir2 !p3
              !Rab*Ia
              tt41=pot2*psir2 !p4
              !Iab*Ra
              tt42=pot3*psir1 !p4

              !value of the potential energy
              eptmp=tt11*psir1+tt22*psir2+tt33*psir3+tt44*psir4+&
                   2.0_gp*tt31*psir3-2.0_gp*tt42*psir4+2.0_gp*tt41*psir4+2.0_gp*tt32*psir3
              epot=epot+eptmp

              !wavefunction update
              !p1=h1p1+h2p3-h3p4
              !p2=h1p2+h2p4+h3p3
              !p3=h2p1+h3p2+h4p3
              !p4=h2p2-h3p1+h4p4
              psir(i1,i2,i3,1)=tt11+tt13-tt14
              psir(i1,i2,i3,2)=tt22+tt23+tt24
              psir(i1,i2,i3,3)=tt33+tt31+tt32
              psir(i1,i2,i3,4)=tt44+tt41-tt42
           end do
        end do
     end do
     !$omp end do

  else !case with nspinor /=4
     do ispinor=1,nspinor
        !$omp do reduction(+:epot)
        do i3=i3s,i3e
           ii3=i3-ishift(3)
           do i2=i2s,i2e
              ii2=i2-ishift(2)
              i1st=max(i1s,ibyyzz_r(1,i2-15,i3-15)+1) !in bounds coordinates
              i1et=min(i1e,ibyyzz_r(2,i2-15,i3-15)+1) !in bounds coordinates
              !no need of setting up to zero values outside wavefunction bounds
              do i1=i1st,i1et
                 psir1=psir(i1,i2,i3,ispinor)
                 !the local potential is always real (npot=1) + confining term
                 ii1=i1-ishift(1)
                 pot1=pot(ii1,ii2,ii3,1)
                 tt11=pot1*psir1

                 epot=epot+real(tt11*psir1,wp)
                 psir(i1,i2,i3,ispinor)=tt11
              end do
           end do
        end do
        !$omp end do
     end do
  end if
  
  !!!$omp critical
  !!epot=epot+epot_p
  !!!$omp end critical
  
  !$omp end parallel


  call f_release_routine()

END SUBROUTINE apply_potential_lr_bounds
