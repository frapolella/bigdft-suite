module forces_linear

  implicit none
  private

  ! Public routines
  public :: nonlocal_forces_linear
  public :: local_hamiltonian_stress_linear
  public :: erf_stress

  contains

    subroutine erf_stress(at,rxyz,dpbox,iproc,nproc,rho,tens)
      use module_precisions
      use module_types
      use module_fft_sg
      use module_dpbox
      use module_bigdft_mpi
      use module_bigdft_profiling
      use module_bigdft_errors
      use numerics
      use module_bigdft_arrays
      implicit none
      !passed var
      type(atoms_data), intent(in) :: at
      type(denspot_distribution), intent(in) :: dpbox
      real(gp), dimension(3,at%astruct%nat), target, intent(in) :: rxyz
      integer,intent(in) :: iproc,nproc
      real(dp), dimension(dpbox%mesh%ndims(1)*dpbox%mesh%ndims(2)*max(dpbox%n3p,1)), intent(in), target :: rho
      real(dp),dimension(6), intent(out) :: tens
      !local var
      character(len=*), parameter :: subname='erf_stress'
      real(dp),allocatable :: rhog(:,:,:,:,:)
      real(dp),dimension(:),pointer :: rhor
      integer :: ierr
      real(dp) :: p(3),g2,rloc,setv,fac
      real(dp) :: rx,ry,rz,sfr,sfi,rhore,rhoim
      real(dp) :: potg,potg2
      real(dp) :: Zion
      integer :: iat,ityp,iout,iiout,nout,noutp,ii,isout,jproc
      integer :: j1,j2,j3,i1,i2,i3,inzee,ind
      real(dp) :: routp
      integer,dimension(:),allocatable :: nout_par

      call f_routine(id='erf_stress')

      if (nproc > 1) then
         rhor = f_malloc_ptr(dpbox%mesh%ndim,id='rhor')
         call dpbox_gather(dpbox, rhor, rho)
      else
         rhor => rho        
      end if

      !  pi = 4.0_gp*atan(1.0_gp)
      rhog = f_malloc((/2,dpbox%mesh%ndims(1)+1,dpbox%mesh%ndims(2)+1,&
           dpbox%mesh%ndims(3)+1,2/),id='rhog')
      tens(:)=0.0_dp ; p(:)=0.0_dp

      ! calculate total rho(G)
      !rhog=0.0_dp
      call f_zero(rhog)
      !$omp parallel default(none) &
      !$omp shared(dpbox, rhog, rhor) &
      !$omp private(i1, i2, i3, ind)
      !$omp do schedule(static)
      do i3=1,dpbox%mesh%ndims(3)
         do i2=1,dpbox%mesh%ndims(2)
            do i1=1,dpbox%mesh%ndims(1)
               ind=i1+(i2-1)*dpbox%mesh%ndims(1)+&
                    (i3-1)*dpbox%mesh%ndims(1)*dpbox%mesh%ndims(2)
               rhog(1,i1,i2,i3,1)=rhor(ind)
               rhog(2,i1,i2,i3,1)=0.d0
            end do
         end do
      end do
      !$omp end do
      !$omp end parallel

      ! DO FFT OF DENSITY: Rho(r) -FFT-> Rho(G)
      inzee=1
      call FFT(dpbox%mesh%ndims(1),dpbox%mesh%ndims(2),dpbox%mesh%ndims(3),&
           dpbox%mesh%ndims(1)+1,dpbox%mesh%ndims(2)+1,dpbox%mesh%ndims(3)+1,&
           rhog,-1,inzee)   
      rhog=rhog/real(dpbox%mesh%ndim,kind=8)

      tens=0.0_dp

      ! Collapse the loops over nat and n3i
      nout = at%astruct%nat*dpbox%mesh%ndims(3)
      routp = real(nout,kind=8)/real(nproc,kind=8)
      noutp = floor(routp)
      ii = nout - noutp*nproc
      if (iproc<ii) noutp = noutp + 1
      nout_par = f_malloc0(0.to.nproc-1,id='nout_par')
      nout_par(iproc) = noutp
      if (nproc>1) then
         !call fmpi_allreduce(nout_par(0), nproc, FMPI_SUM, comm=bigdft_mpi%mpi_comm)
         call fmpi_allreduce(nout_par,op=FMPI_SUM, comm=bigdft_mpi%mpi_comm)
      end if
      if (sum(nout_par)/=nout) then
         call f_err_throw('wrong partition of the outer loop',err_name='BIGDT_RUNTIME_ERROR')
      end if
      isout = 0
      do jproc=0,iproc-1
         isout = isout + nout_par(jproc)
      end do

      !do iat=1,at%astruct%nat                          ! SUM OVER ATOMS
      do iout=1,noutp!at%astruct%nat*n3i

         iiout = isout + iout

         iat = (iiout-1)/dpbox%mesh%ndims(3) + 1
         ityp=at%astruct%iatype(iat)                ! ityp
         rloc=at%psppar(0,0,ityp)           ! take corresp. r_loc
         Zion = real(at%nelpsp(ityp),kind=8)

         !coordinates of new center (atom)
         rx=real(rxyz(1,iat),kind=8) 
         ry=real(rxyz(2,iat),kind=8) 
         rz=real(rxyz(3,iat),kind=8)

         potg=0.0_dp

         i3 = modulo(iiout-1,dpbox%mesh%ndims(3)) + 1
         j3=i3-(i3/(dpbox%mesh%ndims(3)/2+2))*dpbox%mesh%ndims(3)-1
         p(3)=real(j3,dp)/(dpbox%mesh%ndims(3)*dpbox%mesh%hgrids(3))         

         !$omp parallel default(none) &
         !$omp shared(inzee, i3, dpbox, rx, ry, rz, rhog, Zion, rloc, tens) &
         !$omp private(i2, j2, i1, j1, sfr, sfi, rhore, rhoim, g2, fac, setv, potg, potg2) &
         !$omp firstprivate(p)
         !$omp do reduction(-:tens)
         do i2=1,dpbox%mesh%ndims(2)
            j2=i2-(i2/(dpbox%mesh%ndims(2)/2+2))*dpbox%mesh%ndims(2)-1
            p(2)=real(j2,dp)/(dpbox%mesh%ndims(2)*dpbox%mesh%hgrids(2))    

            do i1=1,dpbox%mesh%ndims(1)
               j1=i1-(i1/(dpbox%mesh%ndims(1)/2+2))*dpbox%mesh%ndims(1)-1
               p(1)=real(j1,dp)/(dpbox%mesh%ndims(1)*dpbox%mesh%hgrids(1))

               ! calculate structural factor exp(-2*pi*i*R*G)
               sfr=cos(-2.0_gp*pi*(rx*p(1)+ry*p(2)+rz*p(3)))
               sfi=sin(-2.0_gp*pi*(rx*p(1)+ry*p(2)+rz*p(3)))

               ! multiply density by shift /structural/ factor 
               rhore=rhog(1,i1,i2,i3,inzee)*sfr
               rhoim=rhog(2,i1,i2,i3,inzee)*sfi

               ! use analytical expression for rhog^el
               ! multiply by  Kernel 1/pi/G^2 in reciprocal space

               g2=real(p(1)**2+p(2)**2+p(3)**2,kind=8)

               !set = rhog^el (analytic)
               fac=(Zion/rloc**3.0_gp)/sqrt(2.0_gp*pi)/(2.0_gp*pi)
               fac=fac/real(dpbox%mesh%ndim*dpbox%mesh%volume_element,kind=8)                    !Division by Volume
               setv=((sqrt(pi*2.0_gp*rloc**2.0_gp))**3)*fac*exp(-pi*pi*g2*2.0_gp*rloc**2.0_gp)

               if (g2 /= 0.d0) then

                  potg = -setv/(pi*g2)  ! V^el(G)
                  potg2 = (setv/pi)*((real(1.d0,kind=8)/g2**2.d0)&
                       +real(pi*pi*2.d0*rloc**2.d0/g2,kind=8))

                  !STRESS TENSOR
                  tens(1)=tens(1)-(rhore+rhoim)*(potg2*2.0_gp*p(1)*p(1)+potg)
                  tens(2)=tens(2)-(rhore+rhoim)*(potg2*2.0_gp*p(2)*p(2)+potg)
                  tens(3)=tens(3)-(rhore+rhoim)*(potg2*2.0_gp*p(3)*p(3)+potg)
                  tens(6)=tens(6)-(rhore+rhoim)*(potg2*2.0_gp*p(1)*p(2))
                  tens(5)=tens(5)-(rhore+rhoim)*(potg2*2.0_gp*p(1)*p(3))
                  tens(4)=tens(4)-(rhore+rhoim)*(potg2*2.0_gp*p(2)*p(3))

               end if  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! g2 /=0
            end do !i1
         end do !i2
         !$omp end do
         !$omp end parallel

      end do !iat -atoms

!!$  !not needed as the stress tensor is reduced afterwards
!!$  if (nproc>1) then
!!$      call fmpi_allreduce(tens(1), 6, FMPI_SUM, comm=bigdft_mpi%mpi_comm)
!!$  end if


      call f_free(nout_par)

      if (nproc>1) then
         call f_free_ptr(rhor)
      else
         nullify(rhor)
      end if
      call f_free(rhog)

      call f_release_routine()

    END SUBROUTINE erf_stress


    !> Calculates the nonlocal forces on all atoms arising from the wavefunctions 
    !! belonging to iproc and adds them to the force array
    !! recalculate the projectors at the end if refill flag is .true.
    subroutine nonlocal_forces_linear(iproc,nproc,glr,at,&
         ob,nlpsp,lzd,denskern,denskern_mat,fsep,calculate_strten,strten)
      use module_precisions
      use module_types
      use module_bigdft_profiling
      use module_bigdft_mpi
      use sparsematrix_base, only: sparse_matrix, matrices, sparsematrix_malloc, assignment(=), SPARSE_FULL
      use sparsematrix, only: gather_matrix_from_taskgroups
      use public_enums, only: PSPCODE_HGH,PSPCODE_HGH_K,PSPCODE_HGH_K_NLCC,&
           PSPCODE_PAW
    
      use yaml_output
      use locregs
      use at_domain, only: domain_volume
      use module_bigdft_arrays
      use orbitalbasis
      implicit none
      !Arguments-------------
      type(atoms_data), intent(in) :: at
      type(local_zone_descriptors), intent(in) :: lzd
      type(DFT_PSP_projectors), intent(inout) :: nlpsp
      logical, intent(in) :: calculate_strten
      integer, intent(in) :: iproc, nproc
      type(locreg_descriptors) :: glr
      type(orbital_basis), intent(in) :: ob
      type(sparse_matrix),intent(in) :: denskern
      type(matrices),intent(inout) :: denskern_mat
      real(gp), dimension(3,at%astruct%nat), intent(inout) :: fsep
      real(gp), dimension(6), intent(out) :: strten
      !local variables--------------
      integer :: i
      real(gp) :: Enl,vol
      integer :: jproc,ii
      integer,dimension(:),allocatable :: nat_par, isat_par!, sendcounts, recvcounts, senddspls, recvdspls
      integer,dimension(:),allocatable :: is_supfun_per_atom, supfun_per_atom, scalprod_send_lookup
      integer,dimension(:),pointer :: scalprod_lookup
      !integer,dimension(:,:),allocatable :: iat_startend
      !real(dp),dimension(:,:,:,:,:,:,:),allocatable :: scalprod_sendbuf
      real(dp),dimension(:,:,:),allocatable :: scalprod_sendbuf_new
      real(dp),dimension(:,:,:),pointer :: scalprod_new
      integer :: ndir!=9 !3 for forces, 9 for forces and stresses
      real(kind=8),dimension(:),allocatable :: denskern_gathered
      !integer,dimension(:,:),allocatable :: iorbminmax, iatminmax 
      integer :: nscalprod_send, jat
    
      !integer,parameter :: MAX_SIZE=268435456 !max size of the array scalprod, in elements
    
      !integer :: ldim, gdim
      !real(8),dimension(:),allocatable :: phiglobal
      !real(8),dimension(2,0:9,7,3,4,at%astruct%nat,orbsglobal%norb) :: scalprodglobal
      !scalprodglobal=0.d0
      !!allocate(phiglobal(array_dim(lzd%glr)))
    
      real(kind=4) :: tr0, tr1, trt0, trt1
      real(kind=8) :: time0, time1, time2, ttime
      logical, parameter :: extra_timing=.false.
    
    
    
      call f_routine(id='nonlocal_forces_linear')
    
      if (extra_timing) call cpu_time(trt0)
    
    
      ! Gather together the entire density kernel
      denskern_gathered = sparsematrix_malloc(denskern,iaction=SPARSE_FULL,id='denskern_gathered')
      call gather_matrix_from_taskgroups(iproc, nproc, bigdft_mpi%mpi_comm, &
           denskern, denskern_mat%matrix_compr, denskern_gathered)
    
      ! Determine how many atoms each MPI task will handle
      nat_par = f_malloc(0.to.nproc-1,id='nat_par')
      isat_par = f_malloc(0.to.nproc-1,id='isat_par')
      ii=nlpsp%nregions/nproc
      nat_par(0:nproc-1)=ii
      ii=nlpsp%nregions-ii*nproc
      do i=0,ii-1
         nat_par(i)=nat_par(i)+1
      end do
      isat_par(0)=0
      do jproc=1,nproc-1
         isat_par(jproc)=isat_par(jproc-1)+nat_par(jproc-1)
      end do
    
    
      ! Number of support functions having an overlap with the projector of a given atom
      supfun_per_atom = f_malloc0(nlpsp%nregions,id='supfun_per_atom')
      is_supfun_per_atom = f_malloc0(nlpsp%nregions,id='is_supfun_per_atom')
    
      !always put complex scalprod
      !also nspinor for the moment is the biggest as possible
    
      if (calculate_strten) then
         ndir=9
      else
         ndir=3
      end if
    
      !strten=0.d0
      !vol=real(at%astruct%cell_dim(1)*at%astruct%cell_dim(2)*at%astruct%cell_dim(3),gp)
      vol=domain_volume(at%astruct%cell_dim,at%astruct%dom)
      !sab=0.d0
    
      ! Determine the size of the array scalprod_sendbuf (indicated by iat_startend)
      call determine_dimension_scalprod(lzd, nlpsp, &
               ob%orbs, supfun_per_atom, nscalprod_send)
      scalprod_sendbuf_new = f_malloc0((/ 1.to.size(nlpsp%scpr), -1.to.ndir, &
           1.to.max(nscalprod_send,1) /),id='scalprod_sendbuf_new')
      scalprod_send_lookup = f_malloc(max(nscalprod_send,1), id='scalprod_send_lookup')
    
      is_supfun_per_atom(1) = 0
      do jat=2,nlpsp%nregions
         is_supfun_per_atom(jat) = is_supfun_per_atom(jat-1) + supfun_per_atom(jat-1)
      end do
    
      ! Calculate the values of scalprod
    
      if (extra_timing) call cpu_time(tr0)
      !call calculate_scalprod()
      call  calculate_scalprod(iproc, ndir, size(nlpsp%scpr), ob, &
            lzd, nlpsp, at, glr, is_supfun_per_atom, &
            size(scalprod_send_lookup), scalprod_send_lookup, scalprod_sendbuf_new)
      if (extra_timing) call cpu_time(tr1)
      if (extra_timing) time0=real(tr1-tr0,kind=8)
    
    
      ! Communicate scalprod
      !call transpose_scalprod()
      call transpose_scalprod(iproc, nproc, nlpsp, nat_par, isat_par, &
               ndir, size(nlpsp%scpr), scalprod_sendbuf_new, &
               supfun_per_atom, is_supfun_per_atom, &
               size(scalprod_send_lookup), scalprod_send_lookup, scalprod_new, scalprod_lookup)
      if (extra_timing) call cpu_time(tr0)
      if (extra_timing) time1=real(tr0-tr1,kind=8)
    
      call calculate_forces_kernel(ndir, nat_par(iproc), size(nlpsp%scpr), isat_par(iproc), ob, &
               denskern, nlpsp, at%astruct%nat, denskern_gathered, scalprod_new, supfun_per_atom, &
               is_supfun_per_atom, calculate_strten, vol, size(scalprod_lookup), scalprod_lookup, &
               Enl, strten, fsep)
    
      if (extra_timing) call cpu_time(tr1)
      if (extra_timing) time2=real(tr1-tr0,kind=8)
    
    
    
      call f_free(is_supfun_per_atom)
      call f_free(supfun_per_atom)
      call f_free(scalprod_sendbuf_new)
      call f_free(scalprod_send_lookup)
      call f_free_ptr(scalprod_lookup)
    
    
      !!call fmpi_allreduce(Enl,1,FMPI_SUM, bigdft_mpi%mpi_comm)
      !!if (bigdft_mpi%iproc==0) call yaml_map('Enl',Enl)
    
      call f_free_ptr(scalprod_new)
      call f_free(nat_par)
      call f_free(isat_par)
      call f_free(denskern_gathered)
    
      if (extra_timing) call cpu_time(trt1)
      if (extra_timing) ttime=real(trt1-trt0,kind=8)
    
      if (extra_timing.and.iproc==0) print*,'nonloc (scal, trans, calc):',time0,time1,time2,time0+time1+time2,ttime
    
    
    
      call f_release_routine()
    
    
    END SUBROUTINE nonlocal_forces_linear
    
    subroutine determine_dimension_scalprod(lzd, nlpsp, &
               orbs, supfun_per_atom, nscalprod_send)
      use module_bigdft_profiling
      use module_types, only: atoms_data, local_zone_descriptors, &
                              DFT_PSP_projectors, orbitals_data
      use psp_projectors, only: DFT_PSP_projector_iter, DFT_PSP_projectors_iter_new, DFT_PSP_projectors_iter_next
      implicit none
    
      ! Calling arguments
      type(local_zone_descriptors),intent(in) :: lzd
      type(DFT_PSP_projectors), intent(in) :: nlpsp
      type(orbitals_data),intent(in) :: orbs
      integer,dimension(nlpsp%nregions),intent(inout) :: supfun_per_atom 
      integer,intent(out) :: nscalprod_send

      ! Local variables
      type(DFT_PSP_projector_iter) :: iter
      integer :: ikpt, isorb, ieorb, iorb, iiorb, ilr, nspinor 

      call f_routine(id='determine_dimension_scalprod')
   
      nscalprod_send = 0
      norbp_if: if (orbs%norbp>0) then
    
         !look for the strategy of projectors application
         if (nlpsp%on_the_fly) then
            !apply the projectors on the fly for each k-point of the processor
            !starting k-point
            ikpt=orbs%iokpt(1)
            loop_kptD: do
    
               call orbs_in_kpt(ikpt,orbs,isorb,ieorb,nspinor)
    
               do iorb=isorb,ieorb
                  iiorb=orbs%isorb+iorb
                  ilr=orbs%inwhichlocreg(iiorb)
                  call DFT_PSP_projectors_iter_new(iter, nlpsp)
                  do while (DFT_PSP_projectors_iter_next(iter, ilr, lzd%llr(ilr), lzd%glr))
                     supfun_per_atom(iter%iregion) = supfun_per_atom(iter%iregion) + 1
                     nscalprod_send = nscalprod_send + 1 !ii
                  end do
               end do
    
               if (ieorb == orbs%norbp) exit loop_kptD
               ikpt=ikpt+1
            end do loop_kptD
    
         else
    
            stop 'carefully test this section...'
    !calculate all the scalar products for each direction and each orbitals
    
            !!   !apply the projectors  k-point of the processor
            !!   !starting k-point
            !!   ikpt=orbs%iokpt(1)
            !!   loop_kpt: do
    
            !!      call orbs_in_kpt(ikpt,orbs,isorb,ieorb,nspinor)
    
            !!      do iorb=isorb,ieorb
            !!         iiorb=orbs%isorb+iorb
            !!         ilr=orbs%inwhichlocreg(iiorb)
            !!         ! Quick check
            !!         if (lzd%llr(ilr)%ns1>nlpsp%pspd(iiat)%plr%ns1+nlpsp%pspd(iiat)%plr%d%n1 .or. &
            !!             nlpsp%pspd(iiat)%plr%ns1>lzd%llr(ilr)%ns1+lzd%llr(ilr)%d%n1 .or. &
            !!             lzd%llr(ilr)%ns2>nlpsp%pspd(iiat)%plr%ns2+nlpsp%pspd(iiat)%plr%d%n2 .or. &
            !!             nlpsp%pspd(iiat)%plr%ns2>lzd%llr(ilr)%ns2+lzd%llr(ilr)%d%n2 .or. &
            !!             lzd%llr(ilr)%ns3>nlpsp%pspd(iiat)%plr%ns3+nlpsp%pspd(iiat)%plr%d%n3 .or. &
            !!             nlpsp%pspd(iiat)%plr%ns3>lzd%llr(ilr)%ns3+lzd%llr(ilr)%d%n3) then
            !!             cycle 
            !!         else
            !!             iat_startend(1,iproc) = min(iat_startend(1,iproc),iat)
            !!             iat_startend(2,iproc) = max(iat_startend(2,iproc),iat)
            !!         end if
            !!      end do
            !!      if (ieorb == orbs%norbp) exit loop_kpt
            !!      ikpt=ikpt+1
            !!   end do loop_kpt
    
         end if
    
      else norbp_if
    
         !!iat_startend(1,iproc) = 1
         !!iat_startend(2,iproc) = 1
    
      end if norbp_if
    
      !if (nproc>1) then
      !   call fmpi_allreduce(iat_startend, FMPI_SUM, bigdft_mpi%mpi_comm)
      !end if
    
      call f_release_routine()
    
    end subroutine determine_dimension_scalprod
    
    
    subroutine calculate_scalprod(iproc, ndir, scpr_dim, ob, &
               lzd, nlpsp, at, glr, is_supfun_per_atom, &
               nscalprod_send, scalprod_send_lookup, scalprod_sendbuf_new)
      use module_precisions
      use module_bigdft_profiling
      use module_types, only: orbitals_data, local_zone_descriptors, &
                              atoms_data, DFT_PSP_projectors
      use locregs
      use orbitalbasis
      use module_bigdft_arrays
      use psp_projectors_base
      use psp_projectors
      implicit none
    
      ! Calling arguments
      integer,intent(in) :: iproc, ndir, scpr_dim
      integer,intent(in) :: nscalprod_send
      type(orbital_basis),intent(in) :: ob
      type(local_zone_descriptors),intent(in) :: lzd
      type(DFT_PSP_projectors),intent(inout),target :: nlpsp
      type(atoms_data),intent(in) :: at
      type(locreg_descriptors),intent(in) :: glr
      integer,dimension(nlpsp%nregions),intent(in) :: is_supfun_per_atom
      integer,dimension(nscalprod_send),intent(inout) :: scalprod_send_lookup
      real(kind=8),dimension(scpr_dim,-1:ndir,1:nscalprod_send),intent(inout) ::  scalprod_sendbuf_new
    
      ! Local variables
      type(ket) :: psi_it
      type(DFT_PSP_projector_iter) :: psp_it
      integer :: iii, nwarnings
      integer :: idir
      integer,dimension(:),allocatable :: is_supfun_per_atom_tmp
      logical, dimension(:), allocatable :: lr_mask
      real(kind=4) :: tr0, tr1, trt0, trt1
      real(kind=8) :: time0, time1, ttime
      logical, parameter :: extra_timing=.false.
    
      call f_routine(id='calculate_scalprod')
    
      time0=0.0d0
      time1=0.0d0
    
      if (extra_timing) call cpu_time(trt0)
    
      lr_mask=f_malloc0(Lzd%nlr,id='lr_mask')
      call update_lrmask_array(Lzd%nlr,ob%orbs,lr_mask)
      call update_nlpsp(nlpsp,Lzd%nlr,Lzd%llr,Lzd%Glr,lr_mask)
      call f_free(lr_mask)

      is_supfun_per_atom_tmp = f_malloc(nlpsp%nregions,id='is_supfun_per_atom_tmp')
      call vcopy(nlpsp%nregions, is_supfun_per_atom(1), 1, is_supfun_per_atom_tmp(1), 1)
    
      psi_it = orbital_basis_iterator(ob)
      loop_kpt: do while(ket_next_kpt(psi_it))
         loop_psi: do while(ket_next(psi_it,ikpt=psi_it%ikpt))
            call DFT_PSP_projectors_iter_new(psp_it, nlpsp)
            loop_proj: do while (DFT_PSP_projectors_iter_next(psp_it, &
                 ilr = psi_it%ilr, lr = psi_it%lr, glr = lzd%glr))
               is_supfun_per_atom_tmp(psp_it%iregion) = &
                    is_supfun_per_atom_tmp(psp_it%iregion) + 1
               iii = is_supfun_per_atom_tmp(psp_it%iregion)
               scalprod_send_lookup(iii) = psi_it%iorb

               do idir=0,ndir

                  !calculate projectors
                  if (extra_timing) call cpu_time(tr0)
                  call DFT_PSP_projectors_iter_ensure(psp_it, psi_it%kpoint, idir, nwarnings, glr)
                  if (extra_timing) call cpu_time(tr1)
                  if (extra_timing) time0=time0+real(tr1-tr0,kind=8)
                  if (extra_timing) call cpu_time(tr0)
                  if (idir == 0) then
                     call DFT_PSP_projectors_iter_scpr(psp_it, psi_it, at, &
                          scalprod_sendbuf_new(:, idir, iii), &
                          scalprod_sendbuf_new(1, -1, iii))
                  else
                     call DFT_PSP_projectors_iter_scpr(psp_it, psi_it, at, &
                          scalprod_sendbuf_new(:, idir, iii))
                  end if
                  if (extra_timing) call cpu_time(tr1)
                  if (extra_timing) time1=time1+real(tr1-tr0,kind=8)
               end do
            end do loop_proj
         end do loop_psi
      end do loop_kpt
      call f_free(is_supfun_per_atom_tmp)
    
      if (extra_timing) call cpu_time(trt1)
      if (extra_timing) ttime=real(trt1-trt0,kind=8)
    
      if (extra_timing.and.iproc==0) print*,'calcscalprod (proj, wpdot):',time0,time1,time0+time1,ttime
    
      call f_release_routine()
    
    end subroutine calculate_scalprod
    
    
    
    subroutine transpose_scalprod(iproc, nproc, nlpsp, nat_par, isat_par, &
               ndir, scpr_dim, scalprod_sendbuf_new, &
               supfun_per_atom, is_supfun_per_atom, &
               nscalprod_send, scalprod_send_lookup, scalprod_new, scalprod_lookup)
      use module_bigdft_profiling
      use module_bigdft_mpi
      use module_types, only: atoms_data
      use module_bigdft_arrays
      use psp_projectors_base
      implicit none
    
      ! Calling arguments
      integer,intent(in) :: iproc, nproc, ndir, scpr_dim, nscalprod_send
      integer,dimension(0:nproc-1),intent(in) :: nat_par, isat_par
      type(DFT_PSP_projectors),intent(in) :: nlpsp
      !real(kind=8),dimension(1:2,0:ndir,1:m_max,1:i_max,1:l_max,1:nscalprod_send),intent(in) ::  scalprod_sendbuf_new
      real(kind=8),dimension(scpr_dim*(ndir+2)*nscalprod_send),intent(in) ::  scalprod_sendbuf_new
      integer,dimension(nlpsp%nregions),intent(inout) :: supfun_per_atom 
      integer,dimension(nlpsp%nregions),intent(inout) :: is_supfun_per_atom
      integer,dimension(nscalprod_send),intent(inout) :: scalprod_send_lookup
      real(kind=8),dimension(:,:,:),pointer :: scalprod_new
      integer,dimension(:),pointer :: scalprod_lookup
    
      ! Local variables
      integer :: jjat
      integer :: isrc, idst, ncount, nel, iat, ii, iiat, jat, jproc, nscalprod_recv
      integer,dimension(:),allocatable :: is_supfun_per_atom_tmp, scalprod_lookup_recvbuf
      integer,dimension(:),allocatable :: nsendcounts, nsenddspls, nrecvcounts, nrecvdspls, supfun_per_atom_recv
      integer,dimension(:),allocatable :: nsendcounts_tmp, nsenddspls_tmp, nrecvcounts_tmp, nrecvdspls_tmp
      real(kind=8),dimension(:),allocatable :: scalprod_recvbuf
    
      call f_routine(id='transpose_scalprod')
    
    
    
      ! Prepare communication arrays for alltoallv
      nsendcounts = f_malloc0(0.to.nproc-1,id='nsendcounts')
      nsenddspls = f_malloc(0.to.nproc-1,id='nsenddspls')
      nrecvcounts = f_malloc(0.to.nproc-1,id='nrecvcounts')
      nrecvdspls = f_malloc(0.to.nproc-1,id='nrecvdspls')
      do jproc=0,nproc-1
         do jat=1,nat_par(jproc)
            jjat = isat_par(jproc) + jat
            nsendcounts(jproc) = nsendcounts(jproc) + supfun_per_atom(jjat)
         end do
      end do
      nsenddspls(0) = 0
      do jproc=1,nproc-1
         nsenddspls(jproc) = nsenddspls(jproc-1) + nsendcounts(jproc-1)
      end do
    
    
      ! Communicate the send counts and receive displacements using another alltoallv
      nsendcounts_tmp = f_malloc(0.to.nproc-1,id='nsendcounts_tmp')
      nsenddspls_tmp = f_malloc(0.to.nproc-1,id='nsenddspls_tmp')
      nrecvcounts_tmp = f_malloc(0.to.nproc-1,id='nrecvcounts_tmp')
      nrecvdspls_tmp = f_malloc(0.to.nproc-1,id='nrecvdspls_tmp')
      do jproc=0,nproc-1
         nsendcounts_tmp(jproc) = 1
         nsenddspls_tmp(jproc) = jproc
         nrecvcounts_tmp(jproc) = 1
         nrecvdspls_tmp(jproc) = jproc
      end do
      if (nproc>1) then       
!!$         call mpialltoallv(nsendcounts, nsendcounts_tmp, nsenddspls_tmp, &
!!$              nrecvcounts, nrecvcounts_tmp, nrecvdspls_tmp, bigdft_mpi%mpi_comm)
         call fmpi_alltoall(sendbuf=nsendcounts,recvbuf=nrecvcounts,comm=bigdft_mpi%mpi_comm)
      else
         call f_memcpy(n=nsendcounts_tmp(0), src=nsendcounts(0), dest=nrecvcounts(0))
      end if
      nrecvdspls(0) = 0
      do jproc=1,nproc-1
         nrecvdspls(jproc) = nrecvdspls(jproc-1) + nrecvcounts(jproc-1)
      end do
    
      ! Communicate the number of scalprods per atom, which will be needed as a switch
      supfun_per_atom_recv = f_malloc(max(nat_par(iproc),1)*nproc,id='supfun_per_atom_recv')
      do jproc=0,nproc-1
         nsendcounts_tmp(jproc) = nat_par(jproc)
         nsenddspls_tmp(jproc) = isat_par(jproc)
         nrecvcounts_tmp(jproc) = nat_par(iproc)
         nrecvdspls_tmp(jproc) = jproc*nat_par(iproc)
      end do
      if (nproc>1) then
!!$         call mpialltoallv(supfun_per_atom, nsendcounts_tmp, nsenddspls_tmp, &
!!$              supfun_per_atom_recv, nrecvcounts_tmp, nrecvdspls_tmp, bigdft_mpi%mpi_comm)
         call fmpi_alltoall(sendbuf=supfun_per_atom,&
              sendcounts=nsendcounts_tmp,sdispls=nsenddspls_tmp, &
              recvbuf=supfun_per_atom_recv,&
              recvcounts=nrecvcounts_tmp,rdispls=nrecvdspls_tmp,&
              comm=bigdft_mpi%mpi_comm)
      else
         call f_memcpy(n=nsendcounts_tmp(0), src=supfun_per_atom(1), dest=supfun_per_atom_recv(1))
      end if
    
      ! Determine the size of the receive buffer
      nscalprod_recv = sum(nrecvcounts)
      scalprod_new = f_malloc_ptr((/ 1.to.scpr_dim, -1.to.ndir, &
           1.to.max(nscalprod_recv,1) /),id='scalprod_new')
      scalprod_recvbuf = f_malloc(scpr_dim*(ndir+2)*max(nscalprod_recv,1),id='scalprod_recvbuf')
      scalprod_lookup_recvbuf = f_malloc(max(nscalprod_recv,1), id='scalprod_send_lookup_recvbuf')
      scalprod_lookup = f_malloc_ptr(max(nscalprod_recv,1), id='scalprod_lookup')
    
      ! Communicate the lookup array
      if (nproc>1) then
         !call mpialltoallv(scalprod_send_lookup, nsendcounts, nsenddspls, &
         !scalprod_lookup_recvbuf, nrecvcounts, nrecvdspls, bigdft_mpi%mpi_comm)
         call fmpi_alltoall(sendbuf=scalprod_send_lookup,&
              sendcounts=nsendcounts,sdispls=nsenddspls, &
              recvbuf=scalprod_lookup_recvbuf,&
              recvcounts=nrecvcounts,rdispls=nrecvdspls,&
              comm=bigdft_mpi%mpi_comm)

      else
         call f_memcpy(n=nsendcounts(0), src=scalprod_send_lookup(1), dest=scalprod_lookup_recvbuf(1))
      end if
    
      ! Communicate the scalprods
      ncount = scpr_dim*(ndir+2)
      nsendcounts(:) = nsendcounts(:)*ncount
      nsenddspls(:) = nsenddspls(:)*ncount
      nrecvcounts(:) = nrecvcounts(:)*ncount
      nrecvdspls(:) = nrecvdspls(:)*ncount
      if (nproc>1) then
         call fmpi_alltoall(sendbuf=scalprod_sendbuf_new,&
              sendcounts=nsendcounts,sdispls=nsenddspls, &
              recvbuf=scalprod_recvbuf,&
              recvcounts=nrecvcounts,rdispls=nrecvdspls,&
              comm=bigdft_mpi%mpi_comm)
!!$         call mpialltoallv(scalprod_sendbuf_new, nsendcounts, nsenddspls, &
!!$              scalprod_recvbuf, nrecvcounts, nrecvdspls, bigdft_mpi%mpi_comm)

      else
         !call f_memcpy(n=nsendcounts(0), src=scalprod_sendbuf_new(1,0,1,1,1,1), dest=scalprod_recvbuf(1))
         call f_memcpy(n=nsendcounts(0), src=scalprod_sendbuf_new(1), dest=scalprod_recvbuf(1))
      end if
    
      ! Now the value of supfun_per_atom can be summed up, since each task has all scalprods for a given atom.
      ! In principle this is only necessary for the atoms handled by a given task, but do it for the moment for all...
      if (nproc>1) then
         call fmpi_allreduce(supfun_per_atom, FMPI_SUM, comm=bigdft_mpi%mpi_comm)
      end if
      ! The starting points have to be recalculated.
      is_supfun_per_atom(1) = 0
      do jat=2,nlpsp%nregions
         is_supfun_per_atom(jat) = is_supfun_per_atom(jat-1) + supfun_per_atom(jat-1)
      end do
    
    
      ! Rearrange the elements
      is_supfun_per_atom_tmp = f_malloc(nlpsp%nregions,id='is_supfun_per_atom_tmp')
      !ncount = 2*(ndir+1)*m_max*i_max*l_max
      call vcopy(nlpsp%nregions, is_supfun_per_atom(1), 1, is_supfun_per_atom_tmp(1), 1)
      ii = 1
      isrc = 1
      do jproc=0,nproc-1
         do iat=1,nat_par(iproc)
            iiat = isat_par(iproc) + iat
            nel = supfun_per_atom_recv(ii)
            idst = is_supfun_per_atom_tmp(iiat) - is_supfun_per_atom(isat_par(iproc)+1) + 1
            if (nel>0) then
               call vcopy(nel*ncount, scalprod_recvbuf((isrc-1)*ncount+1), 1, scalprod_new(1,-1,idst), 1)
               call vcopy(nel, scalprod_lookup_recvbuf(isrc), 1, scalprod_lookup(idst), 1)
            end if
            is_supfun_per_atom_tmp(iiat) = is_supfun_per_atom_tmp(iiat) + nel
            isrc = isrc + nel
            ii = ii + 1
         end do
      end do
    
      call f_free(is_supfun_per_atom_tmp)
      call f_free(scalprod_recvbuf)
      call f_free(nsendcounts)
      call f_free(nsenddspls)
      call f_free(nrecvcounts)
      call f_free(nrecvdspls)
      call f_free(nsendcounts_tmp)
      call f_free(nsenddspls_tmp)
      call f_free(nrecvcounts_tmp)
      call f_free(nrecvdspls_tmp)
      call f_free(scalprod_lookup_recvbuf)
      call f_free(supfun_per_atom_recv)
    
      call f_release_routine()
    
    end subroutine transpose_scalprod
    
    
    
    subroutine calculate_forces_kernel(ndir, ntmp, scpr_dim, isat, ob, &
               denskern, nlpsp, nat, denskern_gathered, scalprod_new, supfun_per_atom, &
               is_supfun_per_atom, calculate_strten, vol, nscalprod_recv, scalprod_lookup, &
               Enl, strten, fsep)
      !use module_base
      use module_bigdft_arrays
      use module_precisions
      use module_types, only: atoms_data, orbitals_data
      use sparsematrix_base, only: sparse_matrix
      use sparsematrix_init, only: matrixindex_in_compressed
      use public_enums, only: PSPCODE_HGH, PSPCODE_HGH_K, PSPCODE_HGH_K_NLCC
      use module_bigdft_profiling
      use psp_projectors_base
      use psp_projectors
      use compression
      use orbitalbasis
      implicit none
    
      ! Calling arguments
      integer, intent(in) :: ndir, ntmp, scpr_dim, nscalprod_recv, isat, nat
      type(orbital_basis),intent(in) :: ob
      type(sparse_matrix),intent(in) :: denskern
      type(DFT_PSP_projectors),intent(in) :: nlpsp
      real(kind=8),dimension(denskern%nvctr*denskern%nspin),intent(in) :: denskern_gathered
      real(kind=8),dimension(scpr_dim,-1:ndir,1:nscalprod_recv),intent(in) :: scalprod_new
      integer,dimension(nlpsp%nregions),intent(in) :: supfun_per_atom 
      integer,dimension(nlpsp%nregions),intent(in) :: is_supfun_per_atom
      logical,intent(in) :: calculate_strten
      real(gp),intent(in) :: vol
      integer,dimension(nscalprod_recv),intent(in) :: scalprod_lookup
      real(gp),intent(out) :: Enl
      real(gp),dimension(6),intent(out) :: strten
      real(gp),dimension(3,nat),intent(inout) :: fsep
    
      ! Local variables
      type(ket) :: psi_it
      type(DFT_PSP_projector_iter) :: psp_it
      integer :: jj, iispin, jjspin, iorb, idir, iat
      integer :: iiorb, ind, ispin, jorb, i, jjorb, ii
      integer :: ithread, nthreads
      !$ integer, external :: omp_get_max_threads, omp_get_thread_num
      real(kind=8),dimension(6) :: sab, strten_loc
      real(wp) :: cdot_tmp
      real(gp),dimension(3) :: fxyz_orb_tmp, fab
      real(kind=8),dimension(:,:),allocatable :: fxyz_orb
      real(wp), dimension(:,:), allocatable :: cproj

      call f_routine(id='calculate_forces_kernel')

      Enl = 0._gp
      call f_zero(strten) 
    
      if (ntmp == 0) return

      !allocate the temporary array
      fxyz_orb = f_malloc0((/1.to.3,isat+1.to.isat+ntmp/),id='fxyz_orb')
      ithread = 0
      nthreads = 1
      !$ nthreads = omp_get_max_threads()
      cproj = f_malloc([scpr_dim, nthreads], id='cproj')

      !apply the projectors  k-point of the processor
      psi_it = orbital_basis_iterator(ob)
      loop_kpt: do while(ket_next_kpt(psi_it))
         strten_loc(:) = 0.d0

         ! Do the OMP loop over supfun_per_atom, as ntmp is typically rather small

         !$omp parallel default(none) &
         !$omp shared(denskern, ntmp, isat, supfun_per_atom, is_supfun_per_atom) &
         !$omp shared(scalprod_lookup, scpr_dim, scalprod_new, fxyz_orb, fxyz_orb_tmp, denskern_gathered) &
         !$omp shared(strten, strten_loc, vol, Enl, psi_it, ndir,calculate_strten, nlpsp, cproj) &
         !$omp private(ispin, iorb, ii, iiorb, jorb, jj, jjorb, ind, sab, fab) &
         !$omp private(i, idir, iispin, jjspin, cdot_tmp, ithread, psp_it)
         !$ ithread = omp_get_thread_num()
         spin_loop2: do ispin=1,denskern%nspin

            call DFT_PSP_projectors_iter_new(psp_it, nlpsp, istart = isat + 1)
            loop_proj: do while (DFT_PSP_projectors_iter_next(psp_it, istop = isat + ntmp))
               ! Do the reduction over this small array with length 3 instead of the large fxyz_orb, otherwise there
               psp_it%ncplx = 1
               ! is a problem with ifort14 and OpenMP
               !$omp master
               fxyz_orb_tmp(1:3) = 0.d0
               !$omp end master
               !$omp barrier
               !$omp do reduction(+:fxyz_orb_tmp,strten_loc,Enl)
               do iorb=1,supfun_per_atom(psp_it%iregion)
                  ii = is_supfun_per_atom(psp_it%iregion) - is_supfun_per_atom(isat+1) + iorb
                  iiorb = scalprod_lookup(ii)
                  iispin = (iiorb-1)/denskern%nfvctr + 1
                  if (iispin/=ispin) cycle
                  !  if (ispin==2) then
                  !      ! spin shift
                  !      iiorb = iiorb + denskern%nfvctr
                  !  end if
                  do jorb=1,supfun_per_atom(psp_it%iregion)
                     jj = is_supfun_per_atom(psp_it%iregion) - is_supfun_per_atom(isat+1) + jorb
                     jjorb = scalprod_lookup(jj)
                     jjspin = (jjorb-1)/denskern%nfvctr + 1
                     if (jjspin/=ispin) cycle
                     !     if (ispin==2) then
                     !         !spin shift
                     !         jjorb = jjorb + denskern%nfvctr
                     !     end if
                     ind = matrixindex_in_compressed(denskern, jjorb, iiorb)
                     if (ind==0) cycle
                     if (denskern_gathered(ind)==0.d0) cycle
  
                     cdot_tmp = denskern_gathered(ind) * DFT_PSP_projectors_iter_dot( &
                          psp_it, psi_it, scalprod_new(1,0,jj), scalprod_new(1,-1,ii), work_thread=cproj(1,ithread+1))
                     Enl = Enl + cdot_tmp

                     ! Enl = Enl + denskern_gathered(ind) * DFT_PSP_projectors_iter_dot( &
                     !      psp_it, psi_it, scalprod_new(1,0,jj), scalprod_new(1,-1,ii))

                     do idir = 1, 3
                        fab(idir) = 2.0_gp * denskern_gathered(ind) * &
                             DFT_PSP_projectors_iter_dot(psp_it, psi_it, &
                             scalprod_new(1,idir,jj), scalprod_new(1,-1,ii), work_thread=cproj(1,ithread+1))
                     end do
                     fxyz_orb_tmp = fxyz_orb_tmp + fab

                     if (calculate_strten) then
                        do idir = 4, ndir
                           sab(idir-3) = 2.0_gp * denskern_gathered(ind) * &
                                DFT_PSP_projectors_iter_dot(psp_it, psi_it, &
                                scalprod_new(1,idir,jj), scalprod_new(1,-1,ii), work_thread=cproj(1,ithread+1))
                        end do
                        strten_loc(1)=strten_loc(1)+sab(1)/vol 
                        strten_loc(2)=strten_loc(2)+sab(2)/vol 
                        strten_loc(3)=strten_loc(3)+sab(3)/vol 
                        strten_loc(4)=strten_loc(4)+sab(5)/vol
                        strten_loc(5)=strten_loc(5)+sab(6)/vol
                        strten_loc(6)=strten_loc(6)+sab(4)/vol
                     end if
                  end do
               end do
               !$omp end do
               !$omp barrier !redundant?
               !$omp master
               fxyz_orb(1:3,psp_it%iregion) = fxyz_orb(1:3,psp_it%iregion) + fxyz_orb_tmp(1:3)
               !$omp end master
            end do loop_proj
         end do spin_loop2
         !$omp end parallel
         do iat=isat+1,isat+ntmp
            fsep(1,iat)=fsep(1,iat)+fxyz_orb(1,iat)
            fsep(2,iat)=fsep(2,iat)+fxyz_orb(2,iat)
            fsep(3,iat)=fsep(3,iat)+fxyz_orb(3,iat)
         end do
         if (calculate_strten) strten(:) = strten(:) + strten_loc(:)
      end do loop_kpt

      call f_free(fxyz_orb)
      call f_free(cproj)
    
      if (calculate_strten) then
         !Adding Enl to the diagonal components of strten after loop over kpts is finished...
         do i=1,3
            strten(i)=strten(i)+Enl/vol
         end do
      end if    
    
      call f_release_routine()
    
    end subroutine calculate_forces_kernel


    subroutine local_hamiltonian_stress_linear(iproc, nproc, orbs, lzd, hx, hy, hz, npsidim, &
         psi, &!psit_c, psit_f, &
         collcom, msmat, maux, mmat, lsmat, lmat, tens)
      use module_precisions
      use module_bigdft_profiling
      use module_bigdft_mpi
      use module_types
      !use module_xc
      use sparsematrix_base, only: sparse_matrix, matrices
      !use sparsematrix, only: trace_sparse
      use sparsematrix, only: trace_AB
      use communications_base, only: TRANSPOSE_FULL
      use communications, only: transpose_localized
      use transposed_operations, only: calculate_overlap_transposed
      use locregs
      use locreg_operations
      use module_bigdft_arrays
      use chess_utils
      implicit none
      integer,intent(in) :: iproc, nproc
      type(orbitals_data), intent(in) :: orbs
      type(local_zone_descriptors), intent(in) :: lzd
      type(comms_linear),intent(in) :: collcom
      type(sparse_matrix),intent(in) :: lsmat
      type(sparse_matrix),intent(in) :: msmat
      type(linmat_auxiliary),intent(in) :: maux
      type(matrices),intent(inout) :: mmat, lmat
      real(gp), intent(in) :: hx,hy,hz
      integer,intent(in) :: npsidim
      real(wp), dimension(npsidim), intent(in) :: psi
      !real(kind=8),dimension(collcom%ndimind_c),intent(inout) :: psit_c
      !real(kind=8),dimension(7*collcom%ndimind_f),intent(inout) :: psit_f
      real(gp), intent(inout) :: tens(6)
      !local variables
      character(len=*), parameter :: subname='local_hamiltonian_stress'
      integer :: iorb, iiorb, ilr, ist, idir, ispin
      !real(wp) :: kinstr(6)
      real(gp) :: tt
      type(workarr_locham) :: w
      real(kind=8),dimension(:,:),allocatable :: hpsit_c, hpsit_f, hpsi
      real(kind=8),dimension(:),allocatable :: psit_c, psit_f
    
      call f_routine(id='local_hamiltonian_stress')
    
      !@ NEW ####################################################
    
      hpsi = f_malloc((/npsidim,3/),id='hpsi')
    
      call initialize_work_arrays_locham(lzd%nlr, lzd%llr, w)
      ist = 1
      do iorb=1,orbs%norbp
         iiorb = orbs%isorb + iorb
         ilr = orbs%inwhichlocreg(iiorb)
    
         !!psir = f_malloc0((/lzd%llr(ilr)%d%n1i*lzd%llr(ilr)%d%n2i*lzd%llr(ilr)%d%n3i,orbs%nspinor/),id='psir')
         call reset_work_arrays_locham(w, Lzd%Llr(ilr), orbs%nspinor)

         call psi_to_tpsi_dir(lzd%llr(ilr), psi(ist), w, &
              hpsi(ist, 1), hpsi(ist, 2), hpsi(ist, 3))
              
         ist = ist + array_dim(lzd%llr(ilr))
      end do
      call deallocate_work_arrays_locham(w)
    
      psit_c = f_malloc(collcom%ndimind_c,id='psit_c')
      psit_f = f_malloc(7*collcom%ndimind_f,id='psit_f')
      call transpose_localized(iproc, nproc, npsidim, orbs, collcom, TRANSPOSE_FULL, &
           psi, psit_c, psit_f, lzd)
      hpsit_c = f_malloc((/collcom%ndimind_c,3/),id='hpsit_c')
      hpsit_f = f_malloc((/7*collcom%ndimind_f,3/),id='hpsit_f')
      do idir=1,3
         call transpose_localized(iproc, nproc, npsidim, orbs, collcom, TRANSPOSE_FULL, &
              hpsi(1,idir), hpsit_c, hpsit_f, lzd)
         call calculate_overlap_transposed(iproc, nproc, orbs, collcom, &
              psit_c, hpsit_c, psit_f, hpsit_f, msmat, maux, mmat)
         do ispin=1,lsmat%nspin
            !tt = trace_sparse(iproc, nproc, msmat, lsmat, mmat%matrix_compr, lmat%matrix_compr, 1)
            tt = trace_AB(iproc, nproc, bigdft_mpi%mpi_comm, msmat, lsmat, mmat, lmat, ispin)
            !tens(idir) = tens(idir) + -8.0_gp/(hx*hy*hz)/real(lzd%llr(ilr)%d%n1i*lzd%llr(ilr)%d%n2i*lzd%llr(ilr)%d%n3i,gp)*tt
            tens(idir) = tens(idir) - 2.0_gp*8.0_gp/(hx*hy*hz)/real(lzd%glr%mesh%ndim,gp)*tt
         end do
         tens(idir) = tens(idir)/real(nproc,kind=8) !divide by nproc since an allreduce will follow
      end do
    
      call f_free(hpsit_c)
      call f_free(hpsit_f)
      call f_free(psit_c)
      call f_free(psit_f)
      call f_free(hpsi)
    
      !@ END NEW ################################################
    
    !!!initialise the work arrays
      !!call initialize_work_arrays_locham(1,lr,orbs%nspinor,.true.,wrk_lh)  
    
      !!tens=0.d0
    
    !!!components of the potential
      !!npot=orbs%nspinor
      !!if (orbs%nspinor == 2) npot=1
    
      !!hpsi = f_malloc((/ array_dim(lr) , orbs%nspinor*orbs%norbp /),id='hpsi')
      !!hpsi=0.0_wp
    !!! Wavefunction in real space
      !!psir = f_malloc0((/ lr%d%n1i*lr%d%n2i*lr%d%n3i, orbs%nspinor /),id='psir')
    !!!call to_zero(lr%d%n1i*lr%d%n2i*lr%d%n3i*orbs%nspinor,psir)
    
    
    
      !!ekin_sum=0.0_gp
      !!epot_sum=0.0_gp
    
      !!etest=0.0_gp
    
    
      !!do iorb=1,orbs%norbp
      !!   kinstr=0._wp
      !!   oidx=(iorb-1)*orbs%nspinor+1
    
      !!   call daub_to_isf_locham(orbs%nspinor,lr,wrk_lh,psi(1,oidx),psir)
    
      !!   kx=orbs%kpts(1,orbs%iokpt(iorb))
      !!   ky=orbs%kpts(2,orbs%iokpt(iorb))
      !!   kz=orbs%kpts(3,orbs%iokpt(iorb))
    
      !!   call isf_to_daub_kinetic(hx,hy,hz,kx,ky,kz,orbs%nspinor,lr,wrk_lh,&
      !!        psir,hpsi(1,oidx),ekin,kinstr)
    
      !!   kinstr = -kinstr*8.0_gp/(hx*hy*hz)/real(lr%d%n1i*lr%d%n2i*lr%d%n3i,gp)
      !!   tens=tens+kinstr*2.0_gp*&
      !!   orbs%kwgts(orbs%iokpt(iorb))*orbs%occup(iorb+orbs%isorb)
    
      !!end do !loop over orbitals: finished
    
    !!!deallocations of work arrays
      !!call f_free(psir)
    
      !!call f_free(hpsi)
    
      !!call deallocate_work_arrays_locham(wrk_lh)
    
    
      call f_release_routine()
    
    END SUBROUTINE local_hamiltonian_stress_linear

end module forces_linear

!> Find the starting and ending orbital for kpoint ikpt, and the corresponding nspinor
subroutine orbs_in_kpt(ikpt,orbs,isorb,ieorb,nspinor)
  use module_types
  implicit none
  integer, intent(in) :: ikpt
  type(orbitals_data), intent(in) :: orbs
  integer, intent(out) :: isorb,ieorb,nspinor
  !local variables
  integer :: iorb

  !disable starting and ending points for the case no orbitals on a given processor
  if (orbs%norbp == 0) then
     isorb=1
     ieorb=0
  end if

  !find starting orbital
  isorb=1 !default if orbs%norbp==0
  do iorb=1,orbs%norbp
     if (orbs%iokpt(iorb)==ikpt) then
        isorb=iorb
        exit
     end if
  end do

  !find ending orbital
  ieorb=0 !default if orbs%norbp==0
  do iorb=orbs%norbp,1,-1
     if (orbs%iokpt(iorb)==ikpt) then
        ieorb=iorb
        exit
     end if
  end do

  !nspinor for this k-point
  nspinor=orbs%nspinor

END SUBROUTINE orbs_in_kpt
