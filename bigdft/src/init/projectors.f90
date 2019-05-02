!> @file
!!  Routines to handle projectors
!! @author
!!    Copyright (C) 2010-2015 BigDFT group 
!!    This file is distributed under the terms of the
!!    GNU General Public License, see ~/COPYING file
!!    or http://www.gnu.org/copyleft/gpl.txt .
!!    For the list of contributors, see ~/AUTHORS 

subroutine get_projector_coeffs(ncplx_g,l,i,idir,nterm_max,factor,expo,&
     nterms,lxyz,sigma_and_expo,factors)
  use module_defs, only: gp
  use dictionaries
  implicit none
  integer, intent(in) :: ncplx_g,nterm_max
  integer, intent(in) :: l,i
  integer, intent(in) :: idir
  real(gp), dimension(ncplx_g), intent(in) :: factor,expo
  integer, dimension(2*l-1), intent(out) :: nterms
  integer, dimension(nterm_max,3,2*l-1), intent(out) :: lxyz
  real(gp), dimension(ncplx_g) :: sigma_and_expo
  real(gp), dimension(ncplx_g,nterm_max,2*l-1), intent(out) :: factors
  !local variables
  integer :: m,idir2,iterm,j,nterm
  real(gp) :: fpi,fgamma
  integer, dimension(3) :: nterm_arr
  integer, dimension(nterm_max) :: lx,ly,lz
  integer, dimension(3,nterm_max,3) :: lxyz_arr
  real(gp), dimension(nterm_max,3) :: fac_arr

  if (f_err_raise(ncplx_g == 1, 'deprecated call to get_projector_coeffs', &
       & err_name='BIGDFT_RUNTIME_ERROR')) return
  
  !this value can also be inserted as a parameter
  if (ncplx_g == 1) then
     !fpi=pi^-1/4 pi^-1/2, pi^-1/4 comes from sqrt(gamma(x)) and pi^-1/2 from Ylm.
     !fpi=(4.0_gp*atan(1.0_gp))**(-.75_gp)
     fpi=0.42377720812375763_gp
     ! expo is real and given as alpha, need to convert it back as coefficient.
     sigma_and_expo(1) = 1._gp / sqrt(2._gp * expo(1))
     fgamma=sqrt(2.0_gp)*fpi/(sqrt(sigma_and_expo(1))**(2*(l-1)+4*i-1))
  else
     fgamma=0.0_gp
     fpi=0.56418958354775628_gp ! pi^-1/2
     select case(l)
     case(1) 
        fgamma= 0.70710678118654757_gp !1.0/sqrt(2.0)
        !1/sqrt(2.0)*fac_arr(1)=1/sqrt(2.0)* [1/sqrt(2.0)]=1/2
        !1/2*fpi=1/2* [1/sqrt(pi)]=1/2 1/sqrt(pi) Factor for Y_00
     case(2)
        fgamma= 0.8660254037844386_gp !sqrt(3)/2.0
     case(3)
        fgamma= 1.3693063937629153_gp  !sqrt(3*5)/(2.0*sqrt(2))
     case(4)
        fgamma= 2.5617376914898995_gp  !sqrt(7*5*3)/(4.0) 
     end select
     fgamma = fgamma * fpi
     sigma_and_expo(1) = 1._gp / sqrt(2._gp * expo(1))
     sigma_and_expo(2) = expo(2)
  end if
  !start of the projectors expansion routine
  do m=1,2*l-1

     if (idir==0) then !normal projector calculation case
        idir2=1
        call calc_coeff_proj(l,i,m,nterm_max,nterm,lx,ly,lz,fac_arr)

        do iterm=1,nterm
           lxyz(iterm,1,m)=lx(iterm)
           lxyz(iterm,2,m)=ly(iterm)
           lxyz(iterm,3,m)=lz(iterm)
           factors(:,iterm,m)=factor(:)*fgamma*fac_arr(iterm,idir2)
        end do
     else !calculation of projector derivative
        idir2=mod(idir-1,3)+1
        call calc_coeff_derproj(l,i,m,nterm_max,sigma_and_expo(1),nterm_arr,lxyz_arr,fac_arr)
        nterm=nterm_arr(idir2)

        do iterm=1,nterm
           factors(:,iterm,m)=factor(:)*fgamma*fac_arr(iterm,idir2)
!!$           lx(iterm)=lxyz_arr(1,iterm,idir2)
!!$           ly(iterm)=lxyz_arr(2,iterm,idir2)
!!$           lz(iterm)=lxyz_arr(3,iterm,idir2)        
           do j=1,3
              lxyz(iterm,j,m)=lxyz_arr(j,iterm,idir2)
           end do
           !seq : 11 22 33 12 23 13
           select case(idir)
           case(4,9)
              lxyz(iterm,1,m)=lxyz(iterm,1,m)+1
           case(5,7)
              lxyz(iterm,2,m)=lxyz(iterm,2,m)+1
           case(6,8)
              lxyz(iterm,3,m)=lxyz(iterm,3,m)+1
           end select
!!$           select case(idir)
!!$           case(4,9)
!!$              lx(iterm)=lx(iterm)+1
!!$           case(5,7)
!!$              ly(iterm)=ly(iterm)+1
!!$           case(6,8)
!!$              lz(iterm)=lz(iterm)+1
!!$           end select

        end do
     end if
     nterms(m)=nterm
  end do


end subroutine get_projector_coeffs

!> Returns the compressed form of a Gaussian projector 
!! @f$ x^lx * y^ly * z^lz * exp (-1/(2*gau_a^2) *((x-rx)^2 + (y-ry)^2 + (z-rz)^2 )) @f$
!! in the array proj.
subroutine crtproj(geocode,nterm,ns1,ns2,ns3,n1,n2,n3, & 
     hx,hy,hz,kx,ky,kz,ncplx_g,ncplx_k,&
     gau_a,fac_arr,rx,ry,rz,lx,ly,lz, & 
     mvctr_c,mvctr_f,mseg_c,mseg_f,keyv_p,keyg_p,proj,wpr,gau_cut)
  use module_base, fake_one=>one
  use module_types
  !use psp_projectors_base, only: workarrays_projectors, NCPLX_MAX
  use locreg_operations, only: workarrays_projectors,NCPLX_MAX
  use at_domain, only: bc_periodic_dims,geocode_to_bc
  !use gaussians
  implicit none
  character(len=1), intent(in) :: geocode !< @copydoc poisson_solver::doc::geocode
  integer, intent(in) :: nterm,mvctr_c,mvctr_f,mseg_c,mseg_f
  integer, intent(in) :: ncplx_g,ncplx_k,ns1,ns2,ns3,n1,n2,n3
  real(gp), intent(in) :: hx,hy,hz,rx,ry,rz,kx,ky,kz
  real(gp), intent(in) :: gau_cut
  integer, dimension(nterm), intent(in) :: lx,ly,lz
  real(gp), dimension(ncplx_g,nterm), intent(in) :: fac_arr
  real(gp), dimension(ncplx_g),intent(in):: gau_a
  integer, dimension(mseg_c+mseg_f), intent(in) :: keyv_p
  integer, dimension(2,mseg_c+mseg_f), intent(in) :: keyg_p
  type(workarrays_projectors),intent(inout) :: wpr
  real(wp), dimension((mvctr_c+7*mvctr_f)*ncplx_k), intent(out) :: proj
  !Local variables
  character(len=*), parameter :: subname='crtproj'
  logical :: perx,pery,perz !variables controlling the periodicity in x,y,z
  integer :: iterm,n_gau,ml1,ml2,ml3,mu1,mu2,mu3,i1,i2,i3
  integer :: ncplx_w,n1p1,np,i0jj
  integer :: j1,i0,j0,jj,ii,i,iseg,ind_f,ind_c
  integer :: mvctr1, mvctr2, mvctr_cf, mvctr_cf2, iskip
  logical, dimension(3) :: peri
  !integer :: counter !test
  !real(wp) :: re_cmplx_prod,im_cmplx_prod
  real(gp), dimension(ncplx_g) :: factor, one
  !real(gp) :: err_norm
  !real(wp), allocatable, dimension(:,:,:) :: work
  real(wp) :: wprojyz, wprojyz11, wprojyz12, wprojyz21, wprojyz22
  !Variables for OpenMP
  !!$ integer :: ithread,nthread,ichunk
  !!$ integer :: omp_get_thread_num,omp_get_num_threads

!!  integer :: ncount0,ncount_rate,ncount_max,ncount1,ncount2


  !call initialize_real_space_conversion() !initialize the work arrays needed to integrate with isf

  call f_routine(id='crtproj')

  ! rename region boundaries
  n1p1=n1+1
  np=n1p1*(n2+1)
  mvctr_cf=mvctr_c+7*mvctr_f
  mvctr_cf2=2*mvctr_c+7*mvctr_f

  !wproj is complex for PAW and kpoints.
  ncplx_w=max(ncplx_g,ncplx_k,1)

  ! The workarrays wpr%wprojx, wpr%wprojy, wpr%wprojz are allocated with the
  ! first dimension equala to NCPLX_MAX (which is 2). However the routine gauss_to_daub_k always
  ! assumes the correct value for ncplx_w and thus fills the arrays
  ! contiguously. Therefore in the non-complex case one has to fill the holes in
  ! thw workarrays.
  if (ncplx_w==NCPLX_MAX) then
      iskip = 1
  else
      iskip = 2
  end if

  ! Check the dimensions
  if (size(wpr%wprojx,2)<n1) call f_err_throw('workarray wpr%wprojx too small',err_name='BIGDFT_RUNTIME_ERROR')
  if (size(wpr%wprojy,2)<n2) call f_err_throw('workarray wpr%wprojy too small',err_name='BIGDFT_RUNTIME_ERROR')
  if (size(wpr%wprojz,2)<n3) call f_err_throw('workarray wpr%wprojz too small',err_name='BIGDFT_RUNTIME_ERROR')

  !if(ncplx_wproj==2 .or. nterm>1) proj=0.d0 !initialize to zero in this cases

!  allocate(work(0:nw,2,2+ndebug),stat=i_stat)  !always use complex value
!  call memocc(i_stat,work,'work',subname)

  !check that the number of elements of the projector is coherent
  mvctr1=0
  do iseg=1,mseg_c
     mvctr1=mvctr1+keyg_p(2,iseg)-keyg_p(1,iseg)+1
  end do
  mvctr2=0
  do iseg=mseg_c+1,mseg_c+mseg_f
     mvctr2=mvctr2+keyg_p(2,iseg)-keyg_p(1,iseg)+1
  end do
  
  if (mvctr1 /=  mvctr_c) then
     write(*,'(1x,a,i0,1x,i0)')' ERROR (crtproj 1): mvctr /= mvctr_c ',mvctr1,mvctr_c
     stop
  end if

  if (mvctr2 /= mvctr_f) then
     write(*,'(1x,a,i0,1x,i0)')' ERROR (crtproj 1): mvctr /= mvctr_f ',mvctr2,mvctr_f
     stop
  end if

  !REALLY SLOW ON VESTA, TEMPORARY CHANGE ONLY
  !!wprojx = f_malloc((/ 1.to.ncplx_w, 0.to.n1, 1.to.2, 1.to.nterm /),id='wprojx')
  !!wprojy = f_malloc((/ 1.to.ncplx_w, 0.to.n2, 1.to.2, 1.to.nterm /),id='wprojy')
  !!wprojz = f_malloc((/ 1.to.ncplx_w, 0.to.n3, 1.to.2, 1.to.nterm /),id='wprojz')

  !!if (size(wpr%wprojx)<size(wprojx)) stop 'size x'
  !!if (size(wpr%wprojy)<size(wprojy)) stop 'size y'
  !!if (size(wpr%wprojz)<size(wprojz)) stop 'size z'
  !!if (size(wpr%wprojx,1)/=size(wprojx,1)) stop 'ncplx not equal'
  !!if (size(wpr%wprojx,2)/=size(wprojx,2)) stop 'n1 not equal'
  !allocate(wprojx(1:ncplx_w,0:n1,1:2,1:nterm))
  !allocate(wprojy(1:ncplx_w,0:n2,1:2,1:nterm))
  !allocate(wprojz(1:ncplx_w,0:n3,1:2,1:nterm))

  !conditions for periodicity in the three directions
!!$  perx=(geocode /= 'F')
!!$  pery=(geocode == 'P')
!!$  perz=(geocode /= 'F')
  peri=bc_periodic_dims(geocode_to_bc(geocode))
  perx=peri(1)
  pery=peri(2)
  perz=peri(3)

  one = real(1, gp)
  if (ncplx_g == 2) one(2) = real(0, gp)

  ! make sure that the coefficients returned by CALL GAUSS_TO_DAUB are zero outside [ml:mr] 
  !n(c) err_norm=0.0_gp 

!!  call system_clock(ncount0,ncount_rate,ncount_max)

  ! OpenMP commented here as doesn't work on Vesta
  !!$omp parallel default(shared) private(iterm,work,ml1,mu1,ml2,mu2,ml3,mu3) &
  !!$omp private(ithread,ichunk,factor,n_gau)

  !!$omp critical
    !#work = f_malloc((/ 0.to.nw, 1.to.2, 1.to.2 /),id='work')
  !allocate(work(0:nw,1:2,1:2))
  !!$omp end critical

  !!wprojx=0.d0
  !!wpr%wprojx=0.d0

  !!$ ithread=omp_get_thread_num()
  !!$ nthread=omp_get_num_threads() 
  !!$ ichunk=0
  do iterm=1,nterm
     !!$ ichunk=ichunk+1
     !!$ if (mod(ichunk,nthread).eq.ithread) then
     factor(:)=fac_arr(:,iterm)
     n_gau=lx(iterm) 
     !!call gauss_to_daub_k(hx,kx*hx,ncplx_w,ncplx_g,ncplx_k,factor,rx,gau_a,n_gau,ns1,n1,ml1,mu1,&
     !!     wprojx(1,0,1,iterm),wpr%work,nw,perx,gau_cut) 
     call gauss_to_daub_k(hx,kx*hx,ncplx_w,ncplx_g,ncplx_k,factor,rx,gau_a,n_gau,ns1,n1,ml1,mu1,&
          wpr%wproj(1),wpr%work,size(wpr%work, 1),perx,gau_cut) 
     !!$ endif
     call vcopy(ncplx_w*(n1+1), wpr%wproj(1), 1, wpr%wprojx(1,0,1,iterm), iskip)
     call vcopy(ncplx_w*(n1+1), wpr%wproj(ncplx_w*(n1+1)+1), 1, wpr%wprojx(1,0,2,iterm), iskip)

     !!$ ichunk=ichunk+1
     !!$ if (mod(ichunk,nthread).eq.ithread) then
     n_gau=ly(iterm) 
     call gauss_to_daub_k(hy,ky*hy,ncplx_w,ncplx_g,ncplx_k,one,ry,gau_a,n_gau,ns2,n2,ml2,mu2,&
          wpr%wproj(1),wpr%work,size(wpr%work, 1),pery,gau_cut) 
     !!$ endif
     call vcopy(ncplx_w*(n2+1), wpr%wproj(1), 1, wpr%wprojy(1,0,1,iterm), iskip)
     call vcopy(ncplx_w*(n2+1), wpr%wproj(ncplx_w*(n2+1)+1), 1, wpr%wprojy(1,0,2,iterm), iskip)

     !!$ ichunk=ichunk+1
     !!$ if (mod(ichunk,nthread).eq.ithread) then
     n_gau=lz(iterm) 
     call gauss_to_daub_k(hz,kz*hz,ncplx_w,ncplx_g,ncplx_k,one,rz,gau_a,n_gau,ns3,n3,ml3,mu3,&
          wpr%wproj(1),wpr%work,size(wpr%work, 1),perz,gau_cut)
     !!$ endif
     call vcopy(ncplx_w*(n3+1), wpr%wproj(1), 1, wpr%wprojz(1,0,1,iterm), iskip)
     call vcopy(ncplx_w*(n3+1), wpr%wproj(ncplx_w*(n3+1)+1), 1, wpr%wprojz(1,0,2,iterm), iskip)
  end do

  !!$omp critical
    !#call f_free(work) 
  !deallocate(work)
  !!$omp end critical
  !!$omp end parallel

  !write(10000+bigdft_mpi%iproc*10,*) wpr%wprojx
  !!write(10000+bigdft_mpi%iproc*10+1,*) wprojx

!wprojx=wpr%wprojx
!wprojy=wpr%wprojy
!wprojz=wpr%wprojz

  !the filling of the projector should be different if ncplx==1 or 2
  !split such as to avoid intensive call to if statements
!!  call system_clock(ncount1,ncount_rate,ncount_max)
!!  write(20,*) 'TIMING1:', dble(ncount1-ncount0)/dble(ncount_rate)

  if (ncplx_w==1) then
     !$omp parallel default(private) shared(mseg_c,keyv_p,keyg_p,n3,n2) &
     !$omp shared(n1,proj,wpr,mvctr_c) &
     !$omp shared(mvctr_f,mseg_f,nterm,n1p1,np)
     ! coarse part
     !$omp do 
     do iseg=1,mseg_c
        jj=keyv_p(iseg)
        j0=keyg_p(1,iseg)
        j1=keyg_p(2,iseg)
        ii=j0-1
        i3=ii/np
        ii=ii-i3*np
        i2=ii/n1p1
        i0=ii-i2*n1p1
        i1=i0+j1-j0
        i0jj=jj-i0
        wprojyz=wpr%wprojy(1,i2,1,1)*wpr%wprojz(1,i3,1,1)
        do i=i0,i1
           ind_c=i+i0jj
           proj(ind_c)=&
                wpr%wprojx(1,i,1,1)*wprojyz
  !!write(20000+bigdft_mpi%iproc*10,*) wpr%wprojx(1,i,1,1)
  !!write(20000+bigdft_mpi%iproc*10+1,*) wpr%wpr%wprojx(1,i,1,1)
        enddo
     enddo
     !$omp enddo

     ! First term: fine projector components
     ! fine part (beware of the behaviour with loop of zero size!)
     !$omp do
     do iseg=mseg_c+1,mseg_c+mseg_f
        jj=keyv_p(iseg)
        j0=keyg_p(1,iseg)
        j1=keyg_p(2,iseg)
        ii=j0-1
        i3=ii/(np)
        ii=ii-i3*np
        i2=ii/n1p1
        i0=ii-i2*n1p1
        i1=i0+j1-j0
        i0jj=7*(jj-i0-1)+mvctr_c
        wprojyz11=wpr%wprojy(1,i2,1,1)*wpr%wprojz(1,i3,1,1)
        wprojyz21=wpr%wprojy(1,i2,2,1)*wpr%wprojz(1,i3,1,1)
        wprojyz12=wpr%wprojy(1,i2,1,1)*wpr%wprojz(1,i3,2,1)
        wprojyz22=wpr%wprojy(1,i2,2,1)*wpr%wprojz(1,i3,2,1)
        do i=i0,i1
           ind_f=7*i+i0jj
           proj(ind_f+1)=wpr%wprojx(1,i,2,1)*wprojyz11
           proj(ind_f+2)=wpr%wprojx(1,i,1,1)*wprojyz21
           proj(ind_f+3)=wpr%wprojx(1,i,2,1)*wprojyz21
           proj(ind_f+4)=wpr%wprojx(1,i,1,1)*wprojyz12
           proj(ind_f+5)=wpr%wprojx(1,i,2,1)*wprojyz12
           proj(ind_f+6)=wpr%wprojx(1,i,1,1)*wprojyz22
           proj(ind_f+7)=wpr%wprojx(1,i,2,1)*wprojyz22
  !!write(30000+bigdft_mpi%iproc*10,*) wpr%wprojx(1,i,2,1)
  !!write(30000+bigdft_mpi%iproc*10+1,*) wpr%wpr%wprojx(1,i,2,1)
        enddo
     enddo
     !$omp enddo

     if (nterm >= 2) then
        ! Other terms: coarse projector components
        ! coarse part
        !$omp do 
        do iseg=1,mseg_c
           jj=keyv_p(iseg)
           j0=keyg_p(1,iseg)
           j1=keyg_p(2,iseg)
           ii=j0-1
           i3=ii/(np)
           ii=ii-i3*np
           i2=ii/n1p1
           i0=ii-i2*n1p1
           i1=i0+j1-j0
           i0jj=jj-i0
           do i=i0,i1
              ind_c=i+i0jj
              do iterm=2,nterm
                 proj(ind_c)=proj(ind_c)+&
                      wpr%wprojx(1,i,1,iterm)*wpr%wprojy(1,i2,1,iterm)*wpr%wprojz(1,i3,1,iterm)
  !!write(40000+bigdft_mpi%iproc*10,*) wpr%wprojx(1,i,1,iterm)
  !!write(40000+bigdft_mpi%iproc*10+1,*) wpr%wpr%wprojx(1,i,1,iterm)
              end do
           end do
        end do
        !$omp enddo

        ! Other terms: fine projector components
        !$omp do
        do iseg=mseg_c+1,mseg_c+mseg_f
           jj=keyv_p(iseg)
           j0=keyg_p(1,iseg)
           j1=keyg_p(2,iseg)
           ii=j0-1
           i3=ii/(np)
           ii=ii-i3*np
           i2=ii/n1p1
           i0=ii-i2*n1p1
           i1=i0+j1-j0
           i0jj=7*(jj-i0-1)+mvctr_c
           do i=i0,i1
              ind_f=7*i+i0jj
              do iterm=2,nterm
                 proj(ind_f+1)=proj(ind_f+1)+&
                      wpr%wprojx(1,i,2,iterm)*wpr%wprojy(1,i2,1,iterm)*wpr%wprojz(1,i3,1,iterm)
                 proj(ind_f+2)=proj(ind_f+2)+&
                      wpr%wprojx(1,i,1,iterm)*wpr%wprojy(1,i2,2,iterm)*wpr%wprojz(1,i3,1,iterm)
                 proj(ind_f+3)=proj(ind_f+3)+&
                      wpr%wprojx(1,i,2,iterm)*wpr%wprojy(1,i2,2,iterm)*wpr%wprojz(1,i3,1,iterm)
                 proj(ind_f+4)=proj(ind_f+4)+&
                      wpr%wprojx(1,i,1,iterm)*wpr%wprojy(1,i2,1,iterm)*wpr%wprojz(1,i3,2,iterm)
                 proj(ind_f+5)=proj(ind_f+5)+&
                      wpr%wprojx(1,i,2,iterm)*wpr%wprojy(1,i2,1,iterm)*wpr%wprojz(1,i3,2,iterm)
                 proj(ind_f+6)=proj(ind_f+6)+&
                      wpr%wprojx(1,i,1,iterm)*wpr%wprojy(1,i2,2,iterm)*wpr%wprojz(1,i3,2,iterm)
                 proj(ind_f+7)=proj(ind_f+7)+&
                      wpr%wprojx(1,i,2,iterm)*wpr%wprojy(1,i2,2,iterm)*wpr%wprojz(1,i3,2,iterm)
  !!write(50000+bigdft_mpi%iproc*10,*) wpr%wprojx(1,i,2,iterm)
  !!write(50000+bigdft_mpi%iproc*10+1,*) wpr%wpr%wprojx(1,i,2,iterm)
                 !! proj_f(1,i-i0+jj)=proj_f(1,i-i0+jj)+&
                 !!      wpr%wprojx(i,2,iterm)*wpr%wprojy(i2,1,iterm)*wpr%wprojz(i3,1,iterm)
                 !! proj_f(2,i-i0+jj)=proj_f(2,i-i0+jj)+&
                 !!      wpr%wprojx(i,1,iterm)*wpr%wprojy(i2,2,iterm)*wpr%wprojz(i3,1,iterm)
                 !! proj_f(3,i-i0+jj)=proj_f(3,i-i0+jj)+&
                 !!      wpr%wprojx(i,2,iterm)*wpr%wprojy(i2,2,iterm)*wpr%wprojz(i3,1,iterm)
                 !! proj_f(4,i-i0+jj)=proj_f(4,i-i0+jj)+&
                 !!      wpr%wprojx(i,1,iterm)*wpr%wprojy(i2,1,iterm)*wpr%wprojz(i3,2,iterm)
                 !! proj_f(5,i-i0+jj)=proj_f(5,i-i0+jj)+&
                 !!      wpr%wprojx(i,2,iterm)*wpr%wprojy(i2,1,iterm)*wpr%wprojz(i3,2,iterm)
                 !! proj_f(6,i-i0+jj)=proj_f(6,i-i0+jj)+&
                 !!      wpr%wprojx(i,1,iterm)*wpr%wprojy(i2,2,iterm)*wpr%wprojz(i3,2,iterm)
                 !! proj_f(7,i-i0+jj)=proj_f(7,i-i0+jj)+&
                 !!      wpr%wprojx(i,2,iterm)*wpr%wprojy(i2,2,iterm)*wpr%wprojz(i3,2,iterm)
              end do
           end do
        end do
        !$omp enddo
     end if
     !$omp end parallel

  else if (ncplx_w==2) then
     !$omp parallel default(private) shared(mseg_c,keyv_p,keyg_p,n3,n2,ncplx_k) &
     !$omp shared(n1,proj,wpr,mvctr_c) &
     !$omp shared(nterm,mvctr_f,mseg_f,n1p1,np,mvctr_cf,mvctr_cf2)
     !part with real and imaginary part
     !modify the openMP statements such as to benefit from parallelisation
     !Here accumulate only the REAL part,
     !The imaginary part is done below

     ! coarse part
     !$omp do
     do iseg=1,mseg_c
        jj=keyv_p(iseg)
        j0=keyg_p(1,iseg)
        j1=keyg_p(2,iseg)
        ii=j0-1
        i3=ii/(np)
        ii=ii-i3*np
        i2=ii/n1p1
        i0=ii-i2*n1p1
        i1=i0+j1-j0
        i0jj=jj-i0
        do i=i0,i1
           ind_c=i+i0jj
           proj(ind_c)=&
                re_cmplx_prod(wpr%wprojx(1:2,i,1,1),wpr%wprojy(1:2,i2,1,1),wpr%wprojz(1:2,i3,1,1))
        enddo
     enddo
     !$omp end do

     ! First term: fine projector components
     ! fine part
     !$omp do 
     do iseg=mseg_c+1,mseg_c+mseg_f
        jj=keyv_p(iseg)
        j0=keyg_p(1,iseg)
        j1=keyg_p(2,iseg)
        ii=j0-1
        i3=ii/(np)
        ii=ii-i3*np
        i2=ii/n1p1
        i0=ii-i2*n1p1
        i1=i0+j1-j0
        i0jj=7*(jj-i0-1)+mvctr_c
        do i=i0,i1
           ind_f=7*i+i0jj
           proj(ind_f+1)=re_cmplx_prod(wpr%wprojx(1:2,i,2,1),wpr%wprojy(1:2,i2,1,1),wpr%wprojz(1:2,i3,1,1))
           proj(ind_f+2)=re_cmplx_prod(wpr%wprojx(1:2,i,1,1),wpr%wprojy(1:2,i2,2,1),wpr%wprojz(1:2,i3,1,1))
           proj(ind_f+3)=re_cmplx_prod(wpr%wprojx(1:2,i,2,1),wpr%wprojy(1:2,i2,2,1),wpr%wprojz(1:2,i3,1,1))
           proj(ind_f+4)=re_cmplx_prod(wpr%wprojx(1:2,i,1,1),wpr%wprojy(1:2,i2,1,1),wpr%wprojz(1:2,i3,2,1))
           proj(ind_f+5)=re_cmplx_prod(wpr%wprojx(1:2,i,2,1),wpr%wprojy(1:2,i2,1,1),wpr%wprojz(1:2,i3,2,1))
           proj(ind_f+6)=re_cmplx_prod(wpr%wprojx(1:2,i,1,1),wpr%wprojy(1:2,i2,2,1),wpr%wprojz(1:2,i3,2,1))
           proj(ind_f+7)=re_cmplx_prod(wpr%wprojx(1:2,i,2,1),wpr%wprojy(1:2,i2,2,1),wpr%wprojz(1:2,i3,2,1))
        enddo
     enddo
     !$omp end do

     if (nterm >= 2) then
        ! Other terms: coarse projector components
        ! coarse part
        !$omp do 
        do iseg=1,mseg_c
           jj=keyv_p(iseg)
           j0=keyg_p(1,iseg)
           j1=keyg_p(2,iseg)
           ii=j0-1
           i3=ii/(np)
           ii=ii-i3*np
           i2=ii/n1p1
           i0=ii-i2*n1p1
           i1=i0+j1-j0
           i0jj=jj-i0
           do i=i0,i1
              ind_c=i+i0jj
              do iterm=2,nterm
                 proj(ind_c)=proj(ind_c)+re_cmplx_prod(&
                      wpr%wprojx(1:2,i,1,iterm),wpr%wprojy(1:2,i2,1,iterm),wpr%wprojz(1:2,i3,1,iterm))
              end do
           end do
        end do
        !$omp enddo

        ! Other terms: fine projector components
        !$omp do 
        do iseg=mseg_c+1,mseg_c+mseg_f
           jj=keyv_p(iseg)
           j0=keyg_p(1,iseg)
           j1=keyg_p(2,iseg)
           ii=j0-1
           i3=ii/(np)
           ii=ii-i3*np
           i2=ii/n1p1
           i0=ii-i2*n1p1
           i1=i0+j1-j0
           i0jj=7*(jj-i0-1)+mvctr_c
           do i=i0,i1
              ind_f=7*i+i0jj
              do iterm=2,nterm
                 proj(ind_f+1)=proj(ind_f+1)+re_cmplx_prod(&
                      wpr%wprojx(1:2,i,2,iterm),wpr%wprojy(1:2,i2,1,iterm),wpr%wprojz(1:2,i3,1,iterm))
                 proj(ind_f+2)=proj(ind_f+2)+re_cmplx_prod(&
                      wpr%wprojx(1:2,i,1,iterm),wpr%wprojy(1:2,i2,2,iterm),wpr%wprojz(1:2,i3,1,iterm))
                 proj(ind_f+3)=proj(ind_f+3)+re_cmplx_prod(&
                      wpr%wprojx(1:2,i,2,iterm),wpr%wprojy(1:2,i2,2,iterm),wpr%wprojz(1:2,i3,1,iterm))
                 proj(ind_f+4)=proj(ind_f+4)+re_cmplx_prod(&
                      wpr%wprojx(1:2,i,1,iterm),wpr%wprojy(1:2,i2,1,iterm),wpr%wprojz(1:2,i3,2,iterm))
                 proj(ind_f+5)=proj(ind_f+5)+re_cmplx_prod(&
                      wpr%wprojx(1:2,i,2,iterm),wpr%wprojy(1:2,i2,1,iterm),wpr%wprojz(1:2,i3,2,iterm))
                 proj(ind_f+6)=proj(ind_f+6)+re_cmplx_prod(&
                      wpr%wprojx(1:2,i,1,iterm),wpr%wprojy(1:2,i2,2,iterm),wpr%wprojz(1:2,i3,2,iterm))
                 proj(ind_f+7)=proj(ind_f+7)+re_cmplx_prod(&
                      wpr%wprojx(1:2,i,2,iterm),wpr%wprojy(1:2,i2,2,iterm),wpr%wprojz(1:2,i3,2,iterm))
              end do
           end do
        end do
        !$omp enddo
     end if

     if(ncplx_k==2) then
        !now the imaginary part, only for complex projectors
        !when ncplx_g==2 and ncplx_k==1 the projectors are real.
        !so we skip this part.


     !$omp do 
     do iseg=1,mseg_c
        jj=keyv_p(iseg)
        j0=keyg_p(1,iseg)
        j1=keyg_p(2,iseg)
        ii=j0-1
        i3=ii/(np)
        ii=ii-i3*np
        i2=ii/n1p1
        i0=ii-i2*n1p1
        i1=i0+j1-j0
        i0jj=jj-i0+mvctr_cf
        do i=i0,i1
           ind_c=i+i0jj
           proj(ind_c)=&
                im_cmplx_prod(wpr%wprojx(1:2,i,1,1),wpr%wprojy(1:2,i2,1,1),wpr%wprojz(1:2,i3,1,1))
        enddo
     enddo
     !$omp enddo
  
     ! First term: fine projector components
     ! fine part
     !$omp do 
     do iseg=mseg_c+1,mseg_c+mseg_f
        jj=keyv_p(iseg)
        j0=keyg_p(1,iseg)
        j1=keyg_p(2,iseg)
        ii=j0-1
        i3=ii/(np)
        ii=ii-i3*np
        i2=ii/n1p1
        i0=ii-i2*n1p1
        i1=i0+j1-j0
        !correction for xlf compiler bug
        ind_f=mvctr_cf2+7*(jj-2)
        do i=i0,i1
           ind_f=ind_f+7
           !ind_f=mvctr_c+7*mvctr_f+mvctr_c+7*(i-i0+jj-1)
           proj(ind_f+1)=im_cmplx_prod(wpr%wprojx(1:2,i,2,1),wpr%wprojy(1:2,i2,1,1),wpr%wprojz(1:2,i3,1,1))
           proj(ind_f+2)=im_cmplx_prod(wpr%wprojx(1:2,i,1,1),wpr%wprojy(1:2,i2,2,1),wpr%wprojz(1:2,i3,1,1))
           proj(ind_f+3)=im_cmplx_prod(wpr%wprojx(1:2,i,2,1),wpr%wprojy(1:2,i2,2,1),wpr%wprojz(1:2,i3,1,1))
           proj(ind_f+4)=im_cmplx_prod(wpr%wprojx(1:2,i,1,1),wpr%wprojy(1:2,i2,1,1),wpr%wprojz(1:2,i3,2,1))
           proj(ind_f+5)=im_cmplx_prod(wpr%wprojx(1:2,i,2,1),wpr%wprojy(1:2,i2,1,1),wpr%wprojz(1:2,i3,2,1))
           proj(ind_f+6)=im_cmplx_prod(wpr%wprojx(1:2,i,1,1),wpr%wprojy(1:2,i2,2,1),wpr%wprojz(1:2,i3,2,1))
           proj(ind_f+7)=im_cmplx_prod(wpr%wprojx(1:2,i,2,1),wpr%wprojy(1:2,i2,2,1),wpr%wprojz(1:2,i3,2,1))
        enddo
     enddo
     !$omp enddo

     if (nterm >= 2) then
        ! Other terms: coarse projector components
        ! coarse part
        !$omp do
        do iseg=1,mseg_c
           jj=keyv_p(iseg)
           j0=keyg_p(1,iseg)
           j1=keyg_p(2,iseg)
           ii=j0-1
           i3=ii/(np)
           ii=ii-i3*np
           i2=ii/n1p1
           i0=ii-i2*n1p1
           i1=i0+j1-j0
           i0jj=jj-i0+mvctr_cf
           do i=i0,i1
              ind_c=i+i0jj
              do iterm=2,nterm
                 proj(ind_c)=proj(ind_c)+im_cmplx_prod(&
                      wpr%wprojx(1:2,i,1,iterm),wpr%wprojy(1:2,i2,1,iterm),wpr%wprojz(1:2,i3,1,iterm))
              end do
           end do
        end do
        !$omp enddo

        ! Other terms: fine projector components
        !$omp do
        do iseg=mseg_c+1,mseg_c+mseg_f
           jj=keyv_p(iseg)
           j0=keyg_p(1,iseg)
           j1=keyg_p(2,iseg)
           ii=j0-1
           i3=ii/(np)
           ii=ii-i3*np
           i2=ii/n1p1
           i0=ii-i2*n1p1
           i1=i0+j1-j0
           i0jj=7*(jj-i0-1)+mvctr_cf2
           do i=i0,i1
              ind_f=7*i+i0jj
              do iterm=2,nterm
                 proj(ind_f+1)=proj(ind_f+1)+im_cmplx_prod(&
                      wpr%wprojx(1:2,i,2,iterm),wpr%wprojy(1:2,i2,1,iterm),wpr%wprojz(1:2,i3,1,iterm))
                 proj(ind_f+2)=proj(ind_f+2)+im_cmplx_prod(&
                      wpr%wprojx(1:2,i,1,iterm),wpr%wprojy(1:2,i2,2,iterm),wpr%wprojz(1:2,i3,1,iterm))
                 proj(ind_f+3)=proj(ind_f+3)+im_cmplx_prod(&
                      wpr%wprojx(1:2,i,2,iterm),wpr%wprojy(1:2,i2,2,iterm),wpr%wprojz(1:2,i3,1,iterm))
                 proj(ind_f+4)=proj(ind_f+4)+im_cmplx_prod(&
                      wpr%wprojx(1:2,i,1,iterm),wpr%wprojy(1:2,i2,1,iterm),wpr%wprojz(1:2,i3,2,iterm))
                 proj(ind_f+5)=proj(ind_f+5)+im_cmplx_prod(&
                      wpr%wprojx(1:2,i,2,iterm),wpr%wprojy(1:2,i2,1,iterm),wpr%wprojz(1:2,i3,2,iterm))
                 proj(ind_f+6)=proj(ind_f+6)+im_cmplx_prod(&
                      wpr%wprojx(1:2,i,1,iterm),wpr%wprojy(1:2,i2,2,iterm),wpr%wprojz(1:2,i3,2,iterm))
                 proj(ind_f+7)=proj(ind_f+7)+im_cmplx_prod(&
                      wpr%wprojx(1:2,i,2,iterm),wpr%wprojy(1:2,i2,2,iterm),wpr%wprojz(1:2,i3,2,iterm))
              end do
           end do
        end do
        !$omp enddo
     end if  !nterm >= 2
     end if  !ncplx_k==2
     !$omp end parallel

  end if !ncplx_w==2
!!  call system_clock(ncount2,ncount_rate,ncount_max)
!!  write(20,*) 'TIMING2:', dble(ncount2-ncount1)/dble(ncount_rate)

  !!call f_free(wprojx)
  !!call f_free(wprojy)
  !!call f_free(wprojz)
  !deallocate(wprojx)
  !deallocate(wprojy)
  !deallocate(wprojz)

!  i_all=-product(shape(work))*kind(work)
!  deallocate(work,stat=i_stat)
!  call memocc(i_stat,i_all,'work',subname)
  !call finalize_real_space_conversion()

  call f_release_routine()

contains

  !> Real part of the complex product
  pure function re_cmplx_prod(a,b,c)
    use module_base, only: wp
    implicit none
    real(wp), dimension(2), intent(in) :: a,b,c
    real(wp) :: re_cmplx_prod

    re_cmplx_prod=a(1)*(b(1)*c(1)-b(2)*c(2)) &
         -a(2)*(b(1)*c(2)+b(2)*c(1))
         

  END FUNCTION re_cmplx_prod


  !>   Imaginary part of the complex product
  pure function im_cmplx_prod(a,b,c)
    use module_base, only: wp
    implicit none
    real(wp), dimension(2), intent(in) :: a,b,c
    real(wp) :: im_cmplx_prod

    im_cmplx_prod=a(2)*(b(1)*c(1)-b(2)*c(2)) &
         +a(1)*(b(2)*c(1)+b(1)*c(2))

  END FUNCTION im_cmplx_prod

END SUBROUTINE crtproj

subroutine calc_coeff_proj(l,i,m,nterm_max,nterm,lx,ly,lz,fac_arr)
  use module_base
  implicit none
  integer, intent(in) :: l,i,m,nterm_max
  integer, intent(out) :: nterm
  integer, dimension(nterm_max), intent(out) :: lx,ly,lz
  real(gp), dimension(nterm_max), intent(out) :: fac_arr

  if (l.eq.1 .and. i.eq.1 .and. m.eq.1) then
     nterm=1
     lx(1)=0 ; ly(1)=0 ; lz(1)=0
     fac_arr(1)=0.7071067811865475244008444_gp
  else if (l.eq.1 .and. i.eq.2 .and. m.eq.1) then
     nterm=3
     lx(1)=2 ; ly(1)=0 ; lz(1)=0
     lx(2)=0 ; ly(2)=2 ; lz(2)=0
     lx(3)=0 ; ly(3)=0 ; lz(3)=2
     fac_arr(1)=0.3651483716701107423046465_gp
     fac_arr(2)=0.3651483716701107423046465_gp
     fac_arr(3)=0.3651483716701107423046465_gp
  else if (l.eq.1 .and. i.eq.3 .and. m.eq.1) then
     nterm=6
     lx(1)=4 ; ly(1)=0 ; lz(1)=0
     lx(2)=2 ; ly(2)=2 ; lz(2)=0
     lx(3)=0 ; ly(3)=4 ; lz(3)=0
     lx(4)=2 ; ly(4)=0 ; lz(4)=2
     lx(5)=0 ; ly(5)=2 ; lz(5)=2
     lx(6)=0 ; ly(6)=0 ; lz(6)=4
     fac_arr(1)=0.09200874124564722903948358_gp
     fac_arr(2)=0.1840174824912944580789672_gp
     fac_arr(3)=0.09200874124564722903948358_gp
     fac_arr(4)=0.1840174824912944580789672_gp
     fac_arr(5)=0.1840174824912944580789672_gp
     fac_arr(6)=0.09200874124564722903948358_gp
  else if (l.eq.2 .and. i.eq.1 .and. m.eq.1) then
     nterm=1
     lx(1)=1 ; ly(1)=0 ; lz(1)=0
     fac_arr(1)=1.000000000000000000000000_gp
  else if (l.eq.2 .and. i.eq.1 .and. m.eq.2) then
     nterm=1
     lx(1)=0 ; ly(1)=1 ; lz(1)=0
     fac_arr(1)=1.000000000000000000000000_gp
  else if (l.eq.2 .and. i.eq.1 .and. m.eq.3) then
     nterm=1
     lx(1)=0 ; ly(1)=0 ; lz(1)=1
     fac_arr(1)=1.000000000000000000000000_gp
  else if (l.eq.2 .and. i.eq.2 .and. m.eq.1) then
     nterm=3
     lx(1)=3 ; ly(1)=0 ; lz(1)=0
     lx(2)=1 ; ly(2)=2 ; lz(2)=0
     lx(3)=1 ; ly(3)=0 ; lz(3)=2
     fac_arr(1)=0.3380617018914066310038473_gp
     fac_arr(2)=0.3380617018914066310038473_gp
     fac_arr(3)=0.3380617018914066310038473_gp
  else if (l.eq.2 .and. i.eq.2 .and. m.eq.2) then
     nterm=3
     lx(1)=2 ; ly(1)=1 ; lz(1)=0
     lx(2)=0 ; ly(2)=3 ; lz(2)=0
     lx(3)=0 ; ly(3)=1 ; lz(3)=2
     fac_arr(1)=0.3380617018914066310038473_gp
     fac_arr(2)=0.3380617018914066310038473_gp
     fac_arr(3)=0.3380617018914066310038473_gp
  else if (l.eq.2 .and. i.eq.2 .and. m.eq.3) then
     nterm=3
     lx(1)=2 ; ly(1)=0 ; lz(1)=1
     lx(2)=0 ; ly(2)=2 ; lz(2)=1
     lx(3)=0 ; ly(3)=0 ; lz(3)=3
     fac_arr(1)=0.3380617018914066310038473_gp
     fac_arr(2)=0.3380617018914066310038473_gp
     fac_arr(3)=0.3380617018914066310038473_gp
  else if (l.eq.2 .and. i.eq.3 .and. m.eq.1) then
     nterm=6
     lx(1)=5 ; ly(1)=0 ; lz(1)=0
     lx(2)=3 ; ly(2)=2 ; lz(2)=0
     lx(3)=1 ; ly(3)=4 ; lz(3)=0
     lx(4)=3 ; ly(4)=0 ; lz(4)=2
     lx(5)=1 ; ly(5)=2 ; lz(5)=2
     lx(6)=1 ; ly(6)=0 ; lz(6)=4
     fac_arr(1)=0.06795295885835007261827187_gp
     fac_arr(2)=0.1359059177167001452365437_gp
     fac_arr(3)=0.06795295885835007261827187_gp
     fac_arr(4)=0.1359059177167001452365437_gp
     fac_arr(5)=0.1359059177167001452365437_gp
     fac_arr(6)=0.06795295885835007261827187_gp
  else if (l.eq.2 .and. i.eq.3 .and. m.eq.2) then
     nterm=6
     lx(1)=4 ; ly(1)=1 ; lz(1)=0
     lx(2)=2 ; ly(2)=3 ; lz(2)=0
     lx(3)=0 ; ly(3)=5 ; lz(3)=0
     lx(4)=2 ; ly(4)=1 ; lz(4)=2
     lx(5)=0 ; ly(5)=3 ; lz(5)=2
     lx(6)=0 ; ly(6)=1 ; lz(6)=4
     fac_arr(1)=0.06795295885835007261827187_gp
     fac_arr(2)=0.1359059177167001452365437_gp
     fac_arr(3)=0.06795295885835007261827187_gp
     fac_arr(4)=0.1359059177167001452365437_gp
     fac_arr(5)=0.1359059177167001452365437_gp
     fac_arr(6)=0.06795295885835007261827187_gp
  else if (l.eq.2 .and. i.eq.3 .and. m.eq.3) then
     nterm=6
     lx(1)=4 ; ly(1)=0 ; lz(1)=1
     lx(2)=2 ; ly(2)=2 ; lz(2)=1
     lx(3)=0 ; ly(3)=4 ; lz(3)=1
     lx(4)=2 ; ly(4)=0 ; lz(4)=3
     lx(5)=0 ; ly(5)=2 ; lz(5)=3
     lx(6)=0 ; ly(6)=0 ; lz(6)=5
     fac_arr(1)=0.06795295885835007261827187_gp
     fac_arr(2)=0.1359059177167001452365437_gp
     fac_arr(3)=0.06795295885835007261827187_gp
     fac_arr(4)=0.1359059177167001452365437_gp
     fac_arr(5)=0.1359059177167001452365437_gp
     fac_arr(6)=0.06795295885835007261827187_gp
  else if (l.eq.3 .and. i.eq.1 .and. m.eq.1) then
     nterm=1
     lx(1)=0 ; ly(1)=1 ; lz(1)=1
     fac_arr(1)=1.414213562373095048801689_gp
  else if (l.eq.3 .and. i.eq.1 .and. m.eq.2) then
     nterm=1
     lx(1)=1 ; ly(1)=0 ; lz(1)=1
     fac_arr(1)=1.414213562373095048801689_gp
  else if (l.eq.3 .and. i.eq.1 .and. m.eq.3) then
     nterm=1
     lx(1)=1 ; ly(1)=1 ; lz(1)=0
     fac_arr(1)=1.414213562373095048801689_gp
  else if (l.eq.3 .and. i.eq.1 .and. m.eq.4) then
     nterm=2
     lx(1)=2 ; ly(1)=0 ; lz(1)=0
     lx(2)=0 ; ly(2)=2 ; lz(2)=0
     fac_arr(1)=0.7071067811865475244008444_gp
     fac_arr(2)=-0.7071067811865475244008444_gp
  else if (l.eq.3 .and. i.eq.1 .and. m.eq.5) then
     nterm=3
     lx(1)=2 ; ly(1)=0 ; lz(1)=0
     lx(2)=0 ; ly(2)=2 ; lz(2)=0
     lx(3)=0 ; ly(3)=0 ; lz(3)=2
     fac_arr(1)=-0.4082482904638630163662140_gp
     fac_arr(2)=-0.4082482904638630163662140_gp
     fac_arr(3)=0.8164965809277260327324280_gp
  else if (l.eq.3 .and. i.eq.2 .and. m.eq.1) then
     nterm=3
     lx(1)=2 ; ly(1)=1 ; lz(1)=1
     lx(2)=0 ; ly(2)=3 ; lz(2)=1
     lx(3)=0 ; ly(3)=1 ; lz(3)=3
     fac_arr(1)=0.3563483225498991795794046_gp
     fac_arr(2)=0.3563483225498991795794046_gp
     fac_arr(3)=0.3563483225498991795794046_gp
  else if (l.eq.3 .and. i.eq.2 .and. m.eq.2) then
     nterm=3
     lx(1)=3 ; ly(1)=0 ; lz(1)=1
     lx(2)=1 ; ly(2)=2 ; lz(2)=1
     lx(3)=1 ; ly(3)=0 ; lz(3)=3
     fac_arr(1)=0.3563483225498991795794046_gp
     fac_arr(2)=0.3563483225498991795794046_gp
     fac_arr(3)=0.3563483225498991795794046_gp
  else if (l.eq.3 .and. i.eq.2 .and. m.eq.3) then
     nterm=3
     lx(1)=3 ; ly(1)=1 ; lz(1)=0
     lx(2)=1 ; ly(2)=3 ; lz(2)=0
     lx(3)=1 ; ly(3)=1 ; lz(3)=2
     fac_arr(1)=0.3563483225498991795794046_gp
     fac_arr(2)=0.3563483225498991795794046_gp
     fac_arr(3)=0.3563483225498991795794046_gp
  else if (l.eq.3 .and. i.eq.2 .and. m.eq.4) then
     nterm=4
     lx(1)=4 ; ly(1)=0 ; lz(1)=0
     lx(2)=0 ; ly(2)=4 ; lz(2)=0
     lx(3)=2 ; ly(3)=0 ; lz(3)=2
     lx(4)=0 ; ly(4)=2 ; lz(4)=2
     fac_arr(1)=0.1781741612749495897897023_gp
     fac_arr(2)=-0.1781741612749495897897023_gp
     fac_arr(3)=0.1781741612749495897897023_gp
     fac_arr(4)=-0.1781741612749495897897023_gp
  else if (l.eq.3 .and. i.eq.2 .and. m.eq.5) then
     nterm=6
     lx(1)=4 ; ly(1)=0 ; lz(1)=0
     lx(2)=2 ; ly(2)=2 ; lz(2)=0
     lx(3)=0 ; ly(3)=4 ; lz(3)=0
     lx(4)=2 ; ly(4)=0 ; lz(4)=2
     lx(5)=0 ; ly(5)=2 ; lz(5)=2
     lx(6)=0 ; ly(6)=0 ; lz(6)=4
     fac_arr(1)=-0.1028688999747279401740630_gp
     fac_arr(2)=-0.2057377999494558803481260_gp
     fac_arr(3)=-0.1028688999747279401740630_gp
     fac_arr(4)=0.1028688999747279401740630_gp
     fac_arr(5)=0.1028688999747279401740630_gp
     fac_arr(6)=0.2057377999494558803481260_gp
  else if (l.eq.3 .and. i.eq.3 .and. m.eq.1) then
     nterm=6
     lx(1)=4 ; ly(1)=1 ; lz(1)=1
     lx(2)=2 ; ly(2)=3 ; lz(2)=1
     lx(3)=0 ; ly(3)=5 ; lz(3)=1
     lx(4)=2 ; ly(4)=1 ; lz(4)=3
     lx(5)=0 ; ly(5)=3 ; lz(5)=3
     lx(6)=0 ; ly(6)=1 ; lz(6)=5
     fac_arr(1)=0.05959868750235655989526993_gp
     fac_arr(2)=0.1191973750047131197905399_gp
     fac_arr(3)=0.05959868750235655989526993_gp
     fac_arr(4)=0.1191973750047131197905399_gp
     fac_arr(5)=0.1191973750047131197905399_gp
     fac_arr(6)=0.05959868750235655989526993_gp
  else if (l.eq.3 .and. i.eq.3 .and. m.eq.2) then
     nterm=6
     lx(1)=5 ; ly(1)=0 ; lz(1)=1
     lx(2)=3 ; ly(2)=2 ; lz(2)=1
     lx(3)=1 ; ly(3)=4 ; lz(3)=1
     lx(4)=3 ; ly(4)=0 ; lz(4)=3
     lx(5)=1 ; ly(5)=2 ; lz(5)=3
     lx(6)=1 ; ly(6)=0 ; lz(6)=5
     fac_arr(1)=0.05959868750235655989526993_gp
     fac_arr(2)=0.1191973750047131197905399_gp
     fac_arr(3)=0.05959868750235655989526993_gp
     fac_arr(4)=0.1191973750047131197905399_gp
     fac_arr(5)=0.1191973750047131197905399_gp
     fac_arr(6)=0.05959868750235655989526993_gp
  else if (l.eq.3 .and. i.eq.3 .and. m.eq.3) then
     nterm=6
     lx(1)=5 ; ly(1)=1 ; lz(1)=0
     lx(2)=3 ; ly(2)=3 ; lz(2)=0
     lx(3)=1 ; ly(3)=5 ; lz(3)=0
     lx(4)=3 ; ly(4)=1 ; lz(4)=2
     lx(5)=1 ; ly(5)=3 ; lz(5)=2
     lx(6)=1 ; ly(6)=1 ; lz(6)=4
     fac_arr(1)=0.05959868750235655989526993_gp
     fac_arr(2)=0.1191973750047131197905399_gp
     fac_arr(3)=0.05959868750235655989526993_gp
     fac_arr(4)=0.1191973750047131197905399_gp
     fac_arr(5)=0.1191973750047131197905399_gp
     fac_arr(6)=0.05959868750235655989526993_gp
  else if (l.eq.3 .and. i.eq.3 .and. m.eq.4) then
     nterm=8
     lx(1)=6 ; ly(1)=0 ; lz(1)=0
     lx(2)=4 ; ly(2)=2 ; lz(2)=0
     lx(3)=2 ; ly(3)=4 ; lz(3)=0
     lx(4)=0 ; ly(4)=6 ; lz(4)=0
     lx(5)=4 ; ly(5)=0 ; lz(5)=2
     lx(6)=0 ; ly(6)=4 ; lz(6)=2
     lx(7)=2 ; ly(7)=0 ; lz(7)=4
     lx(8)=0 ; ly(8)=2 ; lz(8)=4
     fac_arr(1)=0.02979934375117827994763496_gp
     fac_arr(2)=0.02979934375117827994763496_gp
     fac_arr(3)=-0.02979934375117827994763496_gp
     fac_arr(4)=-0.02979934375117827994763496_gp
     fac_arr(5)=0.05959868750235655989526993_gp
     fac_arr(6)=-0.05959868750235655989526993_gp
     fac_arr(7)=0.02979934375117827994763496_gp
     fac_arr(8)=-0.02979934375117827994763496_gp
  else if (l.eq.3 .and. i.eq.3 .and. m.eq.5) then
     nterm=7
     lx(1)=6 ; ly(1)=0 ; lz(1)=0
     lx(2)=4 ; ly(2)=2 ; lz(2)=0
     lx(3)=2 ; ly(3)=4 ; lz(3)=0
     lx(4)=0 ; ly(4)=6 ; lz(4)=0
     lx(5)=2 ; ly(5)=0 ; lz(5)=4
     lx(6)=0 ; ly(6)=2 ; lz(6)=4
     lx(7)=0 ; ly(7)=0 ; lz(7)=6
     fac_arr(1)=-0.01720465913641697233541246_gp
     fac_arr(2)=-0.05161397740925091700623738_gp
     fac_arr(3)=-0.05161397740925091700623738_gp
     fac_arr(4)=-0.01720465913641697233541246_gp
     fac_arr(5)=0.05161397740925091700623738_gp
     fac_arr(6)=0.05161397740925091700623738_gp
     fac_arr(7)=0.03440931827283394467082492_gp
  else if (l.eq.4 .and. i.eq.1 .and. m.eq.1) then !+1
     nterm=3
     lx(1)=3 ; ly(1)=0 ; lz(1)=0
     lx(2)=1 ; ly(2)=2 ; lz(2)=0
     lx(3)=1 ; ly(3)=0 ; lz(3)=2
     fac_arr(1)=0.3162277660168379331998894_gp
     fac_arr(2)=0.3162277660168379331998894_gp
     fac_arr(3)=-1.264911064067351732799557_gp
  else if (l.eq.4 .and. i.eq.1 .and. m.eq.2) then !-1
     nterm=3
     lx(1)=2 ; ly(1)=1 ; lz(1)=0
     lx(2)=0 ; ly(2)=3 ; lz(2)=0
     lx(3)=0 ; ly(3)=1 ; lz(3)=2
     fac_arr(1)=0.3162277660168379331998894_gp
     fac_arr(2)=0.3162277660168379331998894_gp
     fac_arr(3)=-1.264911064067351732799557_gp
  else if (l.eq.4 .and. i.eq.1 .and. m.eq.3) then !0
     nterm=3
     lx(1)=2 ; ly(1)=0 ; lz(1)=1
     lx(2)=0 ; ly(2)=2 ; lz(2)=1
     lx(3)=0 ; ly(3)=0 ; lz(3)=3
     fac_arr(1)=0.7745966692414833770358531_gp
     fac_arr(2)=0.7745966692414833770358531_gp
     fac_arr(3)=-0.5163977794943222513572354_gp
  else if (l.eq.4 .and. i.eq.1 .and. m.eq.4) then !+3
     nterm=2
     lx(1)=3 ; ly(1)=0 ; lz(1)=0
     lx(2)=1 ; ly(2)=2 ; lz(2)=0
     fac_arr(1)=0.4082482904638630163662140_gp
     fac_arr(2)=-1.224744871391589049098642_gp
  else if (l.eq.4 .and. i.eq.1 .and. m.eq.5) then !-3
     nterm=2
     lx(1)=2 ; ly(1)=1 ; lz(1)=0
     lx(2)=0 ; ly(2)=3 ; lz(2)=0
     fac_arr(1)=-1.224744871391589049098642_gp
     fac_arr(2)=0.4082482904638630163662140_gp
  else if (l.eq.4 .and. i.eq.1 .and. m.eq.6) then !+2
     nterm=2
     lx(1)=2 ; ly(1)=0 ; lz(1)=1
     lx(2)=0 ; ly(2)=2 ; lz(2)=1
     fac_arr(1)=1.000000000000000000000000_gp
     fac_arr(2)=-1.000000000000000000000000_gp
  else if (l.eq.4 .and. i.eq.1 .and. m.eq.7) then !-2
     nterm=1
     lx(1)=1 ; ly(1)=1 ; lz(1)=1
     fac_arr(1)=2.000000000000000000000000_gp
  else if (l.eq.4 .and. i.eq.2 .and. m.eq.1) then
     nterm=6
     lx(1)=5 ; ly(1)=0 ; lz(1)=0
     lx(2)=3 ; ly(2)=2 ; lz(2)=0
     lx(3)=1 ; ly(3)=4 ; lz(3)=0
     lx(4)=3 ; ly(4)=0 ; lz(4)=2
     lx(5)=1 ; ly(5)=2 ; lz(5)=2
     lx(6)=1 ; ly(6)=0 ; lz(6)=4
     fac_arr(1)=0.06356417261637282102978506_gp
     fac_arr(2)=0.1271283452327456420595701_gp
     fac_arr(3)=0.06356417261637282102978506_gp
     fac_arr(4)=-0.1906925178491184630893552_gp
     fac_arr(5)=-0.1906925178491184630893552_gp
     fac_arr(6)=-0.2542566904654912841191402_gp
  else if (l.eq.4 .and. i.eq.2 .and. m.eq.2) then
     nterm=6
     lx(1)=4 ; ly(1)=1 ; lz(1)=0
     lx(2)=2 ; ly(2)=3 ; lz(2)=0
     lx(3)=0 ; ly(3)=5 ; lz(3)=0
     lx(4)=2 ; ly(4)=1 ; lz(4)=2
     lx(5)=0 ; ly(5)=3 ; lz(5)=2
     lx(6)=0 ; ly(6)=1 ; lz(6)=4
     fac_arr(1)=0.06356417261637282102978506_gp
     fac_arr(2)=0.1271283452327456420595701_gp
     fac_arr(3)=0.06356417261637282102978506_gp
     fac_arr(4)=-0.1906925178491184630893552_gp
     fac_arr(5)=-0.1906925178491184630893552_gp
     fac_arr(6)=-0.2542566904654912841191402_gp
  else if (l.eq.4 .and. i.eq.2 .and. m.eq.3) then
     nterm=6
     lx(1)=4 ; ly(1)=0 ; lz(1)=1
     lx(2)=2 ; ly(2)=2 ; lz(2)=1
     lx(3)=0 ; ly(3)=4 ; lz(3)=1
     lx(4)=2 ; ly(4)=0 ; lz(4)=3
     lx(5)=0 ; ly(5)=2 ; lz(5)=3
     lx(6)=0 ; ly(6)=0 ; lz(6)=5
     fac_arr(1)=0.1556997888323045941832351_gp
     fac_arr(2)=0.3113995776646091883664703_gp
     fac_arr(3)=0.1556997888323045941832351_gp
     fac_arr(4)=0.05189992961076819806107838_gp
     fac_arr(5)=0.05189992961076819806107838_gp
     fac_arr(6)=-0.1037998592215363961221568_gp
  else if (l.eq.4 .and. i.eq.2 .and. m.eq.4) then
     nterm=5
     lx(1)=5 ; ly(1)=0 ; lz(1)=0
     lx(2)=3 ; ly(2)=2 ; lz(2)=0
     lx(3)=1 ; ly(3)=4 ; lz(3)=0
     lx(4)=3 ; ly(4)=0 ; lz(4)=2
     lx(5)=1 ; ly(5)=2 ; lz(5)=2
     fac_arr(1)=0.08206099398622182182282711_gp
     fac_arr(2)=-0.1641219879724436436456542_gp
     fac_arr(3)=-0.2461829819586654654684813_gp
     fac_arr(4)=0.08206099398622182182282711_gp
     fac_arr(5)=-0.2461829819586654654684813_gp
  else if (l.eq.4 .and. i.eq.2 .and. m.eq.5) then
     nterm=5
     lx(1)=4 ; ly(1)=1 ; lz(1)=0
     lx(2)=2 ; ly(2)=3 ; lz(2)=0
     lx(3)=0 ; ly(3)=5 ; lz(3)=0
     lx(4)=2 ; ly(4)=1 ; lz(4)=2
     lx(5)=0 ; ly(5)=3 ; lz(5)=2
     fac_arr(1)=-0.2461829819586654654684813_gp
     fac_arr(2)=-0.1641219879724436436456542_gp
     fac_arr(3)=0.08206099398622182182282711_gp
     fac_arr(4)=-0.2461829819586654654684813_gp
     fac_arr(5)=0.08206099398622182182282711_gp
  else if (l.eq.4 .and. i.eq.2 .and. m.eq.6) then
     nterm=4
     lx(1)=4 ; ly(1)=0 ; lz(1)=1
     lx(2)=0 ; ly(2)=4 ; lz(2)=1
     lx(3)=2 ; ly(3)=0 ; lz(3)=3
     lx(4)=0 ; ly(4)=2 ; lz(4)=3
     fac_arr(1)=0.2010075630518424150978747_gp
     fac_arr(2)=-0.2010075630518424150978747_gp
     fac_arr(3)=0.2010075630518424150978747_gp
     fac_arr(4)=-0.2010075630518424150978747_gp
  else if (l.eq.4 .and. i.eq.2 .and. m.eq.7) then
     nterm=3
     lx(1)=3 ; ly(1)=1 ; lz(1)=1
     lx(2)=1 ; ly(2)=3 ; lz(2)=1
     lx(3)=1 ; ly(3)=1 ; lz(3)=3
     fac_arr(1)=0.4020151261036848301957494_gp
     fac_arr(2)=0.4020151261036848301957494_gp
     fac_arr(3)=0.4020151261036848301957494_gp
  else if (l.eq.4 .and. i.eq.3 .and. m.eq.1) then
     nterm=10
     lx(1)=7 ; ly(1)=0 ; lz(1)=0
     lx(2)=5 ; ly(2)=2 ; lz(2)=0
     lx(3)=3 ; ly(3)=4 ; lz(3)=0
     lx(4)=1 ; ly(4)=6 ; lz(4)=0
     lx(5)=5 ; ly(5)=0 ; lz(5)=2
     lx(6)=3 ; ly(6)=2 ; lz(6)=2
     lx(7)=1 ; ly(7)=4 ; lz(7)=2
     lx(8)=3 ; ly(8)=0 ; lz(8)=4
     lx(9)=1 ; ly(9)=2 ; lz(9)=4
     lx(10)=1 ; ly(10)=0 ; lz(10)=6
     fac_arr(1)=0.009103849893318918298413687_gp
     fac_arr(2)=0.02731154967995675489524106_gp
     fac_arr(3)=0.02731154967995675489524106_gp
     fac_arr(4)=0.009103849893318918298413687_gp
     fac_arr(5)=-0.01820769978663783659682737_gp
     fac_arr(6)=-0.03641539957327567319365475_gp
     fac_arr(7)=-0.01820769978663783659682737_gp
     fac_arr(8)=-0.06372694925323242808889581_gp
     fac_arr(9)=-0.06372694925323242808889581_gp
     fac_arr(10)=-0.03641539957327567319365475_gp
  else if (l.eq.4 .and. i.eq.3 .and. m.eq.2) then
     nterm=10
     lx(1)=6 ; ly(1)=1 ; lz(1)=0
     lx(2)=4 ; ly(2)=3 ; lz(2)=0
     lx(3)=2 ; ly(3)=5 ; lz(3)=0
     lx(4)=0 ; ly(4)=7 ; lz(4)=0
     lx(5)=4 ; ly(5)=1 ; lz(5)=2
     lx(6)=2 ; ly(6)=3 ; lz(6)=2
     lx(7)=0 ; ly(7)=5 ; lz(7)=2
     lx(8)=2 ; ly(8)=1 ; lz(8)=4
     lx(9)=0 ; ly(9)=3 ; lz(9)=4
     lx(10)=0 ; ly(10)=1 ; lz(10)=6
     fac_arr(1)=0.009103849893318918298413687_gp
     fac_arr(2)=0.02731154967995675489524106_gp
     fac_arr(3)=0.02731154967995675489524106_gp
     fac_arr(4)=0.009103849893318918298413687_gp
     fac_arr(5)=-0.01820769978663783659682737_gp
     fac_arr(6)=-0.03641539957327567319365475_gp
     fac_arr(7)=-0.01820769978663783659682737_gp
     fac_arr(8)=-0.06372694925323242808889581_gp
     fac_arr(9)=-0.06372694925323242808889581_gp
     fac_arr(10)=-0.03641539957327567319365475_gp
  else if (l.eq.4 .and. i.eq.3 .and. m.eq.3) then
     nterm=10
     lx(1)=6 ; ly(1)=0 ; lz(1)=1
     lx(2)=4 ; ly(2)=2 ; lz(2)=1
     lx(3)=2 ; ly(3)=4 ; lz(3)=1
     lx(4)=0 ; ly(4)=6 ; lz(4)=1
     lx(5)=4 ; ly(5)=0 ; lz(5)=3
     lx(6)=2 ; ly(6)=2 ; lz(6)=3
     lx(7)=0 ; ly(7)=4 ; lz(7)=3
     lx(8)=2 ; ly(8)=0 ; lz(8)=5
     lx(9)=0 ; ly(9)=2 ; lz(9)=5
     lx(10)=0 ; ly(10)=0 ; lz(10)=7
     fac_arr(1)=0.02229978693352242055222348_gp
     fac_arr(2)=0.06689936080056726165667044_gp
     fac_arr(3)=0.06689936080056726165667044_gp
     fac_arr(4)=0.02229978693352242055222348_gp
     fac_arr(5)=0.02973304924469656073629797_gp
     fac_arr(6)=0.05946609848939312147259594_gp
     fac_arr(7)=0.02973304924469656073629797_gp
     fac_arr(8)=-0.007433262311174140184074493_gp
     fac_arr(9)=-0.007433262311174140184074493_gp
     fac_arr(10)=-0.01486652462234828036814899_gp
  else if (l.eq.4 .and. i.eq.3 .and. m.eq.4) then
     nterm=9
     lx(1)=7 ; ly(1)=0 ; lz(1)=0
     lx(2)=5 ; ly(2)=2 ; lz(2)=0
     lx(3)=3 ; ly(3)=4 ; lz(3)=0
     lx(4)=1 ; ly(4)=6 ; lz(4)=0
     lx(5)=5 ; ly(5)=0 ; lz(5)=2
     lx(6)=3 ; ly(6)=2 ; lz(6)=2
     lx(7)=1 ; ly(7)=4 ; lz(7)=2
     lx(8)=3 ; ly(8)=0 ; lz(8)=4
     lx(9)=1 ; ly(9)=2 ; lz(9)=4
     fac_arr(1)=0.01175301967439877980816756_gp
     fac_arr(2)=-0.01175301967439877980816756_gp
     fac_arr(3)=-0.05876509837199389904083778_gp
     fac_arr(4)=-0.03525905902319633942450267_gp
     fac_arr(5)=0.02350603934879755961633511_gp
     fac_arr(6)=-0.04701207869759511923267022_gp
     fac_arr(7)=-0.07051811804639267884900533_gp
     fac_arr(8)=0.01175301967439877980816756_gp
     fac_arr(9)=-0.03525905902319633942450267_gp
  else if (l.eq.4 .and. i.eq.3 .and. m.eq.5) then
     nterm=9
     lx(1)=6 ; ly(1)=1 ; lz(1)=0
     lx(2)=4 ; ly(2)=3 ; lz(2)=0
     lx(3)=2 ; ly(3)=5 ; lz(3)=0
     lx(4)=0 ; ly(4)=7 ; lz(4)=0
     lx(5)=4 ; ly(5)=1 ; lz(5)=2
     lx(6)=2 ; ly(6)=3 ; lz(6)=2
     lx(7)=0 ; ly(7)=5 ; lz(7)=2
     lx(8)=2 ; ly(8)=1 ; lz(8)=4
     lx(9)=0 ; ly(9)=3 ; lz(9)=4
     fac_arr(1)=-0.03525905902319633942450267_gp
     fac_arr(2)=-0.05876509837199389904083778_gp
     fac_arr(3)=-0.01175301967439877980816756_gp
     fac_arr(4)=0.01175301967439877980816756_gp
     fac_arr(5)=-0.07051811804639267884900533_gp
     fac_arr(6)=-0.04701207869759511923267022_gp
     fac_arr(7)=0.02350603934879755961633511_gp
     fac_arr(8)=-0.03525905902319633942450267_gp
     fac_arr(9)=0.01175301967439877980816756_gp
  else if (l.eq.4 .and. i.eq.3 .and. m.eq.6) then
     nterm=8
     lx(1)=6 ; ly(1)=0 ; lz(1)=1
     lx(2)=4 ; ly(2)=2 ; lz(2)=1
     lx(3)=2 ; ly(3)=4 ; lz(3)=1
     lx(4)=0 ; ly(4)=6 ; lz(4)=1
     lx(5)=4 ; ly(5)=0 ; lz(5)=3
     lx(6)=0 ; ly(6)=4 ; lz(6)=3
     lx(7)=2 ; ly(7)=0 ; lz(7)=5
     lx(8)=0 ; ly(8)=2 ; lz(8)=5
     fac_arr(1)=0.02878890113916869875409405_gp
     fac_arr(2)=0.02878890113916869875409405_gp
     fac_arr(3)=-0.02878890113916869875409405_gp
     fac_arr(4)=-0.02878890113916869875409405_gp
     fac_arr(5)=0.05757780227833739750818811_gp
     fac_arr(6)=-0.05757780227833739750818811_gp
     fac_arr(7)=0.02878890113916869875409405_gp
     fac_arr(8)=-0.02878890113916869875409405_gp
  else if (l.eq.4 .and. i.eq.3 .and. m.eq.7) then
     nterm=6
     lx(1)=5 ; ly(1)=1 ; lz(1)=1
     lx(2)=3 ; ly(2)=3 ; lz(2)=1
     lx(3)=1 ; ly(3)=5 ; lz(3)=1
     lx(4)=3 ; ly(4)=1 ; lz(4)=3
     lx(5)=1 ; ly(5)=3 ; lz(5)=3
     lx(6)=1 ; ly(6)=1 ; lz(6)=5
     fac_arr(1)=0.05757780227833739750818811_gp
     fac_arr(2)=0.1151556045566747950163762_gp
     fac_arr(3)=0.05757780227833739750818811_gp
     fac_arr(4)=0.1151556045566747950163762_gp
     fac_arr(5)=0.1151556045566747950163762_gp
     fac_arr(6)=0.05757780227833739750818811_gp

  else
     stop 'PSP format error'
  endif
  
END SUBROUTINE calc_coeff_proj

!> Calculates the coefficient of derivative of projectors
subroutine calc_coeff_derproj(l,i,m,nterm_max,rhol,nterm_arr,lxyz_arr,fac_arr)
  implicit none
  integer, intent(in) :: l,i,m,nterm_max
  integer, dimension(3), intent(out) :: nterm_arr
  real(kind=8), intent(in) :: rhol
  integer, dimension(3,nterm_max,3), intent(out) :: lxyz_arr
  real(kind=8), dimension(nterm_max,3), intent(out) :: fac_arr

  if (l.eq.1 .and. i.eq.1 .and. m.eq.1) then
     nterm_arr(1)=1
     nterm_arr(2)=1
     nterm_arr(3)=1
     lxyz_arr(1,1,1)=1 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     fac_arr(1,1)=-0.7071067811865475244008444d0/rhol**2d0
     lxyz_arr(1,1,2)=0 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=0
     fac_arr(1,2)=-0.7071067811865475244008444d0/rhol**2d0
     lxyz_arr(1,1,3)=0 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=1
     fac_arr(1,3)=-0.7071067811865475244008444d0/rhol**2d0
  else if (l.eq.1 .and. i.eq.2 .and. m.eq.1) then
     nterm_arr(1)=4
     nterm_arr(2)=4
     nterm_arr(3)=4
     lxyz_arr(1,1,1)=1 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=3 ; lxyz_arr(2,2,1)=0 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=2 ; lxyz_arr(3,3,1)=0
     lxyz_arr(1,4,1)=1 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=2
     fac_arr(1,1)=0.730296743340221484609293d0
     fac_arr(2,1)=-0.3651483716701107423046465d0/rhol**2d0
     fac_arr(3,1)=-0.3651483716701107423046465d0/rhol**2d0
     fac_arr(4,1)=-0.3651483716701107423046465d0/rhol**2d0
     lxyz_arr(1,1,2)=0 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=2 ; lxyz_arr(2,2,2)=1 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=3 ; lxyz_arr(3,3,2)=0
     lxyz_arr(1,4,2)=0 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=2
     fac_arr(1,2)=0.730296743340221484609293d0
     fac_arr(2,2)=-0.3651483716701107423046465d0/rhol**2d0
     fac_arr(3,2)=-0.3651483716701107423046465d0/rhol**2d0
     fac_arr(4,2)=-0.3651483716701107423046465d0/rhol**2d0
     lxyz_arr(1,1,3)=0 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=2 ; lxyz_arr(2,2,3)=0 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=0 ; lxyz_arr(2,3,3)=2 ; lxyz_arr(3,3,3)=1
     lxyz_arr(1,4,3)=0 ; lxyz_arr(2,4,3)=0 ; lxyz_arr(3,4,3)=3
     fac_arr(1,3)=0.730296743340221484609293d0
     fac_arr(2,3)=-0.3651483716701107423046465d0/rhol**2d0
     fac_arr(3,3)=-0.3651483716701107423046465d0/rhol**2d0
     fac_arr(4,3)=-0.3651483716701107423046465d0/rhol**2d0
  else if (l.eq.1 .and. i.eq.3 .and. m.eq.1) then
     nterm_arr(1)=9
     nterm_arr(2)=9
     nterm_arr(3)=9
     lxyz_arr(1,1,1)=3 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=1 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=0 ; lxyz_arr(3,3,1)=2
     lxyz_arr(1,4,1)=5 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=0
     lxyz_arr(1,5,1)=3 ; lxyz_arr(2,5,1)=2 ; lxyz_arr(3,5,1)=0
     lxyz_arr(1,6,1)=1 ; lxyz_arr(2,6,1)=4 ; lxyz_arr(3,6,1)=0
     lxyz_arr(1,7,1)=3 ; lxyz_arr(2,7,1)=0 ; lxyz_arr(3,7,1)=2
     lxyz_arr(1,8,1)=1 ; lxyz_arr(2,8,1)=2 ; lxyz_arr(3,8,1)=2
     lxyz_arr(1,9,1)=1 ; lxyz_arr(2,9,1)=0 ; lxyz_arr(3,9,1)=4
     fac_arr(1,1)=0.3680349649825889161579343d0
     fac_arr(2,1)=0.3680349649825889161579343d0
     fac_arr(3,1)=0.3680349649825889161579343d0
     fac_arr(4,1)=-0.09200874124564722903948358d0/rhol**2d0
     fac_arr(5,1)=-0.1840174824912944580789672d0/rhol**2d0
     fac_arr(6,1)=-0.09200874124564722903948358d0/rhol**2d0
     fac_arr(7,1)=-0.1840174824912944580789672d0/rhol**2d0
     fac_arr(8,1)=-0.1840174824912944580789672d0/rhol**2d0
     fac_arr(9,1)=-0.09200874124564722903948358d0/rhol**2d0
     lxyz_arr(1,1,2)=2 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=0 ; lxyz_arr(2,2,2)=3 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=1 ; lxyz_arr(3,3,2)=2
     lxyz_arr(1,4,2)=4 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=0
     lxyz_arr(1,5,2)=2 ; lxyz_arr(2,5,2)=3 ; lxyz_arr(3,5,2)=0
     lxyz_arr(1,6,2)=0 ; lxyz_arr(2,6,2)=5 ; lxyz_arr(3,6,2)=0
     lxyz_arr(1,7,2)=2 ; lxyz_arr(2,7,2)=1 ; lxyz_arr(3,7,2)=2
     lxyz_arr(1,8,2)=0 ; lxyz_arr(2,8,2)=3 ; lxyz_arr(3,8,2)=2
     lxyz_arr(1,9,2)=0 ; lxyz_arr(2,9,2)=1 ; lxyz_arr(3,9,2)=4
     fac_arr(1,2)=0.3680349649825889161579343d0
     fac_arr(2,2)=0.3680349649825889161579343d0
     fac_arr(3,2)=0.3680349649825889161579343d0
     fac_arr(4,2)=-0.09200874124564722903948358d0/rhol**2d0
     fac_arr(5,2)=-0.1840174824912944580789672d0/rhol**2d0
     fac_arr(6,2)=-0.09200874124564722903948358d0/rhol**2d0
     fac_arr(7,2)=-0.1840174824912944580789672d0/rhol**2d0
     fac_arr(8,2)=-0.1840174824912944580789672d0/rhol**2d0
     fac_arr(9,2)=-0.09200874124564722903948358d0/rhol**2d0
     lxyz_arr(1,1,3)=2 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=0 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=0 ; lxyz_arr(2,3,3)=0 ; lxyz_arr(3,3,3)=3
     lxyz_arr(1,4,3)=4 ; lxyz_arr(2,4,3)=0 ; lxyz_arr(3,4,3)=1
     lxyz_arr(1,5,3)=2 ; lxyz_arr(2,5,3)=2 ; lxyz_arr(3,5,3)=1
     lxyz_arr(1,6,3)=0 ; lxyz_arr(2,6,3)=4 ; lxyz_arr(3,6,3)=1
     lxyz_arr(1,7,3)=2 ; lxyz_arr(2,7,3)=0 ; lxyz_arr(3,7,3)=3
     lxyz_arr(1,8,3)=0 ; lxyz_arr(2,8,3)=2 ; lxyz_arr(3,8,3)=3
     lxyz_arr(1,9,3)=0 ; lxyz_arr(2,9,3)=0 ; lxyz_arr(3,9,3)=5
     fac_arr(1,3)=0.3680349649825889161579343d0
     fac_arr(2,3)=0.3680349649825889161579343d0
     fac_arr(3,3)=0.3680349649825889161579343d0
     fac_arr(4,3)=-0.09200874124564722903948358d0/rhol**2d0
     fac_arr(5,3)=-0.1840174824912944580789672d0/rhol**2d0
     fac_arr(6,3)=-0.09200874124564722903948358d0/rhol**2d0
     fac_arr(7,3)=-0.1840174824912944580789672d0/rhol**2d0
     fac_arr(8,3)=-0.1840174824912944580789672d0/rhol**2d0
     fac_arr(9,3)=-0.09200874124564722903948358d0/rhol**2d0
  else if (l.eq.2 .and. i.eq.1 .and. m.eq.1) then
     nterm_arr(1)=2
     nterm_arr(2)=1
     nterm_arr(3)=1
     lxyz_arr(1,1,1)=0 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=2 ; lxyz_arr(2,2,1)=0 ; lxyz_arr(3,2,1)=0
     fac_arr(1,1)=1.d0
     fac_arr(2,1)=-1.d0/rhol**2d0
     lxyz_arr(1,1,2)=1 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=0
     fac_arr(1,2)=-1.d0/rhol**2d0
     lxyz_arr(1,1,3)=1 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=1
     fac_arr(1,3)=-1.d0/rhol**2d0
  else if (l.eq.2 .and. i.eq.1 .and. m.eq.2) then
     nterm_arr(1)=1
     nterm_arr(2)=2
     nterm_arr(3)=1
     lxyz_arr(1,1,1)=1 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=0
     fac_arr(1,1)=-1.d0/rhol**2d0
     lxyz_arr(1,1,2)=0 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=0 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=0
     fac_arr(1,2)=1.d0
     fac_arr(2,2)=-1.d0/rhol**2d0
     lxyz_arr(1,1,3)=0 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=1
     fac_arr(1,3)=-1.d0/rhol**2d0
  else if (l.eq.2 .and. i.eq.1 .and. m.eq.3) then
     nterm_arr(1)=1
     nterm_arr(2)=1
     nterm_arr(3)=2
     lxyz_arr(1,1,1)=1 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=1
     fac_arr(1,1)=-1.d0/rhol**2d0
     lxyz_arr(1,1,2)=0 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=1
     fac_arr(1,2)=-1.d0/rhol**2d0
     lxyz_arr(1,1,3)=0 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=0 ; lxyz_arr(2,2,3)=0 ; lxyz_arr(3,2,3)=2
     fac_arr(1,3)=1.d0
     fac_arr(2,3)=-1.d0/rhol**2d0
  else if (l.eq.2 .and. i.eq.2 .and. m.eq.1) then
     nterm_arr(1)=6
     nterm_arr(2)=4
     nterm_arr(3)=4
     lxyz_arr(1,1,1)=2 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=0 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=0 ; lxyz_arr(2,3,1)=0 ; lxyz_arr(3,3,1)=2
     lxyz_arr(1,4,1)=4 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=0
     lxyz_arr(1,5,1)=2 ; lxyz_arr(2,5,1)=2 ; lxyz_arr(3,5,1)=0
     lxyz_arr(1,6,1)=2 ; lxyz_arr(2,6,1)=0 ; lxyz_arr(3,6,1)=2
     fac_arr(1,1)=1.014185105674219893011542d0
     fac_arr(2,1)=0.3380617018914066310038473d0
     fac_arr(3,1)=0.3380617018914066310038473d0
     fac_arr(4,1)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(5,1)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(6,1)=-0.3380617018914066310038473d0/rhol**2d0
     lxyz_arr(1,1,2)=1 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=3 ; lxyz_arr(2,2,2)=1 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=1 ; lxyz_arr(2,3,2)=3 ; lxyz_arr(3,3,2)=0
     lxyz_arr(1,4,2)=1 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=2
     fac_arr(1,2)=0.6761234037828132620076947d0
     fac_arr(2,2)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(3,2)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(4,2)=-0.3380617018914066310038473d0/rhol**2d0
     lxyz_arr(1,1,3)=1 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=3 ; lxyz_arr(2,2,3)=0 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=1 ; lxyz_arr(2,3,3)=2 ; lxyz_arr(3,3,3)=1
     lxyz_arr(1,4,3)=1 ; lxyz_arr(2,4,3)=0 ; lxyz_arr(3,4,3)=3
     fac_arr(1,3)=0.6761234037828132620076947d0
     fac_arr(2,3)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(3,3)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(4,3)=-0.3380617018914066310038473d0/rhol**2d0
  else if (l.eq.2 .and. i.eq.2 .and. m.eq.2) then
     nterm_arr(1)=4
     nterm_arr(2)=6
     nterm_arr(3)=4
     lxyz_arr(1,1,1)=1 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=3 ; lxyz_arr(2,2,1)=1 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=3 ; lxyz_arr(3,3,1)=0
     lxyz_arr(1,4,1)=1 ; lxyz_arr(2,4,1)=1 ; lxyz_arr(3,4,1)=2
     fac_arr(1,1)=0.6761234037828132620076947d0
     fac_arr(2,1)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(3,1)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(4,1)=-0.3380617018914066310038473d0/rhol**2d0
     lxyz_arr(1,1,2)=2 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=0 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=0 ; lxyz_arr(3,3,2)=2
     lxyz_arr(1,4,2)=2 ; lxyz_arr(2,4,2)=2 ; lxyz_arr(3,4,2)=0
     lxyz_arr(1,5,2)=0 ; lxyz_arr(2,5,2)=4 ; lxyz_arr(3,5,2)=0
     lxyz_arr(1,6,2)=0 ; lxyz_arr(2,6,2)=2 ; lxyz_arr(3,6,2)=2
     fac_arr(1,2)=0.3380617018914066310038473d0
     fac_arr(2,2)=1.014185105674219893011542d0
     fac_arr(3,2)=0.3380617018914066310038473d0
     fac_arr(4,2)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(5,2)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(6,2)=-0.3380617018914066310038473d0/rhol**2d0
     lxyz_arr(1,1,3)=0 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=2 ; lxyz_arr(2,2,3)=1 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=0 ; lxyz_arr(2,3,3)=3 ; lxyz_arr(3,3,3)=1
     lxyz_arr(1,4,3)=0 ; lxyz_arr(2,4,3)=1 ; lxyz_arr(3,4,3)=3
     fac_arr(1,3)=0.6761234037828132620076947d0
     fac_arr(2,3)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(3,3)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(4,3)=-0.3380617018914066310038473d0/rhol**2d0
  else if (l.eq.2 .and. i.eq.2 .and. m.eq.3) then
     nterm_arr(1)=4
     nterm_arr(2)=4
     nterm_arr(3)=6
     lxyz_arr(1,1,1)=1 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=1
     lxyz_arr(1,2,1)=3 ; lxyz_arr(2,2,1)=0 ; lxyz_arr(3,2,1)=1
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=2 ; lxyz_arr(3,3,1)=1
     lxyz_arr(1,4,1)=1 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=3
     fac_arr(1,1)=0.6761234037828132620076947d0
     fac_arr(2,1)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(3,1)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(4,1)=-0.3380617018914066310038473d0/rhol**2d0
     lxyz_arr(1,1,2)=0 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=1
     lxyz_arr(1,2,2)=2 ; lxyz_arr(2,2,2)=1 ; lxyz_arr(3,2,2)=1
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=3 ; lxyz_arr(3,3,2)=1
     lxyz_arr(1,4,2)=0 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=3
     fac_arr(1,2)=0.6761234037828132620076947d0
     fac_arr(2,2)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(3,2)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(4,2)=-0.3380617018914066310038473d0/rhol**2d0
     lxyz_arr(1,1,3)=2 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=0 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=0
     lxyz_arr(1,3,3)=0 ; lxyz_arr(2,3,3)=0 ; lxyz_arr(3,3,3)=2
     lxyz_arr(1,4,3)=2 ; lxyz_arr(2,4,3)=0 ; lxyz_arr(3,4,3)=2
     lxyz_arr(1,5,3)=0 ; lxyz_arr(2,5,3)=2 ; lxyz_arr(3,5,3)=2
     lxyz_arr(1,6,3)=0 ; lxyz_arr(2,6,3)=0 ; lxyz_arr(3,6,3)=4
     fac_arr(1,3)=0.3380617018914066310038473d0
     fac_arr(2,3)=0.3380617018914066310038473d0
     fac_arr(3,3)=1.014185105674219893011542d0
     fac_arr(4,3)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(5,3)=-0.3380617018914066310038473d0/rhol**2d0
     fac_arr(6,3)=-0.3380617018914066310038473d0/rhol**2d0
  else if (l.eq.2 .and. i.eq.3 .and. m.eq.1) then
     nterm_arr(1)=12
     nterm_arr(2)=9
     nterm_arr(3)=9
     lxyz_arr(1,1,1)=4 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=2 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=0 ; lxyz_arr(2,3,1)=4 ; lxyz_arr(3,3,1)=0
     lxyz_arr(1,4,1)=2 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=2
     lxyz_arr(1,5,1)=0 ; lxyz_arr(2,5,1)=2 ; lxyz_arr(3,5,1)=2
     lxyz_arr(1,6,1)=0 ; lxyz_arr(2,6,1)=0 ; lxyz_arr(3,6,1)=4
     lxyz_arr(1,7,1)=6 ; lxyz_arr(2,7,1)=0 ; lxyz_arr(3,7,1)=0
     lxyz_arr(1,8,1)=4 ; lxyz_arr(2,8,1)=2 ; lxyz_arr(3,8,1)=0
     lxyz_arr(1,9,1)=2 ; lxyz_arr(2,9,1)=4 ; lxyz_arr(3,9,1)=0
     lxyz_arr(1,10,1)=4 ; lxyz_arr(2,10,1)=0 ; lxyz_arr(3,10,1)=2
     lxyz_arr(1,11,1)=2 ; lxyz_arr(2,11,1)=2 ; lxyz_arr(3,11,1)=2
     lxyz_arr(1,12,1)=2 ; lxyz_arr(2,12,1)=0 ; lxyz_arr(3,12,1)=4
     fac_arr(1,1)=0.3397647942917503630913594d0
     fac_arr(2,1)=0.4077177531501004357096312d0
     fac_arr(3,1)=0.06795295885835007261827187d0
     fac_arr(4,1)=0.4077177531501004357096312d0
     fac_arr(5,1)=0.1359059177167001452365437d0
     fac_arr(6,1)=0.06795295885835007261827187d0
     fac_arr(7,1)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(8,1)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(9,1)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(10,1)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(11,1)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(12,1)=-0.06795295885835007261827187d0/rhol**2d0
     lxyz_arr(1,1,2)=3 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=1 ; lxyz_arr(2,2,2)=3 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=1 ; lxyz_arr(2,3,2)=1 ; lxyz_arr(3,3,2)=2
     lxyz_arr(1,4,2)=5 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=0
     lxyz_arr(1,5,2)=3 ; lxyz_arr(2,5,2)=3 ; lxyz_arr(3,5,2)=0
     lxyz_arr(1,6,2)=1 ; lxyz_arr(2,6,2)=5 ; lxyz_arr(3,6,2)=0
     lxyz_arr(1,7,2)=3 ; lxyz_arr(2,7,2)=1 ; lxyz_arr(3,7,2)=2
     lxyz_arr(1,8,2)=1 ; lxyz_arr(2,8,2)=3 ; lxyz_arr(3,8,2)=2
     lxyz_arr(1,9,2)=1 ; lxyz_arr(2,9,2)=1 ; lxyz_arr(3,9,2)=4
     fac_arr(1,2)=0.2718118354334002904730875d0
     fac_arr(2,2)=0.2718118354334002904730875d0
     fac_arr(3,2)=0.2718118354334002904730875d0
     fac_arr(4,2)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(5,2)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(6,2)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(7,2)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(8,2)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(9,2)=-0.06795295885835007261827187d0/rhol**2d0
     lxyz_arr(1,1,3)=3 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=1 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=1 ; lxyz_arr(2,3,3)=0 ; lxyz_arr(3,3,3)=3
     lxyz_arr(1,4,3)=5 ; lxyz_arr(2,4,3)=0 ; lxyz_arr(3,4,3)=1
     lxyz_arr(1,5,3)=3 ; lxyz_arr(2,5,3)=2 ; lxyz_arr(3,5,3)=1
     lxyz_arr(1,6,3)=1 ; lxyz_arr(2,6,3)=4 ; lxyz_arr(3,6,3)=1
     lxyz_arr(1,7,3)=3 ; lxyz_arr(2,7,3)=0 ; lxyz_arr(3,7,3)=3
     lxyz_arr(1,8,3)=1 ; lxyz_arr(2,8,3)=2 ; lxyz_arr(3,8,3)=3
     lxyz_arr(1,9,3)=1 ; lxyz_arr(2,9,3)=0 ; lxyz_arr(3,9,3)=5
     fac_arr(1,3)=0.2718118354334002904730875d0
     fac_arr(2,3)=0.2718118354334002904730875d0
     fac_arr(3,3)=0.2718118354334002904730875d0
     fac_arr(4,3)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(5,3)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(6,3)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(7,3)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(8,3)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(9,3)=-0.06795295885835007261827187d0/rhol**2d0
  else if (l.eq.2 .and. i.eq.3 .and. m.eq.2) then
     nterm_arr(1)=9
     nterm_arr(2)=12
     nterm_arr(3)=9
     lxyz_arr(1,1,1)=3 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=1 ; lxyz_arr(2,2,1)=3 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=1 ; lxyz_arr(3,3,1)=2
     lxyz_arr(1,4,1)=5 ; lxyz_arr(2,4,1)=1 ; lxyz_arr(3,4,1)=0
     lxyz_arr(1,5,1)=3 ; lxyz_arr(2,5,1)=3 ; lxyz_arr(3,5,1)=0
     lxyz_arr(1,6,1)=1 ; lxyz_arr(2,6,1)=5 ; lxyz_arr(3,6,1)=0
     lxyz_arr(1,7,1)=3 ; lxyz_arr(2,7,1)=1 ; lxyz_arr(3,7,1)=2
     lxyz_arr(1,8,1)=1 ; lxyz_arr(2,8,1)=3 ; lxyz_arr(3,8,1)=2
     lxyz_arr(1,9,1)=1 ; lxyz_arr(2,9,1)=1 ; lxyz_arr(3,9,1)=4
     fac_arr(1,1)=0.2718118354334002904730875d0
     fac_arr(2,1)=0.2718118354334002904730875d0
     fac_arr(3,1)=0.2718118354334002904730875d0
     fac_arr(4,1)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(5,1)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(6,1)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(7,1)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(8,1)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(9,1)=-0.06795295885835007261827187d0/rhol**2d0
     lxyz_arr(1,1,2)=4 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=2 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=4 ; lxyz_arr(3,3,2)=0
     lxyz_arr(1,4,2)=2 ; lxyz_arr(2,4,2)=0 ; lxyz_arr(3,4,2)=2
     lxyz_arr(1,5,2)=0 ; lxyz_arr(2,5,2)=2 ; lxyz_arr(3,5,2)=2
     lxyz_arr(1,6,2)=0 ; lxyz_arr(2,6,2)=0 ; lxyz_arr(3,6,2)=4
     lxyz_arr(1,7,2)=4 ; lxyz_arr(2,7,2)=2 ; lxyz_arr(3,7,2)=0
     lxyz_arr(1,8,2)=2 ; lxyz_arr(2,8,2)=4 ; lxyz_arr(3,8,2)=0
     lxyz_arr(1,9,2)=0 ; lxyz_arr(2,9,2)=6 ; lxyz_arr(3,9,2)=0
     lxyz_arr(1,10,2)=2 ; lxyz_arr(2,10,2)=2 ; lxyz_arr(3,10,2)=2
     lxyz_arr(1,11,2)=0 ; lxyz_arr(2,11,2)=4 ; lxyz_arr(3,11,2)=2
     lxyz_arr(1,12,2)=0 ; lxyz_arr(2,12,2)=2 ; lxyz_arr(3,12,2)=4
     fac_arr(1,2)=0.06795295885835007261827187d0
     fac_arr(2,2)=0.4077177531501004357096312d0
     fac_arr(3,2)=0.3397647942917503630913594d0
     fac_arr(4,2)=0.1359059177167001452365437d0
     fac_arr(5,2)=0.4077177531501004357096312d0
     fac_arr(6,2)=0.06795295885835007261827187d0
     fac_arr(7,2)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(8,2)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(9,2)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(10,2)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(11,2)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(12,2)=-0.06795295885835007261827187d0/rhol**2d0
     lxyz_arr(1,1,3)=2 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=0 ; lxyz_arr(2,2,3)=3 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=0 ; lxyz_arr(2,3,3)=1 ; lxyz_arr(3,3,3)=3
     lxyz_arr(1,4,3)=4 ; lxyz_arr(2,4,3)=1 ; lxyz_arr(3,4,3)=1
     lxyz_arr(1,5,3)=2 ; lxyz_arr(2,5,3)=3 ; lxyz_arr(3,5,3)=1
     lxyz_arr(1,6,3)=0 ; lxyz_arr(2,6,3)=5 ; lxyz_arr(3,6,3)=1
     lxyz_arr(1,7,3)=2 ; lxyz_arr(2,7,3)=1 ; lxyz_arr(3,7,3)=3
     lxyz_arr(1,8,3)=0 ; lxyz_arr(2,8,3)=3 ; lxyz_arr(3,8,3)=3
     lxyz_arr(1,9,3)=0 ; lxyz_arr(2,9,3)=1 ; lxyz_arr(3,9,3)=5
     fac_arr(1,3)=0.2718118354334002904730875d0
     fac_arr(2,3)=0.2718118354334002904730875d0
     fac_arr(3,3)=0.2718118354334002904730875d0
     fac_arr(4,3)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(5,3)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(6,3)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(7,3)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(8,3)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(9,3)=-0.06795295885835007261827187d0/rhol**2d0
  else if (l.eq.2 .and. i.eq.3 .and. m.eq.3) then
     nterm_arr(1)=9
     nterm_arr(2)=9
     nterm_arr(3)=12
     lxyz_arr(1,1,1)=3 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=1
     lxyz_arr(1,2,1)=1 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=1
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=0 ; lxyz_arr(3,3,1)=3
     lxyz_arr(1,4,1)=5 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=1
     lxyz_arr(1,5,1)=3 ; lxyz_arr(2,5,1)=2 ; lxyz_arr(3,5,1)=1
     lxyz_arr(1,6,1)=1 ; lxyz_arr(2,6,1)=4 ; lxyz_arr(3,6,1)=1
     lxyz_arr(1,7,1)=3 ; lxyz_arr(2,7,1)=0 ; lxyz_arr(3,7,1)=3
     lxyz_arr(1,8,1)=1 ; lxyz_arr(2,8,1)=2 ; lxyz_arr(3,8,1)=3
     lxyz_arr(1,9,1)=1 ; lxyz_arr(2,9,1)=0 ; lxyz_arr(3,9,1)=5
     fac_arr(1,1)=0.2718118354334002904730875d0
     fac_arr(2,1)=0.2718118354334002904730875d0
     fac_arr(3,1)=0.2718118354334002904730875d0
     fac_arr(4,1)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(5,1)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(6,1)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(7,1)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(8,1)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(9,1)=-0.06795295885835007261827187d0/rhol**2d0
     lxyz_arr(1,1,2)=2 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=1
     lxyz_arr(1,2,2)=0 ; lxyz_arr(2,2,2)=3 ; lxyz_arr(3,2,2)=1
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=1 ; lxyz_arr(3,3,2)=3
     lxyz_arr(1,4,2)=4 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=1
     lxyz_arr(1,5,2)=2 ; lxyz_arr(2,5,2)=3 ; lxyz_arr(3,5,2)=1
     lxyz_arr(1,6,2)=0 ; lxyz_arr(2,6,2)=5 ; lxyz_arr(3,6,2)=1
     lxyz_arr(1,7,2)=2 ; lxyz_arr(2,7,2)=1 ; lxyz_arr(3,7,2)=3
     lxyz_arr(1,8,2)=0 ; lxyz_arr(2,8,2)=3 ; lxyz_arr(3,8,2)=3
     lxyz_arr(1,9,2)=0 ; lxyz_arr(2,9,2)=1 ; lxyz_arr(3,9,2)=5
     fac_arr(1,2)=0.2718118354334002904730875d0
     fac_arr(2,2)=0.2718118354334002904730875d0
     fac_arr(3,2)=0.2718118354334002904730875d0
     fac_arr(4,2)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(5,2)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(6,2)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(7,2)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(8,2)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(9,2)=-0.06795295885835007261827187d0/rhol**2d0
     lxyz_arr(1,1,3)=4 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=2 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=0
     lxyz_arr(1,3,3)=0 ; lxyz_arr(2,3,3)=4 ; lxyz_arr(3,3,3)=0
     lxyz_arr(1,4,3)=2 ; lxyz_arr(2,4,3)=0 ; lxyz_arr(3,4,3)=2
     lxyz_arr(1,5,3)=0 ; lxyz_arr(2,5,3)=2 ; lxyz_arr(3,5,3)=2
     lxyz_arr(1,6,3)=0 ; lxyz_arr(2,6,3)=0 ; lxyz_arr(3,6,3)=4
     lxyz_arr(1,7,3)=4 ; lxyz_arr(2,7,3)=0 ; lxyz_arr(3,7,3)=2
     lxyz_arr(1,8,3)=2 ; lxyz_arr(2,8,3)=2 ; lxyz_arr(3,8,3)=2
     lxyz_arr(1,9,3)=0 ; lxyz_arr(2,9,3)=4 ; lxyz_arr(3,9,3)=2
     lxyz_arr(1,10,3)=2 ; lxyz_arr(2,10,3)=0 ; lxyz_arr(3,10,3)=4
     lxyz_arr(1,11,3)=0 ; lxyz_arr(2,11,3)=2 ; lxyz_arr(3,11,3)=4
     lxyz_arr(1,12,3)=0 ; lxyz_arr(2,12,3)=0 ; lxyz_arr(3,12,3)=6
     fac_arr(1,3)=0.06795295885835007261827187d0
     fac_arr(2,3)=0.1359059177167001452365437d0
     fac_arr(3,3)=0.06795295885835007261827187d0
     fac_arr(4,3)=0.4077177531501004357096312d0
     fac_arr(5,3)=0.4077177531501004357096312d0
     fac_arr(6,3)=0.3397647942917503630913594d0
     fac_arr(7,3)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(8,3)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(9,3)=-0.06795295885835007261827187d0/rhol**2d0
     fac_arr(10,3)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(11,3)=-0.1359059177167001452365437d0/rhol**2d0
     fac_arr(12,3)=-0.06795295885835007261827187d0/rhol**2d0
  else if (l.eq.3 .and. i.eq.1 .and. m.eq.1) then
     nterm_arr(1)=1
     nterm_arr(2)=2
     nterm_arr(3)=2
     lxyz_arr(1,1,1)=1 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=1
     fac_arr(1,1)=-1.414213562373095048801689d0/rhol**2d0
     lxyz_arr(1,1,2)=0 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=1
     lxyz_arr(1,2,2)=0 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=1
     fac_arr(1,2)=1.414213562373095048801689d0
     fac_arr(2,2)=-1.414213562373095048801689d0/rhol**2d0
     lxyz_arr(1,1,3)=0 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=0 ; lxyz_arr(2,2,3)=1 ; lxyz_arr(3,2,3)=2
     fac_arr(1,3)=1.414213562373095048801689d0
     fac_arr(2,3)=-1.414213562373095048801689d0/rhol**2d0
  else if (l.eq.3 .and. i.eq.1 .and. m.eq.2) then
     nterm_arr(1)=2
     nterm_arr(2)=1
     nterm_arr(3)=2
     lxyz_arr(1,1,1)=0 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=1
     lxyz_arr(1,2,1)=2 ; lxyz_arr(2,2,1)=0 ; lxyz_arr(3,2,1)=1
     fac_arr(1,1)=1.414213562373095048801689d0
     fac_arr(2,1)=-1.414213562373095048801689d0/rhol**2d0
     lxyz_arr(1,1,2)=1 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=1
     fac_arr(1,2)=-1.414213562373095048801689d0/rhol**2d0
     lxyz_arr(1,1,3)=1 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=1 ; lxyz_arr(2,2,3)=0 ; lxyz_arr(3,2,3)=2
     fac_arr(1,3)=1.414213562373095048801689d0
     fac_arr(2,3)=-1.414213562373095048801689d0/rhol**2d0
  else if (l.eq.3 .and. i.eq.1 .and. m.eq.3) then
     nterm_arr(1)=2
     nterm_arr(2)=2
     nterm_arr(3)=1
     lxyz_arr(1,1,1)=0 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=2 ; lxyz_arr(2,2,1)=1 ; lxyz_arr(3,2,1)=0
     fac_arr(1,1)=1.414213562373095048801689d0
     fac_arr(2,1)=-1.414213562373095048801689d0/rhol**2d0
     lxyz_arr(1,1,2)=1 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=1 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=0
     fac_arr(1,2)=1.414213562373095048801689d0
     fac_arr(2,2)=-1.414213562373095048801689d0/rhol**2d0
     lxyz_arr(1,1,3)=1 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=1
     fac_arr(1,3)=-1.414213562373095048801689d0/rhol**2d0
  else if (l.eq.3 .and. i.eq.1 .and. m.eq.4) then
     nterm_arr(1)=3
     nterm_arr(2)=3
     nterm_arr(3)=2
     lxyz_arr(1,1,1)=1 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=3 ; lxyz_arr(2,2,1)=0 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=2 ; lxyz_arr(3,3,1)=0
     fac_arr(1,1)=1.414213562373095048801689d0
     fac_arr(2,1)=-0.7071067811865475244008444d0/rhol**2d0
     fac_arr(3,1)=0.7071067811865475244008444d0/rhol**2d0
     lxyz_arr(1,1,2)=0 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=2 ; lxyz_arr(2,2,2)=1 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=3 ; lxyz_arr(3,3,2)=0
     fac_arr(1,2)=-1.414213562373095048801689d0
     fac_arr(2,2)=-0.7071067811865475244008444d0/rhol**2d0
     fac_arr(3,2)=0.7071067811865475244008444d0/rhol**2d0
     lxyz_arr(1,1,3)=2 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=0 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=1
     fac_arr(1,3)=-0.7071067811865475244008444d0/rhol**2d0
     fac_arr(2,3)=0.7071067811865475244008444d0/rhol**2d0
  else if (l.eq.3 .and. i.eq.1 .and. m.eq.5) then
     nterm_arr(1)=4
     nterm_arr(2)=4
     nterm_arr(3)=4
     lxyz_arr(1,1,1)=1 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=3 ; lxyz_arr(2,2,1)=0 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=2 ; lxyz_arr(3,3,1)=0
     lxyz_arr(1,4,1)=1 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=2
     fac_arr(1,1)=-0.816496580927726032732428d0
     fac_arr(2,1)=0.408248290463863016366214d0/rhol**2d0
     fac_arr(3,1)=0.408248290463863016366214d0/rhol**2d0
     fac_arr(4,1)=-0.816496580927726032732428d0/rhol**2d0
     lxyz_arr(1,1,2)=0 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=2 ; lxyz_arr(2,2,2)=1 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=3 ; lxyz_arr(3,3,2)=0
     lxyz_arr(1,4,2)=0 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=2
     fac_arr(1,2)=-0.816496580927726032732428d0
     fac_arr(2,2)=0.408248290463863016366214d0/rhol**2d0
     fac_arr(3,2)=0.408248290463863016366214d0/rhol**2d0
     fac_arr(4,2)=-0.816496580927726032732428d0/rhol**2d0
     lxyz_arr(1,1,3)=0 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=2 ; lxyz_arr(2,2,3)=0 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=0 ; lxyz_arr(2,3,3)=2 ; lxyz_arr(3,3,3)=1
     lxyz_arr(1,4,3)=0 ; lxyz_arr(2,4,3)=0 ; lxyz_arr(3,4,3)=3
     fac_arr(1,3)=1.632993161855452065464856d0
     fac_arr(2,3)=0.408248290463863016366214d0/rhol**2d0
     fac_arr(3,3)=0.408248290463863016366214d0/rhol**2d0
     fac_arr(4,3)=-0.816496580927726032732428d0/rhol**2d0
  else if (l.eq.3 .and. i.eq.2 .and. m.eq.1) then
     nterm_arr(1)=4
     nterm_arr(2)=6
     nterm_arr(3)=6
     lxyz_arr(1,1,1)=1 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=1
     lxyz_arr(1,2,1)=3 ; lxyz_arr(2,2,1)=1 ; lxyz_arr(3,2,1)=1
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=3 ; lxyz_arr(3,3,1)=1
     lxyz_arr(1,4,1)=1 ; lxyz_arr(2,4,1)=1 ; lxyz_arr(3,4,1)=3
     fac_arr(1,1)=0.7126966450997983591588093d0
     fac_arr(2,1)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(3,1)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(4,1)=-0.3563483225498991795794046d0/rhol**2d0
     lxyz_arr(1,1,2)=2 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=1
     lxyz_arr(1,2,2)=0 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=1
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=0 ; lxyz_arr(3,3,2)=3
     lxyz_arr(1,4,2)=2 ; lxyz_arr(2,4,2)=2 ; lxyz_arr(3,4,2)=1
     lxyz_arr(1,5,2)=0 ; lxyz_arr(2,5,2)=4 ; lxyz_arr(3,5,2)=1
     lxyz_arr(1,6,2)=0 ; lxyz_arr(2,6,2)=2 ; lxyz_arr(3,6,2)=3
     fac_arr(1,2)=0.3563483225498991795794046d0
     fac_arr(2,2)=1.069044967649697538738214d0
     fac_arr(3,2)=0.3563483225498991795794046d0
     fac_arr(4,2)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(5,2)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(6,2)=-0.3563483225498991795794046d0/rhol**2d0
     lxyz_arr(1,1,3)=2 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=0 ; lxyz_arr(2,2,3)=3 ; lxyz_arr(3,2,3)=0
     lxyz_arr(1,3,3)=0 ; lxyz_arr(2,3,3)=1 ; lxyz_arr(3,3,3)=2
     lxyz_arr(1,4,3)=2 ; lxyz_arr(2,4,3)=1 ; lxyz_arr(3,4,3)=2
     lxyz_arr(1,5,3)=0 ; lxyz_arr(2,5,3)=3 ; lxyz_arr(3,5,3)=2
     lxyz_arr(1,6,3)=0 ; lxyz_arr(2,6,3)=1 ; lxyz_arr(3,6,3)=4
     fac_arr(1,3)=0.3563483225498991795794046d0
     fac_arr(2,3)=0.3563483225498991795794046d0
     fac_arr(3,3)=1.069044967649697538738214d0
     fac_arr(4,3)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(5,3)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(6,3)=-0.3563483225498991795794046d0/rhol**2d0
  else if (l.eq.3 .and. i.eq.2 .and. m.eq.2) then
     nterm_arr(1)=6
     nterm_arr(2)=4
     nterm_arr(3)=6
     lxyz_arr(1,1,1)=2 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=1
     lxyz_arr(1,2,1)=0 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=1
     lxyz_arr(1,3,1)=0 ; lxyz_arr(2,3,1)=0 ; lxyz_arr(3,3,1)=3
     lxyz_arr(1,4,1)=4 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=1
     lxyz_arr(1,5,1)=2 ; lxyz_arr(2,5,1)=2 ; lxyz_arr(3,5,1)=1
     lxyz_arr(1,6,1)=2 ; lxyz_arr(2,6,1)=0 ; lxyz_arr(3,6,1)=3
     fac_arr(1,1)=1.069044967649697538738214d0
     fac_arr(2,1)=0.3563483225498991795794046d0
     fac_arr(3,1)=0.3563483225498991795794046d0
     fac_arr(4,1)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(5,1)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(6,1)=-0.3563483225498991795794046d0/rhol**2d0
     lxyz_arr(1,1,2)=1 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=1
     lxyz_arr(1,2,2)=3 ; lxyz_arr(2,2,2)=1 ; lxyz_arr(3,2,2)=1
     lxyz_arr(1,3,2)=1 ; lxyz_arr(2,3,2)=3 ; lxyz_arr(3,3,2)=1
     lxyz_arr(1,4,2)=1 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=3
     fac_arr(1,2)=0.7126966450997983591588093d0
     fac_arr(2,2)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(3,2)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(4,2)=-0.3563483225498991795794046d0/rhol**2d0
     lxyz_arr(1,1,3)=3 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=1 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=0
     lxyz_arr(1,3,3)=1 ; lxyz_arr(2,3,3)=0 ; lxyz_arr(3,3,3)=2
     lxyz_arr(1,4,3)=3 ; lxyz_arr(2,4,3)=0 ; lxyz_arr(3,4,3)=2
     lxyz_arr(1,5,3)=1 ; lxyz_arr(2,5,3)=2 ; lxyz_arr(3,5,3)=2
     lxyz_arr(1,6,3)=1 ; lxyz_arr(2,6,3)=0 ; lxyz_arr(3,6,3)=4
     fac_arr(1,3)=0.3563483225498991795794046d0
     fac_arr(2,3)=0.3563483225498991795794046d0
     fac_arr(3,3)=1.069044967649697538738214d0
     fac_arr(4,3)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(5,3)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(6,3)=-0.3563483225498991795794046d0/rhol**2d0
  else if (l.eq.3 .and. i.eq.2 .and. m.eq.3) then
     nterm_arr(1)=6
     nterm_arr(2)=6
     nterm_arr(3)=4
     lxyz_arr(1,1,1)=2 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=0 ; lxyz_arr(2,2,1)=3 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=0 ; lxyz_arr(2,3,1)=1 ; lxyz_arr(3,3,1)=2
     lxyz_arr(1,4,1)=4 ; lxyz_arr(2,4,1)=1 ; lxyz_arr(3,4,1)=0
     lxyz_arr(1,5,1)=2 ; lxyz_arr(2,5,1)=3 ; lxyz_arr(3,5,1)=0
     lxyz_arr(1,6,1)=2 ; lxyz_arr(2,6,1)=1 ; lxyz_arr(3,6,1)=2
     fac_arr(1,1)=1.069044967649697538738214d0
     fac_arr(2,1)=0.3563483225498991795794046d0
     fac_arr(3,1)=0.3563483225498991795794046d0
     fac_arr(4,1)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(5,1)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(6,1)=-0.3563483225498991795794046d0/rhol**2d0
     lxyz_arr(1,1,2)=3 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=1 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=1 ; lxyz_arr(2,3,2)=0 ; lxyz_arr(3,3,2)=2
     lxyz_arr(1,4,2)=3 ; lxyz_arr(2,4,2)=2 ; lxyz_arr(3,4,2)=0
     lxyz_arr(1,5,2)=1 ; lxyz_arr(2,5,2)=4 ; lxyz_arr(3,5,2)=0
     lxyz_arr(1,6,2)=1 ; lxyz_arr(2,6,2)=2 ; lxyz_arr(3,6,2)=2
     fac_arr(1,2)=0.3563483225498991795794046d0
     fac_arr(2,2)=1.069044967649697538738214d0
     fac_arr(3,2)=0.3563483225498991795794046d0
     fac_arr(4,2)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(5,2)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(6,2)=-0.3563483225498991795794046d0/rhol**2d0
     lxyz_arr(1,1,3)=1 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=3 ; lxyz_arr(2,2,3)=1 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=1 ; lxyz_arr(2,3,3)=3 ; lxyz_arr(3,3,3)=1
     lxyz_arr(1,4,3)=1 ; lxyz_arr(2,4,3)=1 ; lxyz_arr(3,4,3)=3
     fac_arr(1,3)=0.7126966450997983591588093d0
     fac_arr(2,3)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(3,3)=-0.3563483225498991795794046d0/rhol**2d0
     fac_arr(4,3)=-0.3563483225498991795794046d0/rhol**2d0
  else if (l.eq.3 .and. i.eq.2 .and. m.eq.4) then
     nterm_arr(1)=6
     nterm_arr(2)=6
     nterm_arr(3)=6
     lxyz_arr(1,1,1)=3 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=1 ; lxyz_arr(2,2,1)=0 ; lxyz_arr(3,2,1)=2
     lxyz_arr(1,3,1)=5 ; lxyz_arr(2,3,1)=0 ; lxyz_arr(3,3,1)=0
     lxyz_arr(1,4,1)=1 ; lxyz_arr(2,4,1)=4 ; lxyz_arr(3,4,1)=0
     lxyz_arr(1,5,1)=3 ; lxyz_arr(2,5,1)=0 ; lxyz_arr(3,5,1)=2
     lxyz_arr(1,6,1)=1 ; lxyz_arr(2,6,1)=2 ; lxyz_arr(3,6,1)=2
     fac_arr(1,1)=0.7126966450997983591588093d0
     fac_arr(2,1)=0.3563483225498991795794046d0
     fac_arr(3,1)=-0.1781741612749495897897023d0/rhol**2d0
     fac_arr(4,1)=0.1781741612749495897897023d0/rhol**2d0
     fac_arr(5,1)=-0.1781741612749495897897023d0/rhol**2d0
     fac_arr(6,1)=0.1781741612749495897897023d0/rhol**2d0
     lxyz_arr(1,1,2)=0 ; lxyz_arr(2,1,2)=3 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=0 ; lxyz_arr(2,2,2)=1 ; lxyz_arr(3,2,2)=2
     lxyz_arr(1,3,2)=4 ; lxyz_arr(2,3,2)=1 ; lxyz_arr(3,3,2)=0
     lxyz_arr(1,4,2)=0 ; lxyz_arr(2,4,2)=5 ; lxyz_arr(3,4,2)=0
     lxyz_arr(1,5,2)=2 ; lxyz_arr(2,5,2)=1 ; lxyz_arr(3,5,2)=2
     lxyz_arr(1,6,2)=0 ; lxyz_arr(2,6,2)=3 ; lxyz_arr(3,6,2)=2
     fac_arr(1,2)=-0.7126966450997983591588093d0
     fac_arr(2,2)=-0.3563483225498991795794046d0
     fac_arr(3,2)=-0.1781741612749495897897023d0/rhol**2d0
     fac_arr(4,2)=0.1781741612749495897897023d0/rhol**2d0
     fac_arr(5,2)=-0.1781741612749495897897023d0/rhol**2d0
     fac_arr(6,2)=0.1781741612749495897897023d0/rhol**2d0
     lxyz_arr(1,1,3)=2 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=0 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=4 ; lxyz_arr(2,3,3)=0 ; lxyz_arr(3,3,3)=1
     lxyz_arr(1,4,3)=0 ; lxyz_arr(2,4,3)=4 ; lxyz_arr(3,4,3)=1
     lxyz_arr(1,5,3)=2 ; lxyz_arr(2,5,3)=0 ; lxyz_arr(3,5,3)=3
     lxyz_arr(1,6,3)=0 ; lxyz_arr(2,6,3)=2 ; lxyz_arr(3,6,3)=3
     fac_arr(1,3)=0.3563483225498991795794046d0
     fac_arr(2,3)=-0.3563483225498991795794046d0
     fac_arr(3,3)=-0.1781741612749495897897023d0/rhol**2d0
     fac_arr(4,3)=0.1781741612749495897897023d0/rhol**2d0
     fac_arr(5,3)=-0.1781741612749495897897023d0/rhol**2d0
     fac_arr(6,3)=0.1781741612749495897897023d0/rhol**2d0
  else if (l.eq.3 .and. i.eq.2 .and. m.eq.5) then
     nterm_arr(1)=9
     nterm_arr(2)=9
     nterm_arr(3)=9
     lxyz_arr(1,1,1)=3 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=1 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=0 ; lxyz_arr(3,3,1)=2
     lxyz_arr(1,4,1)=5 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=0
     lxyz_arr(1,5,1)=3 ; lxyz_arr(2,5,1)=2 ; lxyz_arr(3,5,1)=0
     lxyz_arr(1,6,1)=1 ; lxyz_arr(2,6,1)=4 ; lxyz_arr(3,6,1)=0
     lxyz_arr(1,7,1)=3 ; lxyz_arr(2,7,1)=0 ; lxyz_arr(3,7,1)=2
     lxyz_arr(1,8,1)=1 ; lxyz_arr(2,8,1)=2 ; lxyz_arr(3,8,1)=2
     lxyz_arr(1,9,1)=1 ; lxyz_arr(2,9,1)=0 ; lxyz_arr(3,9,1)=4
     fac_arr(1,1)=-0.4114755998989117606962519d0
     fac_arr(2,1)=-0.4114755998989117606962519d0
     fac_arr(3,1)=0.205737799949455880348126d0
     fac_arr(4,1)=0.102868899974727940174063d0/rhol**2d0
     fac_arr(5,1)=0.205737799949455880348126d0/rhol**2d0
     fac_arr(6,1)=0.102868899974727940174063d0/rhol**2d0
     fac_arr(7,1)=-0.102868899974727940174063d0/rhol**2d0
     fac_arr(8,1)=-0.102868899974727940174063d0/rhol**2d0
     fac_arr(9,1)=-0.205737799949455880348126d0/rhol**2d0
     lxyz_arr(1,1,2)=2 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=0 ; lxyz_arr(2,2,2)=3 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=1 ; lxyz_arr(3,3,2)=2
     lxyz_arr(1,4,2)=4 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=0
     lxyz_arr(1,5,2)=2 ; lxyz_arr(2,5,2)=3 ; lxyz_arr(3,5,2)=0
     lxyz_arr(1,6,2)=0 ; lxyz_arr(2,6,2)=5 ; lxyz_arr(3,6,2)=0
     lxyz_arr(1,7,2)=2 ; lxyz_arr(2,7,2)=1 ; lxyz_arr(3,7,2)=2
     lxyz_arr(1,8,2)=0 ; lxyz_arr(2,8,2)=3 ; lxyz_arr(3,8,2)=2
     lxyz_arr(1,9,2)=0 ; lxyz_arr(2,9,2)=1 ; lxyz_arr(3,9,2)=4
     fac_arr(1,2)=-0.4114755998989117606962519d0
     fac_arr(2,2)=-0.4114755998989117606962519d0
     fac_arr(3,2)=0.205737799949455880348126d0
     fac_arr(4,2)=0.102868899974727940174063d0/rhol**2d0
     fac_arr(5,2)=0.205737799949455880348126d0/rhol**2d0
     fac_arr(6,2)=0.102868899974727940174063d0/rhol**2d0
     fac_arr(7,2)=-0.102868899974727940174063d0/rhol**2d0
     fac_arr(8,2)=-0.102868899974727940174063d0/rhol**2d0
     fac_arr(9,2)=-0.205737799949455880348126d0/rhol**2d0
     lxyz_arr(1,1,3)=2 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=0 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=0 ; lxyz_arr(2,3,3)=0 ; lxyz_arr(3,3,3)=3
     lxyz_arr(1,4,3)=4 ; lxyz_arr(2,4,3)=0 ; lxyz_arr(3,4,3)=1
     lxyz_arr(1,5,3)=2 ; lxyz_arr(2,5,3)=2 ; lxyz_arr(3,5,3)=1
     lxyz_arr(1,6,3)=0 ; lxyz_arr(2,6,3)=4 ; lxyz_arr(3,6,3)=1
     lxyz_arr(1,7,3)=2 ; lxyz_arr(2,7,3)=0 ; lxyz_arr(3,7,3)=3
     lxyz_arr(1,8,3)=0 ; lxyz_arr(2,8,3)=2 ; lxyz_arr(3,8,3)=3
     lxyz_arr(1,9,3)=0 ; lxyz_arr(2,9,3)=0 ; lxyz_arr(3,9,3)=5
     fac_arr(1,3)=0.205737799949455880348126d0
     fac_arr(2,3)=0.205737799949455880348126d0
     fac_arr(3,3)=0.8229511997978235213925038d0
     fac_arr(4,3)=0.102868899974727940174063d0/rhol**2d0
     fac_arr(5,3)=0.205737799949455880348126d0/rhol**2d0
     fac_arr(6,3)=0.102868899974727940174063d0/rhol**2d0
     fac_arr(7,3)=-0.102868899974727940174063d0/rhol**2d0
     fac_arr(8,3)=-0.102868899974727940174063d0/rhol**2d0
     fac_arr(9,3)=-0.205737799949455880348126d0/rhol**2d0
  else if (l.eq.3 .and. i.eq.3 .and. m.eq.1) then
     nterm_arr(1)=9
     nterm_arr(2)=12
     nterm_arr(3)=12
     lxyz_arr(1,1,1)=3 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=1
     lxyz_arr(1,2,1)=1 ; lxyz_arr(2,2,1)=3 ; lxyz_arr(3,2,1)=1
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=1 ; lxyz_arr(3,3,1)=3
     lxyz_arr(1,4,1)=5 ; lxyz_arr(2,4,1)=1 ; lxyz_arr(3,4,1)=1
     lxyz_arr(1,5,1)=3 ; lxyz_arr(2,5,1)=3 ; lxyz_arr(3,5,1)=1
     lxyz_arr(1,6,1)=1 ; lxyz_arr(2,6,1)=5 ; lxyz_arr(3,6,1)=1
     lxyz_arr(1,7,1)=3 ; lxyz_arr(2,7,1)=1 ; lxyz_arr(3,7,1)=3
     lxyz_arr(1,8,1)=1 ; lxyz_arr(2,8,1)=3 ; lxyz_arr(3,8,1)=3
     lxyz_arr(1,9,1)=1 ; lxyz_arr(2,9,1)=1 ; lxyz_arr(3,9,1)=5
     fac_arr(1,1)=0.2383947500094262395810797d0
     fac_arr(2,1)=0.2383947500094262395810797d0
     fac_arr(3,1)=0.2383947500094262395810797d0
     fac_arr(4,1)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(5,1)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(6,1)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(7,1)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(8,1)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(9,1)=-0.05959868750235655989526993d0/rhol**2d0
     lxyz_arr(1,1,2)=4 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=1
     lxyz_arr(1,2,2)=2 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=1
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=4 ; lxyz_arr(3,3,2)=1
     lxyz_arr(1,4,2)=2 ; lxyz_arr(2,4,2)=0 ; lxyz_arr(3,4,2)=3
     lxyz_arr(1,5,2)=0 ; lxyz_arr(2,5,2)=2 ; lxyz_arr(3,5,2)=3
     lxyz_arr(1,6,2)=0 ; lxyz_arr(2,6,2)=0 ; lxyz_arr(3,6,2)=5
     lxyz_arr(1,7,2)=4 ; lxyz_arr(2,7,2)=2 ; lxyz_arr(3,7,2)=1
     lxyz_arr(1,8,2)=2 ; lxyz_arr(2,8,2)=4 ; lxyz_arr(3,8,2)=1
     lxyz_arr(1,9,2)=0 ; lxyz_arr(2,9,2)=6 ; lxyz_arr(3,9,2)=1
     lxyz_arr(1,10,2)=2 ; lxyz_arr(2,10,2)=2 ; lxyz_arr(3,10,2)=3
     lxyz_arr(1,11,2)=0 ; lxyz_arr(2,11,2)=4 ; lxyz_arr(3,11,2)=3
     lxyz_arr(1,12,2)=0 ; lxyz_arr(2,12,2)=2 ; lxyz_arr(3,12,2)=5
     fac_arr(1,2)=0.05959868750235655989526993d0
     fac_arr(2,2)=0.3575921250141393593716196d0
     fac_arr(3,2)=0.2979934375117827994763496d0
     fac_arr(4,2)=0.1191973750047131197905399d0
     fac_arr(5,2)=0.3575921250141393593716196d0
     fac_arr(6,2)=0.05959868750235655989526993d0
     fac_arr(7,2)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(8,2)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(9,2)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(10,2)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(11,2)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(12,2)=-0.05959868750235655989526993d0/rhol**2d0
     lxyz_arr(1,1,3)=4 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=2 ; lxyz_arr(2,2,3)=3 ; lxyz_arr(3,2,3)=0
     lxyz_arr(1,3,3)=0 ; lxyz_arr(2,3,3)=5 ; lxyz_arr(3,3,3)=0
     lxyz_arr(1,4,3)=2 ; lxyz_arr(2,4,3)=1 ; lxyz_arr(3,4,3)=2
     lxyz_arr(1,5,3)=0 ; lxyz_arr(2,5,3)=3 ; lxyz_arr(3,5,3)=2
     lxyz_arr(1,6,3)=0 ; lxyz_arr(2,6,3)=1 ; lxyz_arr(3,6,3)=4
     lxyz_arr(1,7,3)=4 ; lxyz_arr(2,7,3)=1 ; lxyz_arr(3,7,3)=2
     lxyz_arr(1,8,3)=2 ; lxyz_arr(2,8,3)=3 ; lxyz_arr(3,8,3)=2
     lxyz_arr(1,9,3)=0 ; lxyz_arr(2,9,3)=5 ; lxyz_arr(3,9,3)=2
     lxyz_arr(1,10,3)=2 ; lxyz_arr(2,10,3)=1 ; lxyz_arr(3,10,3)=4
     lxyz_arr(1,11,3)=0 ; lxyz_arr(2,11,3)=3 ; lxyz_arr(3,11,3)=4
     lxyz_arr(1,12,3)=0 ; lxyz_arr(2,12,3)=1 ; lxyz_arr(3,12,3)=6
     fac_arr(1,3)=0.05959868750235655989526993d0
     fac_arr(2,3)=0.1191973750047131197905399d0
     fac_arr(3,3)=0.05959868750235655989526993d0
     fac_arr(4,3)=0.3575921250141393593716196d0
     fac_arr(5,3)=0.3575921250141393593716196d0
     fac_arr(6,3)=0.2979934375117827994763496d0
     fac_arr(7,3)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(8,3)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(9,3)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(10,3)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(11,3)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(12,3)=-0.05959868750235655989526993d0/rhol**2d0
  else if (l.eq.3 .and. i.eq.3 .and. m.eq.2) then
     nterm_arr(1)=12
     nterm_arr(2)=9
     nterm_arr(3)=12
     lxyz_arr(1,1,1)=4 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=1
     lxyz_arr(1,2,1)=2 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=1
     lxyz_arr(1,3,1)=0 ; lxyz_arr(2,3,1)=4 ; lxyz_arr(3,3,1)=1
     lxyz_arr(1,4,1)=2 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=3
     lxyz_arr(1,5,1)=0 ; lxyz_arr(2,5,1)=2 ; lxyz_arr(3,5,1)=3
     lxyz_arr(1,6,1)=0 ; lxyz_arr(2,6,1)=0 ; lxyz_arr(3,6,1)=5
     lxyz_arr(1,7,1)=6 ; lxyz_arr(2,7,1)=0 ; lxyz_arr(3,7,1)=1
     lxyz_arr(1,8,1)=4 ; lxyz_arr(2,8,1)=2 ; lxyz_arr(3,8,1)=1
     lxyz_arr(1,9,1)=2 ; lxyz_arr(2,9,1)=4 ; lxyz_arr(3,9,1)=1
     lxyz_arr(1,10,1)=4 ; lxyz_arr(2,10,1)=0 ; lxyz_arr(3,10,1)=3
     lxyz_arr(1,11,1)=2 ; lxyz_arr(2,11,1)=2 ; lxyz_arr(3,11,1)=3
     lxyz_arr(1,12,1)=2 ; lxyz_arr(2,12,1)=0 ; lxyz_arr(3,12,1)=5
     fac_arr(1,1)=0.2979934375117827994763496d0
     fac_arr(2,1)=0.3575921250141393593716196d0
     fac_arr(3,1)=0.05959868750235655989526993d0
     fac_arr(4,1)=0.3575921250141393593716196d0
     fac_arr(5,1)=0.1191973750047131197905399d0
     fac_arr(6,1)=0.05959868750235655989526993d0
     fac_arr(7,1)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(8,1)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(9,1)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(10,1)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(11,1)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(12,1)=-0.05959868750235655989526993d0/rhol**2d0
     lxyz_arr(1,1,2)=3 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=1
     lxyz_arr(1,2,2)=1 ; lxyz_arr(2,2,2)=3 ; lxyz_arr(3,2,2)=1
     lxyz_arr(1,3,2)=1 ; lxyz_arr(2,3,2)=1 ; lxyz_arr(3,3,2)=3
     lxyz_arr(1,4,2)=5 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=1
     lxyz_arr(1,5,2)=3 ; lxyz_arr(2,5,2)=3 ; lxyz_arr(3,5,2)=1
     lxyz_arr(1,6,2)=1 ; lxyz_arr(2,6,2)=5 ; lxyz_arr(3,6,2)=1
     lxyz_arr(1,7,2)=3 ; lxyz_arr(2,7,2)=1 ; lxyz_arr(3,7,2)=3
     lxyz_arr(1,8,2)=1 ; lxyz_arr(2,8,2)=3 ; lxyz_arr(3,8,2)=3
     lxyz_arr(1,9,2)=1 ; lxyz_arr(2,9,2)=1 ; lxyz_arr(3,9,2)=5
     fac_arr(1,2)=0.2383947500094262395810797d0
     fac_arr(2,2)=0.2383947500094262395810797d0
     fac_arr(3,2)=0.2383947500094262395810797d0
     fac_arr(4,2)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(5,2)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(6,2)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(7,2)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(8,2)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(9,2)=-0.05959868750235655989526993d0/rhol**2d0
     lxyz_arr(1,1,3)=5 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=3 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=0
     lxyz_arr(1,3,3)=1 ; lxyz_arr(2,3,3)=4 ; lxyz_arr(3,3,3)=0
     lxyz_arr(1,4,3)=3 ; lxyz_arr(2,4,3)=0 ; lxyz_arr(3,4,3)=2
     lxyz_arr(1,5,3)=1 ; lxyz_arr(2,5,3)=2 ; lxyz_arr(3,5,3)=2
     lxyz_arr(1,6,3)=1 ; lxyz_arr(2,6,3)=0 ; lxyz_arr(3,6,3)=4
     lxyz_arr(1,7,3)=5 ; lxyz_arr(2,7,3)=0 ; lxyz_arr(3,7,3)=2
     lxyz_arr(1,8,3)=3 ; lxyz_arr(2,8,3)=2 ; lxyz_arr(3,8,3)=2
     lxyz_arr(1,9,3)=1 ; lxyz_arr(2,9,3)=4 ; lxyz_arr(3,9,3)=2
     lxyz_arr(1,10,3)=3 ; lxyz_arr(2,10,3)=0 ; lxyz_arr(3,10,3)=4
     lxyz_arr(1,11,3)=1 ; lxyz_arr(2,11,3)=2 ; lxyz_arr(3,11,3)=4
     lxyz_arr(1,12,3)=1 ; lxyz_arr(2,12,3)=0 ; lxyz_arr(3,12,3)=6
     fac_arr(1,3)=0.05959868750235655989526993d0
     fac_arr(2,3)=0.1191973750047131197905399d0
     fac_arr(3,3)=0.05959868750235655989526993d0
     fac_arr(4,3)=0.3575921250141393593716196d0
     fac_arr(5,3)=0.3575921250141393593716196d0
     fac_arr(6,3)=0.2979934375117827994763496d0
     fac_arr(7,3)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(8,3)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(9,3)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(10,3)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(11,3)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(12,3)=-0.05959868750235655989526993d0/rhol**2d0
  else if (l.eq.3 .and. i.eq.3 .and. m.eq.3) then
     nterm_arr(1)=12
     nterm_arr(2)=12
     nterm_arr(3)=9
     lxyz_arr(1,1,1)=4 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=2 ; lxyz_arr(2,2,1)=3 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=0 ; lxyz_arr(2,3,1)=5 ; lxyz_arr(3,3,1)=0
     lxyz_arr(1,4,1)=2 ; lxyz_arr(2,4,1)=1 ; lxyz_arr(3,4,1)=2
     lxyz_arr(1,5,1)=0 ; lxyz_arr(2,5,1)=3 ; lxyz_arr(3,5,1)=2
     lxyz_arr(1,6,1)=0 ; lxyz_arr(2,6,1)=1 ; lxyz_arr(3,6,1)=4
     lxyz_arr(1,7,1)=6 ; lxyz_arr(2,7,1)=1 ; lxyz_arr(3,7,1)=0
     lxyz_arr(1,8,1)=4 ; lxyz_arr(2,8,1)=3 ; lxyz_arr(3,8,1)=0
     lxyz_arr(1,9,1)=2 ; lxyz_arr(2,9,1)=5 ; lxyz_arr(3,9,1)=0
     lxyz_arr(1,10,1)=4 ; lxyz_arr(2,10,1)=1 ; lxyz_arr(3,10,1)=2
     lxyz_arr(1,11,1)=2 ; lxyz_arr(2,11,1)=3 ; lxyz_arr(3,11,1)=2
     lxyz_arr(1,12,1)=2 ; lxyz_arr(2,12,1)=1 ; lxyz_arr(3,12,1)=4
     fac_arr(1,1)=0.2979934375117827994763496d0
     fac_arr(2,1)=0.3575921250141393593716196d0
     fac_arr(3,1)=0.05959868750235655989526993d0
     fac_arr(4,1)=0.3575921250141393593716196d0
     fac_arr(5,1)=0.1191973750047131197905399d0
     fac_arr(6,1)=0.05959868750235655989526993d0
     fac_arr(7,1)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(8,1)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(9,1)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(10,1)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(11,1)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(12,1)=-0.05959868750235655989526993d0/rhol**2d0
     lxyz_arr(1,1,2)=5 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=3 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=1 ; lxyz_arr(2,3,2)=4 ; lxyz_arr(3,3,2)=0
     lxyz_arr(1,4,2)=3 ; lxyz_arr(2,4,2)=0 ; lxyz_arr(3,4,2)=2
     lxyz_arr(1,5,2)=1 ; lxyz_arr(2,5,2)=2 ; lxyz_arr(3,5,2)=2
     lxyz_arr(1,6,2)=1 ; lxyz_arr(2,6,2)=0 ; lxyz_arr(3,6,2)=4
     lxyz_arr(1,7,2)=5 ; lxyz_arr(2,7,2)=2 ; lxyz_arr(3,7,2)=0
     lxyz_arr(1,8,2)=3 ; lxyz_arr(2,8,2)=4 ; lxyz_arr(3,8,2)=0
     lxyz_arr(1,9,2)=1 ; lxyz_arr(2,9,2)=6 ; lxyz_arr(3,9,2)=0
     lxyz_arr(1,10,2)=3 ; lxyz_arr(2,10,2)=2 ; lxyz_arr(3,10,2)=2
     lxyz_arr(1,11,2)=1 ; lxyz_arr(2,11,2)=4 ; lxyz_arr(3,11,2)=2
     lxyz_arr(1,12,2)=1 ; lxyz_arr(2,12,2)=2 ; lxyz_arr(3,12,2)=4
     fac_arr(1,2)=0.05959868750235655989526993d0
     fac_arr(2,2)=0.3575921250141393593716196d0
     fac_arr(3,2)=0.2979934375117827994763496d0
     fac_arr(4,2)=0.1191973750047131197905399d0
     fac_arr(5,2)=0.3575921250141393593716196d0
     fac_arr(6,2)=0.05959868750235655989526993d0
     fac_arr(7,2)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(8,2)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(9,2)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(10,2)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(11,2)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(12,2)=-0.05959868750235655989526993d0/rhol**2d0
     lxyz_arr(1,1,3)=3 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=1 ; lxyz_arr(2,2,3)=3 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=1 ; lxyz_arr(2,3,3)=1 ; lxyz_arr(3,3,3)=3
     lxyz_arr(1,4,3)=5 ; lxyz_arr(2,4,3)=1 ; lxyz_arr(3,4,3)=1
     lxyz_arr(1,5,3)=3 ; lxyz_arr(2,5,3)=3 ; lxyz_arr(3,5,3)=1
     lxyz_arr(1,6,3)=1 ; lxyz_arr(2,6,3)=5 ; lxyz_arr(3,6,3)=1
     lxyz_arr(1,7,3)=3 ; lxyz_arr(2,7,3)=1 ; lxyz_arr(3,7,3)=3
     lxyz_arr(1,8,3)=1 ; lxyz_arr(2,8,3)=3 ; lxyz_arr(3,8,3)=3
     lxyz_arr(1,9,3)=1 ; lxyz_arr(2,9,3)=1 ; lxyz_arr(3,9,3)=5
     fac_arr(1,3)=0.2383947500094262395810797d0
     fac_arr(2,3)=0.2383947500094262395810797d0
     fac_arr(3,3)=0.2383947500094262395810797d0
     fac_arr(4,3)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(5,3)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(6,3)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(7,3)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(8,3)=-0.1191973750047131197905399d0/rhol**2d0
     fac_arr(9,3)=-0.05959868750235655989526993d0/rhol**2d0
  else if (l.eq.3 .and. i.eq.3 .and. m.eq.4) then
     nterm_arr(1)=13
     nterm_arr(2)=13
     nterm_arr(3)=12
     lxyz_arr(1,1,1)=5 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=3 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=4 ; lxyz_arr(3,3,1)=0
     lxyz_arr(1,4,1)=3 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=2
     lxyz_arr(1,5,1)=1 ; lxyz_arr(2,5,1)=0 ; lxyz_arr(3,5,1)=4
     lxyz_arr(1,6,1)=7 ; lxyz_arr(2,6,1)=0 ; lxyz_arr(3,6,1)=0
     lxyz_arr(1,7,1)=5 ; lxyz_arr(2,7,1)=2 ; lxyz_arr(3,7,1)=0
     lxyz_arr(1,8,1)=3 ; lxyz_arr(2,8,1)=4 ; lxyz_arr(3,8,1)=0
     lxyz_arr(1,9,1)=1 ; lxyz_arr(2,9,1)=6 ; lxyz_arr(3,9,1)=0
     lxyz_arr(1,10,1)=5 ; lxyz_arr(2,10,1)=0 ; lxyz_arr(3,10,1)=2
     lxyz_arr(1,11,1)=1 ; lxyz_arr(2,11,1)=4 ; lxyz_arr(3,11,1)=2
     lxyz_arr(1,12,1)=3 ; lxyz_arr(2,12,1)=0 ; lxyz_arr(3,12,1)=4
     lxyz_arr(1,13,1)=1 ; lxyz_arr(2,13,1)=2 ; lxyz_arr(3,13,1)=4
     fac_arr(1,1)=0.1787960625070696796858098d0
     fac_arr(2,1)=0.1191973750047131197905399d0
     fac_arr(3,1)=-0.05959868750235655989526993d0
     fac_arr(4,1)=0.2383947500094262395810797d0
     fac_arr(5,1)=0.05959868750235655989526993d0
     fac_arr(6,1)=-0.02979934375117827994763496d0/rhol**2d0
     fac_arr(7,1)=-0.02979934375117827994763496d0/rhol**2d0
     fac_arr(8,1)=0.02979934375117827994763496d0/rhol**2d0
     fac_arr(9,1)=0.02979934375117827994763496d0/rhol**2d0
     fac_arr(10,1)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(11,1)=0.05959868750235655989526993d0/rhol**2d0
     fac_arr(12,1)=-0.02979934375117827994763496d0/rhol**2d0
     fac_arr(13,1)=0.02979934375117827994763496d0/rhol**2d0
     lxyz_arr(1,1,2)=4 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=2 ; lxyz_arr(2,2,2)=3 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=5 ; lxyz_arr(3,3,2)=0
     lxyz_arr(1,4,2)=0 ; lxyz_arr(2,4,2)=3 ; lxyz_arr(3,4,2)=2
     lxyz_arr(1,5,2)=0 ; lxyz_arr(2,5,2)=1 ; lxyz_arr(3,5,2)=4
     lxyz_arr(1,6,2)=6 ; lxyz_arr(2,6,2)=1 ; lxyz_arr(3,6,2)=0
     lxyz_arr(1,7,2)=4 ; lxyz_arr(2,7,2)=3 ; lxyz_arr(3,7,2)=0
     lxyz_arr(1,8,2)=2 ; lxyz_arr(2,8,2)=5 ; lxyz_arr(3,8,2)=0
     lxyz_arr(1,9,2)=0 ; lxyz_arr(2,9,2)=7 ; lxyz_arr(3,9,2)=0
     lxyz_arr(1,10,2)=4 ; lxyz_arr(2,10,2)=1 ; lxyz_arr(3,10,2)=2
     lxyz_arr(1,11,2)=0 ; lxyz_arr(2,11,2)=5 ; lxyz_arr(3,11,2)=2
     lxyz_arr(1,12,2)=2 ; lxyz_arr(2,12,2)=1 ; lxyz_arr(3,12,2)=4
     lxyz_arr(1,13,2)=0 ; lxyz_arr(2,13,2)=3 ; lxyz_arr(3,13,2)=4
     fac_arr(1,2)=0.05959868750235655989526993d0
     fac_arr(2,2)=-0.1191973750047131197905399d0
     fac_arr(3,2)=-0.1787960625070696796858098d0
     fac_arr(4,2)=-0.2383947500094262395810797d0
     fac_arr(5,2)=-0.05959868750235655989526993d0
     fac_arr(6,2)=-0.02979934375117827994763496d0/rhol**2d0
     fac_arr(7,2)=-0.02979934375117827994763496d0/rhol**2d0
     fac_arr(8,2)=0.02979934375117827994763496d0/rhol**2d0
     fac_arr(9,2)=0.02979934375117827994763496d0/rhol**2d0
     fac_arr(10,2)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(11,2)=0.05959868750235655989526993d0/rhol**2d0
     fac_arr(12,2)=-0.02979934375117827994763496d0/rhol**2d0
     fac_arr(13,2)=0.02979934375117827994763496d0/rhol**2d0
     lxyz_arr(1,1,3)=4 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=0 ; lxyz_arr(2,2,3)=4 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=2 ; lxyz_arr(2,3,3)=0 ; lxyz_arr(3,3,3)=3
     lxyz_arr(1,4,3)=0 ; lxyz_arr(2,4,3)=2 ; lxyz_arr(3,4,3)=3
     lxyz_arr(1,5,3)=6 ; lxyz_arr(2,5,3)=0 ; lxyz_arr(3,5,3)=1
     lxyz_arr(1,6,3)=4 ; lxyz_arr(2,6,3)=2 ; lxyz_arr(3,6,3)=1
     lxyz_arr(1,7,3)=2 ; lxyz_arr(2,7,3)=4 ; lxyz_arr(3,7,3)=1
     lxyz_arr(1,8,3)=0 ; lxyz_arr(2,8,3)=6 ; lxyz_arr(3,8,3)=1
     lxyz_arr(1,9,3)=4 ; lxyz_arr(2,9,3)=0 ; lxyz_arr(3,9,3)=3
     lxyz_arr(1,10,3)=0 ; lxyz_arr(2,10,3)=4 ; lxyz_arr(3,10,3)=3
     lxyz_arr(1,11,3)=2 ; lxyz_arr(2,11,3)=0 ; lxyz_arr(3,11,3)=5
     lxyz_arr(1,12,3)=0 ; lxyz_arr(2,12,3)=2 ; lxyz_arr(3,12,3)=5
     fac_arr(1,3)=0.1191973750047131197905399d0
     fac_arr(2,3)=-0.1191973750047131197905399d0
     fac_arr(3,3)=0.1191973750047131197905399d0
     fac_arr(4,3)=-0.1191973750047131197905399d0
     fac_arr(5,3)=-0.02979934375117827994763496d0/rhol**2d0
     fac_arr(6,3)=-0.02979934375117827994763496d0/rhol**2d0
     fac_arr(7,3)=0.02979934375117827994763496d0/rhol**2d0
     fac_arr(8,3)=0.02979934375117827994763496d0/rhol**2d0
     fac_arr(9,3)=-0.05959868750235655989526993d0/rhol**2d0
     fac_arr(10,3)=0.05959868750235655989526993d0/rhol**2d0
     fac_arr(11,3)=-0.02979934375117827994763496d0/rhol**2d0
     fac_arr(12,3)=0.02979934375117827994763496d0/rhol**2d0
  else if (l.eq.3 .and. i.eq.3 .and. m.eq.5) then
     nterm_arr(1)=11
     nterm_arr(2)=11
     nterm_arr(3)=10
     lxyz_arr(1,1,1)=5 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=3 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=4 ; lxyz_arr(3,3,1)=0
     lxyz_arr(1,4,1)=1 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=4
     lxyz_arr(1,5,1)=7 ; lxyz_arr(2,5,1)=0 ; lxyz_arr(3,5,1)=0
     lxyz_arr(1,6,1)=5 ; lxyz_arr(2,6,1)=2 ; lxyz_arr(3,6,1)=0
     lxyz_arr(1,7,1)=3 ; lxyz_arr(2,7,1)=4 ; lxyz_arr(3,7,1)=0
     lxyz_arr(1,8,1)=1 ; lxyz_arr(2,8,1)=6 ; lxyz_arr(3,8,1)=0
     lxyz_arr(1,9,1)=3 ; lxyz_arr(2,9,1)=0 ; lxyz_arr(3,9,1)=4
     lxyz_arr(1,10,1)=1 ; lxyz_arr(2,10,1)=2 ; lxyz_arr(3,10,1)=4
     lxyz_arr(1,11,1)=1 ; lxyz_arr(2,11,1)=0 ; lxyz_arr(3,11,1)=6
     fac_arr(1,1)=-0.1032279548185018340124748d0
     fac_arr(2,1)=-0.2064559096370036680249495d0
     fac_arr(3,1)=-0.1032279548185018340124748d0
     fac_arr(4,1)=0.1032279548185018340124748d0
     fac_arr(5,1)=0.01720465913641697233541246d0/rhol**2d0
     fac_arr(6,1)=0.05161397740925091700623738d0/rhol**2d0
     fac_arr(7,1)=0.05161397740925091700623738d0/rhol**2d0
     fac_arr(8,1)=0.01720465913641697233541246d0/rhol**2d0
     fac_arr(9,1)=-0.05161397740925091700623738d0/rhol**2d0
     fac_arr(10,1)=-0.05161397740925091700623738d0/rhol**2d0
     fac_arr(11,1)=-0.03440931827283394467082492d0/rhol**2d0
     lxyz_arr(1,1,2)=4 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=2 ; lxyz_arr(2,2,2)=3 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=5 ; lxyz_arr(3,3,2)=0
     lxyz_arr(1,4,2)=0 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=4
     lxyz_arr(1,5,2)=6 ; lxyz_arr(2,5,2)=1 ; lxyz_arr(3,5,2)=0
     lxyz_arr(1,6,2)=4 ; lxyz_arr(2,6,2)=3 ; lxyz_arr(3,6,2)=0
     lxyz_arr(1,7,2)=2 ; lxyz_arr(2,7,2)=5 ; lxyz_arr(3,7,2)=0
     lxyz_arr(1,8,2)=0 ; lxyz_arr(2,8,2)=7 ; lxyz_arr(3,8,2)=0
     lxyz_arr(1,9,2)=2 ; lxyz_arr(2,9,2)=1 ; lxyz_arr(3,9,2)=4
     lxyz_arr(1,10,2)=0 ; lxyz_arr(2,10,2)=3 ; lxyz_arr(3,10,2)=4
     lxyz_arr(1,11,2)=0 ; lxyz_arr(2,11,2)=1 ; lxyz_arr(3,11,2)=6
     fac_arr(1,2)=-0.1032279548185018340124748d0
     fac_arr(2,2)=-0.2064559096370036680249495d0
     fac_arr(3,2)=-0.1032279548185018340124748d0
     fac_arr(4,2)=0.1032279548185018340124748d0
     fac_arr(5,2)=0.01720465913641697233541246d0/rhol**2d0
     fac_arr(6,2)=0.05161397740925091700623738d0/rhol**2d0
     fac_arr(7,2)=0.05161397740925091700623738d0/rhol**2d0
     fac_arr(8,2)=0.01720465913641697233541246d0/rhol**2d0
     fac_arr(9,2)=-0.05161397740925091700623738d0/rhol**2d0
     fac_arr(10,2)=-0.05161397740925091700623738d0/rhol**2d0
     fac_arr(11,2)=-0.03440931827283394467082492d0/rhol**2d0
     lxyz_arr(1,1,3)=2 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=3
     lxyz_arr(1,2,3)=0 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=3
     lxyz_arr(1,3,3)=0 ; lxyz_arr(2,3,3)=0 ; lxyz_arr(3,3,3)=5
     lxyz_arr(1,4,3)=6 ; lxyz_arr(2,4,3)=0 ; lxyz_arr(3,4,3)=1
     lxyz_arr(1,5,3)=4 ; lxyz_arr(2,5,3)=2 ; lxyz_arr(3,5,3)=1
     lxyz_arr(1,6,3)=2 ; lxyz_arr(2,6,3)=4 ; lxyz_arr(3,6,3)=1
     lxyz_arr(1,7,3)=0 ; lxyz_arr(2,7,3)=6 ; lxyz_arr(3,7,3)=1
     lxyz_arr(1,8,3)=2 ; lxyz_arr(2,8,3)=0 ; lxyz_arr(3,8,3)=5
     lxyz_arr(1,9,3)=0 ; lxyz_arr(2,9,3)=2 ; lxyz_arr(3,9,3)=5
     lxyz_arr(1,10,3)=0 ; lxyz_arr(2,10,3)=0 ; lxyz_arr(3,10,3)=7
     fac_arr(1,3)=0.2064559096370036680249495d0
     fac_arr(2,3)=0.2064559096370036680249495d0
     fac_arr(3,3)=0.2064559096370036680249495d0
     fac_arr(4,3)=0.01720465913641697233541246d0/rhol**2d0
     fac_arr(5,3)=0.05161397740925091700623738d0/rhol**2d0
     fac_arr(6,3)=0.05161397740925091700623738d0/rhol**2d0
     fac_arr(7,3)=0.01720465913641697233541246d0/rhol**2d0
     fac_arr(8,3)=-0.05161397740925091700623738d0/rhol**2d0
     fac_arr(9,3)=-0.05161397740925091700623738d0/rhol**2d0
     fac_arr(10,3)=-0.03440931827283394467082492d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.1 .and. m.eq.1) then
     nterm_arr(1)=6
     nterm_arr(2)=4
     nterm_arr(3)=4
     lxyz_arr(1,1,1)=2 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=0 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=0 ; lxyz_arr(2,3,1)=0 ; lxyz_arr(3,3,1)=2
     lxyz_arr(1,4,1)=4 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=0
     lxyz_arr(1,5,1)=2 ; lxyz_arr(2,5,1)=2 ; lxyz_arr(3,5,1)=0
     lxyz_arr(1,6,1)=2 ; lxyz_arr(2,6,1)=0 ; lxyz_arr(3,6,1)=2
     fac_arr(1,1)=0.9486832980505137995996681d0
     fac_arr(2,1)=0.3162277660168379331998894d0
     fac_arr(3,1)=-1.264911064067351732799557d0
     fac_arr(4,1)=-0.3162277660168379331998894d0/rhol**2d0
     fac_arr(5,1)=-0.3162277660168379331998894d0/rhol**2d0
     fac_arr(6,1)=1.264911064067351732799557d0/rhol**2d0
     lxyz_arr(1,1,2)=1 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=3 ; lxyz_arr(2,2,2)=1 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=1 ; lxyz_arr(2,3,2)=3 ; lxyz_arr(3,3,2)=0
     lxyz_arr(1,4,2)=1 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=2
     fac_arr(1,2)=0.6324555320336758663997787d0
     fac_arr(2,2)=-0.3162277660168379331998894d0/rhol**2d0
     fac_arr(3,2)=-0.3162277660168379331998894d0/rhol**2d0
     fac_arr(4,2)=1.264911064067351732799557d0/rhol**2d0
     lxyz_arr(1,1,3)=1 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=3 ; lxyz_arr(2,2,3)=0 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=1 ; lxyz_arr(2,3,3)=2 ; lxyz_arr(3,3,3)=1
     lxyz_arr(1,4,3)=1 ; lxyz_arr(2,4,3)=0 ; lxyz_arr(3,4,3)=3
     fac_arr(1,3)=-2.529822128134703465599115d0
     fac_arr(2,3)=-0.3162277660168379331998894d0/rhol**2d0
     fac_arr(3,3)=-0.3162277660168379331998894d0/rhol**2d0
     fac_arr(4,3)=1.264911064067351732799557d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.1 .and. m.eq.2) then
     nterm_arr(1)=4
     nterm_arr(2)=6
     nterm_arr(3)=4
     lxyz_arr(1,1,1)=1 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=3 ; lxyz_arr(2,2,1)=1 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=3 ; lxyz_arr(3,3,1)=0
     lxyz_arr(1,4,1)=1 ; lxyz_arr(2,4,1)=1 ; lxyz_arr(3,4,1)=2
     fac_arr(1,1)=0.6324555320336758663997787d0
     fac_arr(2,1)=-0.3162277660168379331998894d0/rhol**2d0
     fac_arr(3,1)=-0.3162277660168379331998894d0/rhol**2d0
     fac_arr(4,1)=1.264911064067351732799557d0/rhol**2d0
     lxyz_arr(1,1,2)=2 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=0 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=0 ; lxyz_arr(3,3,2)=2
     lxyz_arr(1,4,2)=2 ; lxyz_arr(2,4,2)=2 ; lxyz_arr(3,4,2)=0
     lxyz_arr(1,5,2)=0 ; lxyz_arr(2,5,2)=4 ; lxyz_arr(3,5,2)=0
     lxyz_arr(1,6,2)=0 ; lxyz_arr(2,6,2)=2 ; lxyz_arr(3,6,2)=2
     fac_arr(1,2)=0.3162277660168379331998894d0
     fac_arr(2,2)=0.9486832980505137995996681d0
     fac_arr(3,2)=-1.264911064067351732799557d0
     fac_arr(4,2)=-0.3162277660168379331998894d0/rhol**2d0
     fac_arr(5,2)=-0.3162277660168379331998894d0/rhol**2d0
     fac_arr(6,2)=1.264911064067351732799557d0/rhol**2d0
     lxyz_arr(1,1,3)=0 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=2 ; lxyz_arr(2,2,3)=1 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=0 ; lxyz_arr(2,3,3)=3 ; lxyz_arr(3,3,3)=1
     lxyz_arr(1,4,3)=0 ; lxyz_arr(2,4,3)=1 ; lxyz_arr(3,4,3)=3
     fac_arr(1,3)=-2.529822128134703465599115d0
     fac_arr(2,3)=-0.3162277660168379331998894d0/rhol**2d0
     fac_arr(3,3)=-0.3162277660168379331998894d0/rhol**2d0
     fac_arr(4,3)=1.264911064067351732799557d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.1 .and. m.eq.3) then
     nterm_arr(1)=4
     nterm_arr(2)=4
     nterm_arr(3)=6
     lxyz_arr(1,1,1)=1 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=1
     lxyz_arr(1,2,1)=3 ; lxyz_arr(2,2,1)=0 ; lxyz_arr(3,2,1)=1
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=2 ; lxyz_arr(3,3,1)=1
     lxyz_arr(1,4,1)=1 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=3
     fac_arr(1,1)=1.549193338482966754071706d0
     fac_arr(2,1)=-0.7745966692414833770358531d0/rhol**2d0
     fac_arr(3,1)=-0.7745966692414833770358531d0/rhol**2d0
     fac_arr(4,1)=0.5163977794943222513572354d0/rhol**2d0
     lxyz_arr(1,1,2)=0 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=1
     lxyz_arr(1,2,2)=2 ; lxyz_arr(2,2,2)=1 ; lxyz_arr(3,2,2)=1
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=3 ; lxyz_arr(3,3,2)=1
     lxyz_arr(1,4,2)=0 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=3
     fac_arr(1,2)=1.549193338482966754071706d0
     fac_arr(2,2)=-0.7745966692414833770358531d0/rhol**2d0
     fac_arr(3,2)=-0.7745966692414833770358531d0/rhol**2d0
     fac_arr(4,2)=0.5163977794943222513572354d0/rhol**2d0
     lxyz_arr(1,1,3)=2 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=0 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=0
     lxyz_arr(1,3,3)=0 ; lxyz_arr(2,3,3)=0 ; lxyz_arr(3,3,3)=2
     lxyz_arr(1,4,3)=2 ; lxyz_arr(2,4,3)=0 ; lxyz_arr(3,4,3)=2
     lxyz_arr(1,5,3)=0 ; lxyz_arr(2,5,3)=2 ; lxyz_arr(3,5,3)=2
     lxyz_arr(1,6,3)=0 ; lxyz_arr(2,6,3)=0 ; lxyz_arr(3,6,3)=4
     fac_arr(1,3)=0.7745966692414833770358531d0
     fac_arr(2,3)=0.7745966692414833770358531d0
     fac_arr(3,3)=-1.549193338482966754071706d0
     fac_arr(4,3)=-0.7745966692414833770358531d0/rhol**2d0
     fac_arr(5,3)=-0.7745966692414833770358531d0/rhol**2d0
     fac_arr(6,3)=0.5163977794943222513572354d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.1 .and. m.eq.4) then
     nterm_arr(1)=4
     nterm_arr(2)=3
     nterm_arr(3)=2
     lxyz_arr(1,1,1)=2 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=0 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=4 ; lxyz_arr(2,3,1)=0 ; lxyz_arr(3,3,1)=0
     lxyz_arr(1,4,1)=2 ; lxyz_arr(2,4,1)=2 ; lxyz_arr(3,4,1)=0
     fac_arr(1,1)=1.224744871391589049098642d0
     fac_arr(2,1)=-1.224744871391589049098642d0
     fac_arr(3,1)=-0.408248290463863016366214d0/rhol**2d0
     fac_arr(4,1)=1.224744871391589049098642d0/rhol**2d0
     lxyz_arr(1,1,2)=1 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=3 ; lxyz_arr(2,2,2)=1 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=1 ; lxyz_arr(2,3,2)=3 ; lxyz_arr(3,3,2)=0
     fac_arr(1,2)=-2.449489742783178098197284d0
     fac_arr(2,2)=-0.408248290463863016366214d0/rhol**2d0
     fac_arr(3,2)=1.224744871391589049098642d0/rhol**2d0
     lxyz_arr(1,1,3)=3 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=1 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=1
     fac_arr(1,3)=-0.408248290463863016366214d0/rhol**2d0
     fac_arr(2,3)=1.224744871391589049098642d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.1 .and. m.eq.5) then
     nterm_arr(1)=3
     nterm_arr(2)=4
     nterm_arr(3)=2
     lxyz_arr(1,1,1)=1 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=3 ; lxyz_arr(2,2,1)=1 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=3 ; lxyz_arr(3,3,1)=0
     fac_arr(1,1)=-2.449489742783178098197284d0
     fac_arr(2,1)=1.224744871391589049098642d0/rhol**2d0
     fac_arr(3,1)=-0.408248290463863016366214d0/rhol**2d0
     lxyz_arr(1,1,2)=2 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=0 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=2 ; lxyz_arr(2,3,2)=2 ; lxyz_arr(3,3,2)=0
     lxyz_arr(1,4,2)=0 ; lxyz_arr(2,4,2)=4 ; lxyz_arr(3,4,2)=0
     fac_arr(1,2)=-1.224744871391589049098642d0
     fac_arr(2,2)=1.224744871391589049098642d0
     fac_arr(3,2)=1.224744871391589049098642d0/rhol**2d0
     fac_arr(4,2)=-0.408248290463863016366214d0/rhol**2d0
     lxyz_arr(1,1,3)=2 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=0 ; lxyz_arr(2,2,3)=3 ; lxyz_arr(3,2,3)=1
     fac_arr(1,3)=1.224744871391589049098642d0/rhol**2d0
     fac_arr(2,3)=-0.408248290463863016366214d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.1 .and. m.eq.6) then
     nterm_arr(1)=3
     nterm_arr(2)=3
     nterm_arr(3)=4
     lxyz_arr(1,1,1)=1 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=1
     lxyz_arr(1,2,1)=3 ; lxyz_arr(2,2,1)=0 ; lxyz_arr(3,2,1)=1
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=2 ; lxyz_arr(3,3,1)=1
     fac_arr(1,1)=2.d0
     fac_arr(2,1)=-1.d0/rhol**2d0
     fac_arr(3,1)=rhol**(-2)
     lxyz_arr(1,1,2)=0 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=1
     lxyz_arr(1,2,2)=2 ; lxyz_arr(2,2,2)=1 ; lxyz_arr(3,2,2)=1
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=3 ; lxyz_arr(3,3,2)=1
     fac_arr(1,2)=-2.d0
     fac_arr(2,2)=-1.d0/rhol**2d0
     fac_arr(3,2)=rhol**(-2)
     lxyz_arr(1,1,3)=2 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=0 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=0
     lxyz_arr(1,3,3)=2 ; lxyz_arr(2,3,3)=0 ; lxyz_arr(3,3,3)=2
     lxyz_arr(1,4,3)=0 ; lxyz_arr(2,4,3)=2 ; lxyz_arr(3,4,3)=2
     fac_arr(1,3)=1.d0
     fac_arr(2,3)=-1.d0
     fac_arr(3,3)=-1.d0/rhol**2d0
     fac_arr(4,3)=rhol**(-2)
  else if (l.eq.4 .and. i.eq.1 .and. m.eq.7) then
     nterm_arr(1)=2
     nterm_arr(2)=2
     nterm_arr(3)=2
     lxyz_arr(1,1,1)=0 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=1
     lxyz_arr(1,2,1)=2 ; lxyz_arr(2,2,1)=1 ; lxyz_arr(3,2,1)=1
     fac_arr(1,1)=2.d0
     fac_arr(2,1)=-2.d0/rhol**2d0
     lxyz_arr(1,1,2)=1 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=1
     lxyz_arr(1,2,2)=1 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=1
     fac_arr(1,2)=2.d0
     fac_arr(2,2)=-2.d0/rhol**2d0
     lxyz_arr(1,1,3)=1 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=1 ; lxyz_arr(2,2,3)=1 ; lxyz_arr(3,2,3)=2
     fac_arr(1,3)=2.d0
     fac_arr(2,3)=-2.d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.2 .and. m.eq.1) then
     nterm_arr(1)=12
     nterm_arr(2)=9
     nterm_arr(3)=9
     lxyz_arr(1,1,1)=4 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=2 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=0 ; lxyz_arr(2,3,1)=4 ; lxyz_arr(3,3,1)=0
     lxyz_arr(1,4,1)=2 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=2
     lxyz_arr(1,5,1)=0 ; lxyz_arr(2,5,1)=2 ; lxyz_arr(3,5,1)=2
     lxyz_arr(1,6,1)=0 ; lxyz_arr(2,6,1)=0 ; lxyz_arr(3,6,1)=4
     lxyz_arr(1,7,1)=6 ; lxyz_arr(2,7,1)=0 ; lxyz_arr(3,7,1)=0
     lxyz_arr(1,8,1)=4 ; lxyz_arr(2,8,1)=2 ; lxyz_arr(3,8,1)=0
     lxyz_arr(1,9,1)=2 ; lxyz_arr(2,9,1)=4 ; lxyz_arr(3,9,1)=0
     lxyz_arr(1,10,1)=4 ; lxyz_arr(2,10,1)=0 ; lxyz_arr(3,10,1)=2
     lxyz_arr(1,11,1)=2 ; lxyz_arr(2,11,1)=2 ; lxyz_arr(3,11,1)=2
     lxyz_arr(1,12,1)=2 ; lxyz_arr(2,12,1)=0 ; lxyz_arr(3,12,1)=4
     fac_arr(1,1)=0.3178208630818641051489253d0
     fac_arr(2,1)=0.3813850356982369261787104d0
     fac_arr(3,1)=0.06356417261637282102978506d0
     fac_arr(4,1)=-0.5720775535473553892680656d0
     fac_arr(5,1)=-0.1906925178491184630893552d0
     fac_arr(6,1)=-0.2542566904654912841191402d0
     fac_arr(7,1)=-0.06356417261637282102978506d0/rhol**2d0
     fac_arr(8,1)=-0.1271283452327456420595701d0/rhol**2d0
     fac_arr(9,1)=-0.06356417261637282102978506d0/rhol**2d0
     fac_arr(10,1)=0.1906925178491184630893552d0/rhol**2d0
     fac_arr(11,1)=0.1906925178491184630893552d0/rhol**2d0
     fac_arr(12,1)=0.2542566904654912841191402d0/rhol**2d0
     lxyz_arr(1,1,2)=3 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=1 ; lxyz_arr(2,2,2)=3 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=1 ; lxyz_arr(2,3,2)=1 ; lxyz_arr(3,3,2)=2
     lxyz_arr(1,4,2)=5 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=0
     lxyz_arr(1,5,2)=3 ; lxyz_arr(2,5,2)=3 ; lxyz_arr(3,5,2)=0
     lxyz_arr(1,6,2)=1 ; lxyz_arr(2,6,2)=5 ; lxyz_arr(3,6,2)=0
     lxyz_arr(1,7,2)=3 ; lxyz_arr(2,7,2)=1 ; lxyz_arr(3,7,2)=2
     lxyz_arr(1,8,2)=1 ; lxyz_arr(2,8,2)=3 ; lxyz_arr(3,8,2)=2
     lxyz_arr(1,9,2)=1 ; lxyz_arr(2,9,2)=1 ; lxyz_arr(3,9,2)=4
     fac_arr(1,2)=0.2542566904654912841191402d0
     fac_arr(2,2)=0.2542566904654912841191402d0
     fac_arr(3,2)=-0.3813850356982369261787104d0
     fac_arr(4,2)=-0.06356417261637282102978506d0/rhol**2d0
     fac_arr(5,2)=-0.1271283452327456420595701d0/rhol**2d0
     fac_arr(6,2)=-0.06356417261637282102978506d0/rhol**2d0
     fac_arr(7,2)=0.1906925178491184630893552d0/rhol**2d0
     fac_arr(8,2)=0.1906925178491184630893552d0/rhol**2d0
     fac_arr(9,2)=0.2542566904654912841191402d0/rhol**2d0
     lxyz_arr(1,1,3)=3 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=1 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=1 ; lxyz_arr(2,3,3)=0 ; lxyz_arr(3,3,3)=3
     lxyz_arr(1,4,3)=5 ; lxyz_arr(2,4,3)=0 ; lxyz_arr(3,4,3)=1
     lxyz_arr(1,5,3)=3 ; lxyz_arr(2,5,3)=2 ; lxyz_arr(3,5,3)=1
     lxyz_arr(1,6,3)=1 ; lxyz_arr(2,6,3)=4 ; lxyz_arr(3,6,3)=1
     lxyz_arr(1,7,3)=3 ; lxyz_arr(2,7,3)=0 ; lxyz_arr(3,7,3)=3
     lxyz_arr(1,8,3)=1 ; lxyz_arr(2,8,3)=2 ; lxyz_arr(3,8,3)=3
     lxyz_arr(1,9,3)=1 ; lxyz_arr(2,9,3)=0 ; lxyz_arr(3,9,3)=5
     fac_arr(1,3)=-0.3813850356982369261787104d0
     fac_arr(2,3)=-0.3813850356982369261787104d0
     fac_arr(3,3)=-1.017026761861965136476561d0
     fac_arr(4,3)=-0.06356417261637282102978506d0/rhol**2d0
     fac_arr(5,3)=-0.1271283452327456420595701d0/rhol**2d0
     fac_arr(6,3)=-0.06356417261637282102978506d0/rhol**2d0
     fac_arr(7,3)=0.1906925178491184630893552d0/rhol**2d0
     fac_arr(8,3)=0.1906925178491184630893552d0/rhol**2d0
     fac_arr(9,3)=0.2542566904654912841191402d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.2 .and. m.eq.2) then
     nterm_arr(1)=9
     nterm_arr(2)=12
     nterm_arr(3)=9
     lxyz_arr(1,1,1)=3 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=1 ; lxyz_arr(2,2,1)=3 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=1 ; lxyz_arr(3,3,1)=2
     lxyz_arr(1,4,1)=5 ; lxyz_arr(2,4,1)=1 ; lxyz_arr(3,4,1)=0
     lxyz_arr(1,5,1)=3 ; lxyz_arr(2,5,1)=3 ; lxyz_arr(3,5,1)=0
     lxyz_arr(1,6,1)=1 ; lxyz_arr(2,6,1)=5 ; lxyz_arr(3,6,1)=0
     lxyz_arr(1,7,1)=3 ; lxyz_arr(2,7,1)=1 ; lxyz_arr(3,7,1)=2
     lxyz_arr(1,8,1)=1 ; lxyz_arr(2,8,1)=3 ; lxyz_arr(3,8,1)=2
     lxyz_arr(1,9,1)=1 ; lxyz_arr(2,9,1)=1 ; lxyz_arr(3,9,1)=4
     fac_arr(1,1)=0.2542566904654912841191402d0
     fac_arr(2,1)=0.2542566904654912841191402d0
     fac_arr(3,1)=-0.3813850356982369261787104d0
     fac_arr(4,1)=-0.06356417261637282102978506d0/rhol**2d0
     fac_arr(5,1)=-0.1271283452327456420595701d0/rhol**2d0
     fac_arr(6,1)=-0.06356417261637282102978506d0/rhol**2d0
     fac_arr(7,1)=0.1906925178491184630893552d0/rhol**2d0
     fac_arr(8,1)=0.1906925178491184630893552d0/rhol**2d0
     fac_arr(9,1)=0.2542566904654912841191402d0/rhol**2d0
     lxyz_arr(1,1,2)=4 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=2 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=4 ; lxyz_arr(3,3,2)=0
     lxyz_arr(1,4,2)=2 ; lxyz_arr(2,4,2)=0 ; lxyz_arr(3,4,2)=2
     lxyz_arr(1,5,2)=0 ; lxyz_arr(2,5,2)=2 ; lxyz_arr(3,5,2)=2
     lxyz_arr(1,6,2)=0 ; lxyz_arr(2,6,2)=0 ; lxyz_arr(3,6,2)=4
     lxyz_arr(1,7,2)=4 ; lxyz_arr(2,7,2)=2 ; lxyz_arr(3,7,2)=0
     lxyz_arr(1,8,2)=2 ; lxyz_arr(2,8,2)=4 ; lxyz_arr(3,8,2)=0
     lxyz_arr(1,9,2)=0 ; lxyz_arr(2,9,2)=6 ; lxyz_arr(3,9,2)=0
     lxyz_arr(1,10,2)=2 ; lxyz_arr(2,10,2)=2 ; lxyz_arr(3,10,2)=2
     lxyz_arr(1,11,2)=0 ; lxyz_arr(2,11,2)=4 ; lxyz_arr(3,11,2)=2
     lxyz_arr(1,12,2)=0 ; lxyz_arr(2,12,2)=2 ; lxyz_arr(3,12,2)=4
     fac_arr(1,2)=0.06356417261637282102978506d0
     fac_arr(2,2)=0.3813850356982369261787104d0
     fac_arr(3,2)=0.3178208630818641051489253d0
     fac_arr(4,2)=-0.1906925178491184630893552d0
     fac_arr(5,2)=-0.5720775535473553892680656d0
     fac_arr(6,2)=-0.2542566904654912841191402d0
     fac_arr(7,2)=-0.06356417261637282102978506d0/rhol**2d0
     fac_arr(8,2)=-0.1271283452327456420595701d0/rhol**2d0
     fac_arr(9,2)=-0.06356417261637282102978506d0/rhol**2d0
     fac_arr(10,2)=0.1906925178491184630893552d0/rhol**2d0
     fac_arr(11,2)=0.1906925178491184630893552d0/rhol**2d0
     fac_arr(12,2)=0.2542566904654912841191402d0/rhol**2d0
     lxyz_arr(1,1,3)=2 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=0 ; lxyz_arr(2,2,3)=3 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=0 ; lxyz_arr(2,3,3)=1 ; lxyz_arr(3,3,3)=3
     lxyz_arr(1,4,3)=4 ; lxyz_arr(2,4,3)=1 ; lxyz_arr(3,4,3)=1
     lxyz_arr(1,5,3)=2 ; lxyz_arr(2,5,3)=3 ; lxyz_arr(3,5,3)=1
     lxyz_arr(1,6,3)=0 ; lxyz_arr(2,6,3)=5 ; lxyz_arr(3,6,3)=1
     lxyz_arr(1,7,3)=2 ; lxyz_arr(2,7,3)=1 ; lxyz_arr(3,7,3)=3
     lxyz_arr(1,8,3)=0 ; lxyz_arr(2,8,3)=3 ; lxyz_arr(3,8,3)=3
     lxyz_arr(1,9,3)=0 ; lxyz_arr(2,9,3)=1 ; lxyz_arr(3,9,3)=5
     fac_arr(1,3)=-0.3813850356982369261787104d0
     fac_arr(2,3)=-0.3813850356982369261787104d0
     fac_arr(3,3)=-1.017026761861965136476561d0
     fac_arr(4,3)=-0.06356417261637282102978506d0/rhol**2d0
     fac_arr(5,3)=-0.1271283452327456420595701d0/rhol**2d0
     fac_arr(6,3)=-0.06356417261637282102978506d0/rhol**2d0
     fac_arr(7,3)=0.1906925178491184630893552d0/rhol**2d0
     fac_arr(8,3)=0.1906925178491184630893552d0/rhol**2d0
     fac_arr(9,3)=0.2542566904654912841191402d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.2 .and. m.eq.3) then
     nterm_arr(1)=9
     nterm_arr(2)=9
     nterm_arr(3)=12
     lxyz_arr(1,1,1)=3 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=1
     lxyz_arr(1,2,1)=1 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=1
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=0 ; lxyz_arr(3,3,1)=3
     lxyz_arr(1,4,1)=5 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=1
     lxyz_arr(1,5,1)=3 ; lxyz_arr(2,5,1)=2 ; lxyz_arr(3,5,1)=1
     lxyz_arr(1,6,1)=1 ; lxyz_arr(2,6,1)=4 ; lxyz_arr(3,6,1)=1
     lxyz_arr(1,7,1)=3 ; lxyz_arr(2,7,1)=0 ; lxyz_arr(3,7,1)=3
     lxyz_arr(1,8,1)=1 ; lxyz_arr(2,8,1)=2 ; lxyz_arr(3,8,1)=3
     lxyz_arr(1,9,1)=1 ; lxyz_arr(2,9,1)=0 ; lxyz_arr(3,9,1)=5
     fac_arr(1,1)=0.6227991553292183767329405d0
     fac_arr(2,1)=0.6227991553292183767329405d0
     fac_arr(3,1)=0.1037998592215363961221568d0
     fac_arr(4,1)=-0.1556997888323045941832351d0/rhol**2d0
     fac_arr(5,1)=-0.3113995776646091883664703d0/rhol**2d0
     fac_arr(6,1)=-0.1556997888323045941832351d0/rhol**2d0
     fac_arr(7,1)=-0.05189992961076819806107838d0/rhol**2d0
     fac_arr(8,1)=-0.05189992961076819806107838d0/rhol**2d0
     fac_arr(9,1)=0.1037998592215363961221568d0/rhol**2d0
     lxyz_arr(1,1,2)=2 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=1
     lxyz_arr(1,2,2)=0 ; lxyz_arr(2,2,2)=3 ; lxyz_arr(3,2,2)=1
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=1 ; lxyz_arr(3,3,2)=3
     lxyz_arr(1,4,2)=4 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=1
     lxyz_arr(1,5,2)=2 ; lxyz_arr(2,5,2)=3 ; lxyz_arr(3,5,2)=1
     lxyz_arr(1,6,2)=0 ; lxyz_arr(2,6,2)=5 ; lxyz_arr(3,6,2)=1
     lxyz_arr(1,7,2)=2 ; lxyz_arr(2,7,2)=1 ; lxyz_arr(3,7,2)=3
     lxyz_arr(1,8,2)=0 ; lxyz_arr(2,8,2)=3 ; lxyz_arr(3,8,2)=3
     lxyz_arr(1,9,2)=0 ; lxyz_arr(2,9,2)=1 ; lxyz_arr(3,9,2)=5
     fac_arr(1,2)=0.6227991553292183767329405d0
     fac_arr(2,2)=0.6227991553292183767329405d0
     fac_arr(3,2)=0.1037998592215363961221568d0
     fac_arr(4,2)=-0.1556997888323045941832351d0/rhol**2d0
     fac_arr(5,2)=-0.3113995776646091883664703d0/rhol**2d0
     fac_arr(6,2)=-0.1556997888323045941832351d0/rhol**2d0
     fac_arr(7,2)=-0.05189992961076819806107838d0/rhol**2d0
     fac_arr(8,2)=-0.05189992961076819806107838d0/rhol**2d0
     fac_arr(9,2)=0.1037998592215363961221568d0/rhol**2d0
     lxyz_arr(1,1,3)=4 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=2 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=0
     lxyz_arr(1,3,3)=0 ; lxyz_arr(2,3,3)=4 ; lxyz_arr(3,3,3)=0
     lxyz_arr(1,4,3)=2 ; lxyz_arr(2,4,3)=0 ; lxyz_arr(3,4,3)=2
     lxyz_arr(1,5,3)=0 ; lxyz_arr(2,5,3)=2 ; lxyz_arr(3,5,3)=2
     lxyz_arr(1,6,3)=0 ; lxyz_arr(2,6,3)=0 ; lxyz_arr(3,6,3)=4
     lxyz_arr(1,7,3)=4 ; lxyz_arr(2,7,3)=0 ; lxyz_arr(3,7,3)=2
     lxyz_arr(1,8,3)=2 ; lxyz_arr(2,8,3)=2 ; lxyz_arr(3,8,3)=2
     lxyz_arr(1,9,3)=0 ; lxyz_arr(2,9,3)=4 ; lxyz_arr(3,9,3)=2
     lxyz_arr(1,10,3)=2 ; lxyz_arr(2,10,3)=0 ; lxyz_arr(3,10,3)=4
     lxyz_arr(1,11,3)=0 ; lxyz_arr(2,11,3)=2 ; lxyz_arr(3,11,3)=4
     lxyz_arr(1,12,3)=0 ; lxyz_arr(2,12,3)=0 ; lxyz_arr(3,12,3)=6
     fac_arr(1,3)=0.1556997888323045941832351d0
     fac_arr(2,3)=0.3113995776646091883664703d0
     fac_arr(3,3)=0.1556997888323045941832351d0
     fac_arr(4,3)=0.1556997888323045941832351d0
     fac_arr(5,3)=0.1556997888323045941832351d0
     fac_arr(6,3)=-0.5189992961076819806107838d0
     fac_arr(7,3)=-0.1556997888323045941832351d0/rhol**2d0
     fac_arr(8,3)=-0.3113995776646091883664703d0/rhol**2d0
     fac_arr(9,3)=-0.1556997888323045941832351d0/rhol**2d0
     fac_arr(10,3)=-0.05189992961076819806107838d0/rhol**2d0
     fac_arr(11,3)=-0.05189992961076819806107838d0/rhol**2d0
     fac_arr(12,3)=0.1037998592215363961221568d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.2 .and. m.eq.4) then
     nterm_arr(1)=10
     nterm_arr(2)=8
     nterm_arr(3)=7
     lxyz_arr(1,1,1)=4 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=2 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=0 ; lxyz_arr(2,3,1)=4 ; lxyz_arr(3,3,1)=0
     lxyz_arr(1,4,1)=2 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=2
     lxyz_arr(1,5,1)=0 ; lxyz_arr(2,5,1)=2 ; lxyz_arr(3,5,1)=2
     lxyz_arr(1,6,1)=6 ; lxyz_arr(2,6,1)=0 ; lxyz_arr(3,6,1)=0
     lxyz_arr(1,7,1)=4 ; lxyz_arr(2,7,1)=2 ; lxyz_arr(3,7,1)=0
     lxyz_arr(1,8,1)=2 ; lxyz_arr(2,8,1)=4 ; lxyz_arr(3,8,1)=0
     lxyz_arr(1,9,1)=4 ; lxyz_arr(2,9,1)=0 ; lxyz_arr(3,9,1)=2
     lxyz_arr(1,10,1)=2 ; lxyz_arr(2,10,1)=2 ; lxyz_arr(3,10,1)=2
     fac_arr(1,1)=0.4103049699311091091141355d0
     fac_arr(2,1)=-0.4923659639173309309369626d0
     fac_arr(3,1)=-0.2461829819586654654684813d0
     fac_arr(4,1)=0.2461829819586654654684813d0
     fac_arr(5,1)=-0.2461829819586654654684813d0
     fac_arr(6,1)=-0.08206099398622182182282711d0/rhol**2d0
     fac_arr(7,1)=0.1641219879724436436456542d0/rhol**2d0
     fac_arr(8,1)=0.2461829819586654654684813d0/rhol**2d0
     fac_arr(9,1)=-0.08206099398622182182282711d0/rhol**2d0
     fac_arr(10,1)=0.2461829819586654654684813d0/rhol**2d0
     lxyz_arr(1,1,2)=3 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=1 ; lxyz_arr(2,2,2)=3 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=1 ; lxyz_arr(2,3,2)=1 ; lxyz_arr(3,3,2)=2
     lxyz_arr(1,4,2)=5 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=0
     lxyz_arr(1,5,2)=3 ; lxyz_arr(2,5,2)=3 ; lxyz_arr(3,5,2)=0
     lxyz_arr(1,6,2)=1 ; lxyz_arr(2,6,2)=5 ; lxyz_arr(3,6,2)=0
     lxyz_arr(1,7,2)=3 ; lxyz_arr(2,7,2)=1 ; lxyz_arr(3,7,2)=2
     lxyz_arr(1,8,2)=1 ; lxyz_arr(2,8,2)=3 ; lxyz_arr(3,8,2)=2
     fac_arr(1,2)=-0.3282439759448872872913084d0
     fac_arr(2,2)=-0.9847319278346618618739253d0
     fac_arr(3,2)=-0.4923659639173309309369626d0
     fac_arr(4,2)=-0.08206099398622182182282711d0/rhol**2d0
     fac_arr(5,2)=0.1641219879724436436456542d0/rhol**2d0
     fac_arr(6,2)=0.2461829819586654654684813d0/rhol**2d0
     fac_arr(7,2)=-0.08206099398622182182282711d0/rhol**2d0
     fac_arr(8,2)=0.2461829819586654654684813d0/rhol**2d0
     lxyz_arr(1,1,3)=3 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=1 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=5 ; lxyz_arr(2,3,3)=0 ; lxyz_arr(3,3,3)=1
     lxyz_arr(1,4,3)=3 ; lxyz_arr(2,4,3)=2 ; lxyz_arr(3,4,3)=1
     lxyz_arr(1,5,3)=1 ; lxyz_arr(2,5,3)=4 ; lxyz_arr(3,5,3)=1
     lxyz_arr(1,6,3)=3 ; lxyz_arr(2,6,3)=0 ; lxyz_arr(3,6,3)=3
     lxyz_arr(1,7,3)=1 ; lxyz_arr(2,7,3)=2 ; lxyz_arr(3,7,3)=3
     fac_arr(1,3)=0.1641219879724436436456542d0
     fac_arr(2,3)=-0.4923659639173309309369626d0
     fac_arr(3,3)=-0.08206099398622182182282711d0/rhol**2d0
     fac_arr(4,3)=0.1641219879724436436456542d0/rhol**2d0
     fac_arr(5,3)=0.2461829819586654654684813d0/rhol**2d0
     fac_arr(6,3)=-0.08206099398622182182282711d0/rhol**2d0
     fac_arr(7,3)=0.2461829819586654654684813d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.2 .and. m.eq.5) then
     nterm_arr(1)=8
     nterm_arr(2)=10
     nterm_arr(3)=7
     lxyz_arr(1,1,1)=3 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=1 ; lxyz_arr(2,2,1)=3 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=1 ; lxyz_arr(3,3,1)=2
     lxyz_arr(1,4,1)=5 ; lxyz_arr(2,4,1)=1 ; lxyz_arr(3,4,1)=0
     lxyz_arr(1,5,1)=3 ; lxyz_arr(2,5,1)=3 ; lxyz_arr(3,5,1)=0
     lxyz_arr(1,6,1)=1 ; lxyz_arr(2,6,1)=5 ; lxyz_arr(3,6,1)=0
     lxyz_arr(1,7,1)=3 ; lxyz_arr(2,7,1)=1 ; lxyz_arr(3,7,1)=2
     lxyz_arr(1,8,1)=1 ; lxyz_arr(2,8,1)=3 ; lxyz_arr(3,8,1)=2
     fac_arr(1,1)=-0.9847319278346618618739253d0
     fac_arr(2,1)=-0.3282439759448872872913084d0
     fac_arr(3,1)=-0.4923659639173309309369626d0
     fac_arr(4,1)=0.2461829819586654654684813d0/rhol**2d0
     fac_arr(5,1)=0.1641219879724436436456542d0/rhol**2d0
     fac_arr(6,1)=-0.08206099398622182182282711d0/rhol**2d0
     fac_arr(7,1)=0.2461829819586654654684813d0/rhol**2d0
     fac_arr(8,1)=-0.08206099398622182182282711d0/rhol**2d0
     lxyz_arr(1,1,2)=4 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=2 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=4 ; lxyz_arr(3,3,2)=0
     lxyz_arr(1,4,2)=2 ; lxyz_arr(2,4,2)=0 ; lxyz_arr(3,4,2)=2
     lxyz_arr(1,5,2)=0 ; lxyz_arr(2,5,2)=2 ; lxyz_arr(3,5,2)=2
     lxyz_arr(1,6,2)=4 ; lxyz_arr(2,6,2)=2 ; lxyz_arr(3,6,2)=0
     lxyz_arr(1,7,2)=2 ; lxyz_arr(2,7,2)=4 ; lxyz_arr(3,7,2)=0
     lxyz_arr(1,8,2)=0 ; lxyz_arr(2,8,2)=6 ; lxyz_arr(3,8,2)=0
     lxyz_arr(1,9,2)=2 ; lxyz_arr(2,9,2)=2 ; lxyz_arr(3,9,2)=2
     lxyz_arr(1,10,2)=0 ; lxyz_arr(2,10,2)=4 ; lxyz_arr(3,10,2)=2
     fac_arr(1,2)=-0.2461829819586654654684813d0
     fac_arr(2,2)=-0.4923659639173309309369626d0
     fac_arr(3,2)=0.4103049699311091091141355d0
     fac_arr(4,2)=-0.2461829819586654654684813d0
     fac_arr(5,2)=0.2461829819586654654684813d0
     fac_arr(6,2)=0.2461829819586654654684813d0/rhol**2d0
     fac_arr(7,2)=0.1641219879724436436456542d0/rhol**2d0
     fac_arr(8,2)=-0.08206099398622182182282711d0/rhol**2d0
     fac_arr(9,2)=0.2461829819586654654684813d0/rhol**2d0
     fac_arr(10,2)=-0.08206099398622182182282711d0/rhol**2d0
     lxyz_arr(1,1,3)=2 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=0 ; lxyz_arr(2,2,3)=3 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=4 ; lxyz_arr(2,3,3)=1 ; lxyz_arr(3,3,3)=1
     lxyz_arr(1,4,3)=2 ; lxyz_arr(2,4,3)=3 ; lxyz_arr(3,4,3)=1
     lxyz_arr(1,5,3)=0 ; lxyz_arr(2,5,3)=5 ; lxyz_arr(3,5,3)=1
     lxyz_arr(1,6,3)=2 ; lxyz_arr(2,6,3)=1 ; lxyz_arr(3,6,3)=3
     lxyz_arr(1,7,3)=0 ; lxyz_arr(2,7,3)=3 ; lxyz_arr(3,7,3)=3
     fac_arr(1,3)=-0.4923659639173309309369626d0
     fac_arr(2,3)=0.1641219879724436436456542d0
     fac_arr(3,3)=0.2461829819586654654684813d0/rhol**2d0
     fac_arr(4,3)=0.1641219879724436436456542d0/rhol**2d0
     fac_arr(5,3)=-0.08206099398622182182282711d0/rhol**2d0
     fac_arr(6,3)=0.2461829819586654654684813d0/rhol**2d0
     fac_arr(7,3)=-0.08206099398622182182282711d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.2 .and. m.eq.6) then
     nterm_arr(1)=6
     nterm_arr(2)=6
     nterm_arr(3)=8
     lxyz_arr(1,1,1)=3 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=1
     lxyz_arr(1,2,1)=1 ; lxyz_arr(2,2,1)=0 ; lxyz_arr(3,2,1)=3
     lxyz_arr(1,3,1)=5 ; lxyz_arr(2,3,1)=0 ; lxyz_arr(3,3,1)=1
     lxyz_arr(1,4,1)=1 ; lxyz_arr(2,4,1)=4 ; lxyz_arr(3,4,1)=1
     lxyz_arr(1,5,1)=3 ; lxyz_arr(2,5,1)=0 ; lxyz_arr(3,5,1)=3
     lxyz_arr(1,6,1)=1 ; lxyz_arr(2,6,1)=2 ; lxyz_arr(3,6,1)=3
     fac_arr(1,1)=0.8040302522073696603914988d0
     fac_arr(2,1)=0.4020151261036848301957494d0
     fac_arr(3,1)=-0.2010075630518424150978747d0/rhol**2d0
     fac_arr(4,1)=0.2010075630518424150978747d0/rhol**2d0
     fac_arr(5,1)=-0.2010075630518424150978747d0/rhol**2d0
     fac_arr(6,1)=0.2010075630518424150978747d0/rhol**2d0
     lxyz_arr(1,1,2)=0 ; lxyz_arr(2,1,2)=3 ; lxyz_arr(3,1,2)=1
     lxyz_arr(1,2,2)=0 ; lxyz_arr(2,2,2)=1 ; lxyz_arr(3,2,2)=3
     lxyz_arr(1,3,2)=4 ; lxyz_arr(2,3,2)=1 ; lxyz_arr(3,3,2)=1
     lxyz_arr(1,4,2)=0 ; lxyz_arr(2,4,2)=5 ; lxyz_arr(3,4,2)=1
     lxyz_arr(1,5,2)=2 ; lxyz_arr(2,5,2)=1 ; lxyz_arr(3,5,2)=3
     lxyz_arr(1,6,2)=0 ; lxyz_arr(2,6,2)=3 ; lxyz_arr(3,6,2)=3
     fac_arr(1,2)=-0.8040302522073696603914988d0
     fac_arr(2,2)=-0.4020151261036848301957494d0
     fac_arr(3,2)=-0.2010075630518424150978747d0/rhol**2d0
     fac_arr(4,2)=0.2010075630518424150978747d0/rhol**2d0
     fac_arr(5,2)=-0.2010075630518424150978747d0/rhol**2d0
     fac_arr(6,2)=0.2010075630518424150978747d0/rhol**2d0
     lxyz_arr(1,1,3)=4 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=0 ; lxyz_arr(2,2,3)=4 ; lxyz_arr(3,2,3)=0
     lxyz_arr(1,3,3)=2 ; lxyz_arr(2,3,3)=0 ; lxyz_arr(3,3,3)=2
     lxyz_arr(1,4,3)=0 ; lxyz_arr(2,4,3)=2 ; lxyz_arr(3,4,3)=2
     lxyz_arr(1,5,3)=4 ; lxyz_arr(2,5,3)=0 ; lxyz_arr(3,5,3)=2
     lxyz_arr(1,6,3)=0 ; lxyz_arr(2,6,3)=4 ; lxyz_arr(3,6,3)=2
     lxyz_arr(1,7,3)=2 ; lxyz_arr(2,7,3)=0 ; lxyz_arr(3,7,3)=4
     lxyz_arr(1,8,3)=0 ; lxyz_arr(2,8,3)=2 ; lxyz_arr(3,8,3)=4
     fac_arr(1,3)=0.2010075630518424150978747d0
     fac_arr(2,3)=-0.2010075630518424150978747d0
     fac_arr(3,3)=0.6030226891555272452936241d0
     fac_arr(4,3)=-0.6030226891555272452936241d0
     fac_arr(5,3)=-0.2010075630518424150978747d0/rhol**2d0
     fac_arr(6,3)=0.2010075630518424150978747d0/rhol**2d0
     fac_arr(7,3)=-0.2010075630518424150978747d0/rhol**2d0
     fac_arr(8,3)=0.2010075630518424150978747d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.2 .and. m.eq.7) then
     nterm_arr(1)=6
     nterm_arr(2)=6
     nterm_arr(3)=6
     lxyz_arr(1,1,1)=2 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=1
     lxyz_arr(1,2,1)=0 ; lxyz_arr(2,2,1)=3 ; lxyz_arr(3,2,1)=1
     lxyz_arr(1,3,1)=0 ; lxyz_arr(2,3,1)=1 ; lxyz_arr(3,3,1)=3
     lxyz_arr(1,4,1)=4 ; lxyz_arr(2,4,1)=1 ; lxyz_arr(3,4,1)=1
     lxyz_arr(1,5,1)=2 ; lxyz_arr(2,5,1)=3 ; lxyz_arr(3,5,1)=1
     lxyz_arr(1,6,1)=2 ; lxyz_arr(2,6,1)=1 ; lxyz_arr(3,6,1)=3
     fac_arr(1,1)=1.206045378311054490587248d0
     fac_arr(2,1)=0.4020151261036848301957494d0
     fac_arr(3,1)=0.4020151261036848301957494d0
     fac_arr(4,1)=-0.4020151261036848301957494d0/rhol**2d0
     fac_arr(5,1)=-0.4020151261036848301957494d0/rhol**2d0
     fac_arr(6,1)=-0.4020151261036848301957494d0/rhol**2d0
     lxyz_arr(1,1,2)=3 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=1
     lxyz_arr(1,2,2)=1 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=1
     lxyz_arr(1,3,2)=1 ; lxyz_arr(2,3,2)=0 ; lxyz_arr(3,3,2)=3
     lxyz_arr(1,4,2)=3 ; lxyz_arr(2,4,2)=2 ; lxyz_arr(3,4,2)=1
     lxyz_arr(1,5,2)=1 ; lxyz_arr(2,5,2)=4 ; lxyz_arr(3,5,2)=1
     lxyz_arr(1,6,2)=1 ; lxyz_arr(2,6,2)=2 ; lxyz_arr(3,6,2)=3
     fac_arr(1,2)=0.4020151261036848301957494d0
     fac_arr(2,2)=1.206045378311054490587248d0
     fac_arr(3,2)=0.4020151261036848301957494d0
     fac_arr(4,2)=-0.4020151261036848301957494d0/rhol**2d0
     fac_arr(5,2)=-0.4020151261036848301957494d0/rhol**2d0
     fac_arr(6,2)=-0.4020151261036848301957494d0/rhol**2d0
     lxyz_arr(1,1,3)=3 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=1 ; lxyz_arr(2,2,3)=3 ; lxyz_arr(3,2,3)=0
     lxyz_arr(1,3,3)=1 ; lxyz_arr(2,3,3)=1 ; lxyz_arr(3,3,3)=2
     lxyz_arr(1,4,3)=3 ; lxyz_arr(2,4,3)=1 ; lxyz_arr(3,4,3)=2
     lxyz_arr(1,5,3)=1 ; lxyz_arr(2,5,3)=3 ; lxyz_arr(3,5,3)=2
     lxyz_arr(1,6,3)=1 ; lxyz_arr(2,6,3)=1 ; lxyz_arr(3,6,3)=4
     fac_arr(1,3)=0.4020151261036848301957494d0
     fac_arr(2,3)=0.4020151261036848301957494d0
     fac_arr(3,3)=1.206045378311054490587248d0
     fac_arr(4,3)=-0.4020151261036848301957494d0/rhol**2d0
     fac_arr(5,3)=-0.4020151261036848301957494d0/rhol**2d0
     fac_arr(6,3)=-0.4020151261036848301957494d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.3 .and. m.eq.1) then
     nterm_arr(1)=20
     nterm_arr(2)=16
     nterm_arr(3)=16
     lxyz_arr(1,1,1)=6 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=4 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=2 ; lxyz_arr(2,3,1)=4 ; lxyz_arr(3,3,1)=0
     lxyz_arr(1,4,1)=0 ; lxyz_arr(2,4,1)=6 ; lxyz_arr(3,4,1)=0
     lxyz_arr(1,5,1)=4 ; lxyz_arr(2,5,1)=0 ; lxyz_arr(3,5,1)=2
     lxyz_arr(1,6,1)=2 ; lxyz_arr(2,6,1)=2 ; lxyz_arr(3,6,1)=2
     lxyz_arr(1,7,1)=0 ; lxyz_arr(2,7,1)=4 ; lxyz_arr(3,7,1)=2
     lxyz_arr(1,8,1)=2 ; lxyz_arr(2,8,1)=0 ; lxyz_arr(3,8,1)=4
     lxyz_arr(1,9,1)=0 ; lxyz_arr(2,9,1)=2 ; lxyz_arr(3,9,1)=4
     lxyz_arr(1,10,1)=0 ; lxyz_arr(2,10,1)=0 ; lxyz_arr(3,10,1)=6
     lxyz_arr(1,11,1)=8 ; lxyz_arr(2,11,1)=0 ; lxyz_arr(3,11,1)=0
     lxyz_arr(1,12,1)=6 ; lxyz_arr(2,12,1)=2 ; lxyz_arr(3,12,1)=0
     lxyz_arr(1,13,1)=4 ; lxyz_arr(2,13,1)=4 ; lxyz_arr(3,13,1)=0
     lxyz_arr(1,14,1)=2 ; lxyz_arr(2,14,1)=6 ; lxyz_arr(3,14,1)=0
     lxyz_arr(1,15,1)=6 ; lxyz_arr(2,15,1)=0 ; lxyz_arr(3,15,1)=2
     lxyz_arr(1,16,1)=4 ; lxyz_arr(2,16,1)=2 ; lxyz_arr(3,16,1)=2
     lxyz_arr(1,17,1)=2 ; lxyz_arr(2,17,1)=4 ; lxyz_arr(3,17,1)=2
     lxyz_arr(1,18,1)=4 ; lxyz_arr(2,18,1)=0 ; lxyz_arr(3,18,1)=4
     lxyz_arr(1,19,1)=2 ; lxyz_arr(2,19,1)=2 ; lxyz_arr(3,19,1)=4
     lxyz_arr(1,20,1)=2 ; lxyz_arr(2,20,1)=0 ; lxyz_arr(3,20,1)=6
     fac_arr(1,1)=0.06372694925323242808889581d0
     fac_arr(2,1)=0.1365577483997837744762053d0
     fac_arr(3,1)=0.08193464903987026468572318d0
     fac_arr(4,1)=0.009103849893318918298413687d0
     fac_arr(5,1)=-0.09103849893318918298413687d0
     fac_arr(6,1)=-0.1092461987198270195809642d0
     fac_arr(7,1)=-0.01820769978663783659682737d0
     fac_arr(8,1)=-0.1911808477596972842666874d0
     fac_arr(9,1)=-0.06372694925323242808889581d0
     fac_arr(10,1)=-0.03641539957327567319365475d0
     fac_arr(11,1)=-0.009103849893318918298413687d0/rhol**2d0
     fac_arr(12,1)=-0.02731154967995675489524106d0/rhol**2d0
     fac_arr(13,1)=-0.02731154967995675489524106d0/rhol**2d0
     fac_arr(14,1)=-0.009103849893318918298413687d0/rhol**2d0
     fac_arr(15,1)=0.01820769978663783659682737d0/rhol**2d0
     fac_arr(16,1)=0.03641539957327567319365475d0/rhol**2d0
     fac_arr(17,1)=0.01820769978663783659682737d0/rhol**2d0
     fac_arr(18,1)=0.06372694925323242808889581d0/rhol**2d0
     fac_arr(19,1)=0.06372694925323242808889581d0/rhol**2d0
     fac_arr(20,1)=0.03641539957327567319365475d0/rhol**2d0
     lxyz_arr(1,1,2)=5 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=3 ; lxyz_arr(2,2,2)=3 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=1 ; lxyz_arr(2,3,2)=5 ; lxyz_arr(3,3,2)=0
     lxyz_arr(1,4,2)=3 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=2
     lxyz_arr(1,5,2)=1 ; lxyz_arr(2,5,2)=3 ; lxyz_arr(3,5,2)=2
     lxyz_arr(1,6,2)=1 ; lxyz_arr(2,6,2)=1 ; lxyz_arr(3,6,2)=4
     lxyz_arr(1,7,2)=7 ; lxyz_arr(2,7,2)=1 ; lxyz_arr(3,7,2)=0
     lxyz_arr(1,8,2)=5 ; lxyz_arr(2,8,2)=3 ; lxyz_arr(3,8,2)=0
     lxyz_arr(1,9,2)=3 ; lxyz_arr(2,9,2)=5 ; lxyz_arr(3,9,2)=0
     lxyz_arr(1,10,2)=1 ; lxyz_arr(2,10,2)=7 ; lxyz_arr(3,10,2)=0
     lxyz_arr(1,11,2)=5 ; lxyz_arr(2,11,2)=1 ; lxyz_arr(3,11,2)=2
     lxyz_arr(1,12,2)=3 ; lxyz_arr(2,12,2)=3 ; lxyz_arr(3,12,2)=2
     lxyz_arr(1,13,2)=1 ; lxyz_arr(2,13,2)=5 ; lxyz_arr(3,13,2)=2
     lxyz_arr(1,14,2)=3 ; lxyz_arr(2,14,2)=1 ; lxyz_arr(3,14,2)=4
     lxyz_arr(1,15,2)=1 ; lxyz_arr(2,15,2)=3 ; lxyz_arr(3,15,2)=4
     lxyz_arr(1,16,2)=1 ; lxyz_arr(2,16,2)=1 ; lxyz_arr(3,16,2)=6
     fac_arr(1,2)=0.05462309935991350979048212d0
     fac_arr(2,2)=0.1092461987198270195809642d0
     fac_arr(3,2)=0.05462309935991350979048212d0
     fac_arr(4,2)=-0.0728307991465513463873095d0
     fac_arr(5,2)=-0.0728307991465513463873095d0
     fac_arr(6,2)=-0.1274538985064648561777916d0
     fac_arr(7,2)=-0.009103849893318918298413687d0/rhol**2d0
     fac_arr(8,2)=-0.02731154967995675489524106d0/rhol**2d0
     fac_arr(9,2)=-0.02731154967995675489524106d0/rhol**2d0
     fac_arr(10,2)=-0.009103849893318918298413687d0/rhol**2d0
     fac_arr(11,2)=0.01820769978663783659682737d0/rhol**2d0
     fac_arr(12,2)=0.03641539957327567319365475d0/rhol**2d0
     fac_arr(13,2)=0.01820769978663783659682737d0/rhol**2d0
     fac_arr(14,2)=0.06372694925323242808889581d0/rhol**2d0
     fac_arr(15,2)=0.06372694925323242808889581d0/rhol**2d0
     fac_arr(16,2)=0.03641539957327567319365475d0/rhol**2d0
     lxyz_arr(1,1,3)=5 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=3 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=1 ; lxyz_arr(2,3,3)=4 ; lxyz_arr(3,3,3)=1
     lxyz_arr(1,4,3)=3 ; lxyz_arr(2,4,3)=0 ; lxyz_arr(3,4,3)=3
     lxyz_arr(1,5,3)=1 ; lxyz_arr(2,5,3)=2 ; lxyz_arr(3,5,3)=3
     lxyz_arr(1,6,3)=1 ; lxyz_arr(2,6,3)=0 ; lxyz_arr(3,6,3)=5
     lxyz_arr(1,7,3)=7 ; lxyz_arr(2,7,3)=0 ; lxyz_arr(3,7,3)=1
     lxyz_arr(1,8,3)=5 ; lxyz_arr(2,8,3)=2 ; lxyz_arr(3,8,3)=1
     lxyz_arr(1,9,3)=3 ; lxyz_arr(2,9,3)=4 ; lxyz_arr(3,9,3)=1
     lxyz_arr(1,10,3)=1 ; lxyz_arr(2,10,3)=6 ; lxyz_arr(3,10,3)=1
     lxyz_arr(1,11,3)=5 ; lxyz_arr(2,11,3)=0 ; lxyz_arr(3,11,3)=3
     lxyz_arr(1,12,3)=3 ; lxyz_arr(2,12,3)=2 ; lxyz_arr(3,12,3)=3
     lxyz_arr(1,13,3)=1 ; lxyz_arr(2,13,3)=4 ; lxyz_arr(3,13,3)=3
     lxyz_arr(1,14,3)=3 ; lxyz_arr(2,14,3)=0 ; lxyz_arr(3,14,3)=5
     lxyz_arr(1,15,3)=1 ; lxyz_arr(2,15,3)=2 ; lxyz_arr(3,15,3)=5
     lxyz_arr(1,16,3)=1 ; lxyz_arr(2,16,3)=0 ; lxyz_arr(3,16,3)=7
     fac_arr(1,3)=-0.03641539957327567319365475d0
     fac_arr(2,3)=-0.0728307991465513463873095d0
     fac_arr(3,3)=-0.03641539957327567319365475d0
     fac_arr(4,3)=-0.2549077970129297123555832d0
     fac_arr(5,3)=-0.2549077970129297123555832d0
     fac_arr(6,3)=-0.2184923974396540391619285d0
     fac_arr(7,3)=-0.009103849893318918298413687d0/rhol**2d0
     fac_arr(8,3)=-0.02731154967995675489524106d0/rhol**2d0
     fac_arr(9,3)=-0.02731154967995675489524106d0/rhol**2d0
     fac_arr(10,3)=-0.009103849893318918298413687d0/rhol**2d0
     fac_arr(11,3)=0.01820769978663783659682737d0/rhol**2d0
     fac_arr(12,3)=0.03641539957327567319365475d0/rhol**2d0
     fac_arr(13,3)=0.01820769978663783659682737d0/rhol**2d0
     fac_arr(14,3)=0.06372694925323242808889581d0/rhol**2d0
     fac_arr(15,3)=0.06372694925323242808889581d0/rhol**2d0
     fac_arr(16,3)=0.03641539957327567319365475d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.3 .and. m.eq.2) then
     nterm_arr(1)=16
     nterm_arr(2)=20
     nterm_arr(3)=16
     lxyz_arr(1,1,1)=5 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=3 ; lxyz_arr(2,2,1)=3 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=5 ; lxyz_arr(3,3,1)=0
     lxyz_arr(1,4,1)=3 ; lxyz_arr(2,4,1)=1 ; lxyz_arr(3,4,1)=2
     lxyz_arr(1,5,1)=1 ; lxyz_arr(2,5,1)=3 ; lxyz_arr(3,5,1)=2
     lxyz_arr(1,6,1)=1 ; lxyz_arr(2,6,1)=1 ; lxyz_arr(3,6,1)=4
     lxyz_arr(1,7,1)=7 ; lxyz_arr(2,7,1)=1 ; lxyz_arr(3,7,1)=0
     lxyz_arr(1,8,1)=5 ; lxyz_arr(2,8,1)=3 ; lxyz_arr(3,8,1)=0
     lxyz_arr(1,9,1)=3 ; lxyz_arr(2,9,1)=5 ; lxyz_arr(3,9,1)=0
     lxyz_arr(1,10,1)=1 ; lxyz_arr(2,10,1)=7 ; lxyz_arr(3,10,1)=0
     lxyz_arr(1,11,1)=5 ; lxyz_arr(2,11,1)=1 ; lxyz_arr(3,11,1)=2
     lxyz_arr(1,12,1)=3 ; lxyz_arr(2,12,1)=3 ; lxyz_arr(3,12,1)=2
     lxyz_arr(1,13,1)=1 ; lxyz_arr(2,13,1)=5 ; lxyz_arr(3,13,1)=2
     lxyz_arr(1,14,1)=3 ; lxyz_arr(2,14,1)=1 ; lxyz_arr(3,14,1)=4
     lxyz_arr(1,15,1)=1 ; lxyz_arr(2,15,1)=3 ; lxyz_arr(3,15,1)=4
     lxyz_arr(1,16,1)=1 ; lxyz_arr(2,16,1)=1 ; lxyz_arr(3,16,1)=6
     fac_arr(1,1)=0.05462309935991350979048212d0
     fac_arr(2,1)=0.1092461987198270195809642d0
     fac_arr(3,1)=0.05462309935991350979048212d0
     fac_arr(4,1)=-0.0728307991465513463873095d0
     fac_arr(5,1)=-0.0728307991465513463873095d0
     fac_arr(6,1)=-0.1274538985064648561777916d0
     fac_arr(7,1)=-0.009103849893318918298413687d0/rhol**2d0
     fac_arr(8,1)=-0.02731154967995675489524106d0/rhol**2d0
     fac_arr(9,1)=-0.02731154967995675489524106d0/rhol**2d0
     fac_arr(10,1)=-0.009103849893318918298413687d0/rhol**2d0
     fac_arr(11,1)=0.01820769978663783659682737d0/rhol**2d0
     fac_arr(12,1)=0.03641539957327567319365475d0/rhol**2d0
     fac_arr(13,1)=0.01820769978663783659682737d0/rhol**2d0
     fac_arr(14,1)=0.06372694925323242808889581d0/rhol**2d0
     fac_arr(15,1)=0.06372694925323242808889581d0/rhol**2d0
     fac_arr(16,1)=0.03641539957327567319365475d0/rhol**2d0
     lxyz_arr(1,1,2)=6 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=4 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=2 ; lxyz_arr(2,3,2)=4 ; lxyz_arr(3,3,2)=0
     lxyz_arr(1,4,2)=0 ; lxyz_arr(2,4,2)=6 ; lxyz_arr(3,4,2)=0
     lxyz_arr(1,5,2)=4 ; lxyz_arr(2,5,2)=0 ; lxyz_arr(3,5,2)=2
     lxyz_arr(1,6,2)=2 ; lxyz_arr(2,6,2)=2 ; lxyz_arr(3,6,2)=2
     lxyz_arr(1,7,2)=0 ; lxyz_arr(2,7,2)=4 ; lxyz_arr(3,7,2)=2
     lxyz_arr(1,8,2)=2 ; lxyz_arr(2,8,2)=0 ; lxyz_arr(3,8,2)=4
     lxyz_arr(1,9,2)=0 ; lxyz_arr(2,9,2)=2 ; lxyz_arr(3,9,2)=4
     lxyz_arr(1,10,2)=0 ; lxyz_arr(2,10,2)=0 ; lxyz_arr(3,10,2)=6
     lxyz_arr(1,11,2)=6 ; lxyz_arr(2,11,2)=2 ; lxyz_arr(3,11,2)=0
     lxyz_arr(1,12,2)=4 ; lxyz_arr(2,12,2)=4 ; lxyz_arr(3,12,2)=0
     lxyz_arr(1,13,2)=2 ; lxyz_arr(2,13,2)=6 ; lxyz_arr(3,13,2)=0
     lxyz_arr(1,14,2)=0 ; lxyz_arr(2,14,2)=8 ; lxyz_arr(3,14,2)=0
     lxyz_arr(1,15,2)=4 ; lxyz_arr(2,15,2)=2 ; lxyz_arr(3,15,2)=2
     lxyz_arr(1,16,2)=2 ; lxyz_arr(2,16,2)=4 ; lxyz_arr(3,16,2)=2
     lxyz_arr(1,17,2)=0 ; lxyz_arr(2,17,2)=6 ; lxyz_arr(3,17,2)=2
     lxyz_arr(1,18,2)=2 ; lxyz_arr(2,18,2)=2 ; lxyz_arr(3,18,2)=4
     lxyz_arr(1,19,2)=0 ; lxyz_arr(2,19,2)=4 ; lxyz_arr(3,19,2)=4
     lxyz_arr(1,20,2)=0 ; lxyz_arr(2,20,2)=2 ; lxyz_arr(3,20,2)=6
     fac_arr(1,2)=0.009103849893318918298413687d0
     fac_arr(2,2)=0.08193464903987026468572318d0
     fac_arr(3,2)=0.1365577483997837744762053d0
     fac_arr(4,2)=0.06372694925323242808889581d0
     fac_arr(5,2)=-0.01820769978663783659682737d0
     fac_arr(6,2)=-0.1092461987198270195809642d0
     fac_arr(7,2)=-0.09103849893318918298413687d0
     fac_arr(8,2)=-0.06372694925323242808889581d0
     fac_arr(9,2)=-0.1911808477596972842666874d0
     fac_arr(10,2)=-0.03641539957327567319365475d0
     fac_arr(11,2)=-0.009103849893318918298413687d0/rhol**2d0
     fac_arr(12,2)=-0.02731154967995675489524106d0/rhol**2d0
     fac_arr(13,2)=-0.02731154967995675489524106d0/rhol**2d0
     fac_arr(14,2)=-0.009103849893318918298413687d0/rhol**2d0
     fac_arr(15,2)=0.01820769978663783659682737d0/rhol**2d0
     fac_arr(16,2)=0.03641539957327567319365475d0/rhol**2d0
     fac_arr(17,2)=0.01820769978663783659682737d0/rhol**2d0
     fac_arr(18,2)=0.06372694925323242808889581d0/rhol**2d0
     fac_arr(19,2)=0.06372694925323242808889581d0/rhol**2d0
     fac_arr(20,2)=0.03641539957327567319365475d0/rhol**2d0
     lxyz_arr(1,1,3)=4 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=2 ; lxyz_arr(2,2,3)=3 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=0 ; lxyz_arr(2,3,3)=5 ; lxyz_arr(3,3,3)=1
     lxyz_arr(1,4,3)=2 ; lxyz_arr(2,4,3)=1 ; lxyz_arr(3,4,3)=3
     lxyz_arr(1,5,3)=0 ; lxyz_arr(2,5,3)=3 ; lxyz_arr(3,5,3)=3
     lxyz_arr(1,6,3)=0 ; lxyz_arr(2,6,3)=1 ; lxyz_arr(3,6,3)=5
     lxyz_arr(1,7,3)=6 ; lxyz_arr(2,7,3)=1 ; lxyz_arr(3,7,3)=1
     lxyz_arr(1,8,3)=4 ; lxyz_arr(2,8,3)=3 ; lxyz_arr(3,8,3)=1
     lxyz_arr(1,9,3)=2 ; lxyz_arr(2,9,3)=5 ; lxyz_arr(3,9,3)=1
     lxyz_arr(1,10,3)=0 ; lxyz_arr(2,10,3)=7 ; lxyz_arr(3,10,3)=1
     lxyz_arr(1,11,3)=4 ; lxyz_arr(2,11,3)=1 ; lxyz_arr(3,11,3)=3
     lxyz_arr(1,12,3)=2 ; lxyz_arr(2,12,3)=3 ; lxyz_arr(3,12,3)=3
     lxyz_arr(1,13,3)=0 ; lxyz_arr(2,13,3)=5 ; lxyz_arr(3,13,3)=3
     lxyz_arr(1,14,3)=2 ; lxyz_arr(2,14,3)=1 ; lxyz_arr(3,14,3)=5
     lxyz_arr(1,15,3)=0 ; lxyz_arr(2,15,3)=3 ; lxyz_arr(3,15,3)=5
     lxyz_arr(1,16,3)=0 ; lxyz_arr(2,16,3)=1 ; lxyz_arr(3,16,3)=7
     fac_arr(1,3)=-0.03641539957327567319365475d0
     fac_arr(2,3)=-0.0728307991465513463873095d0
     fac_arr(3,3)=-0.03641539957327567319365475d0
     fac_arr(4,3)=-0.2549077970129297123555832d0
     fac_arr(5,3)=-0.2549077970129297123555832d0
     fac_arr(6,3)=-0.2184923974396540391619285d0
     fac_arr(7,3)=-0.009103849893318918298413687d0/rhol**2d0
     fac_arr(8,3)=-0.02731154967995675489524106d0/rhol**2d0
     fac_arr(9,3)=-0.02731154967995675489524106d0/rhol**2d0
     fac_arr(10,3)=-0.009103849893318918298413687d0/rhol**2d0
     fac_arr(11,3)=0.01820769978663783659682737d0/rhol**2d0
     fac_arr(12,3)=0.03641539957327567319365475d0/rhol**2d0
     fac_arr(13,3)=0.01820769978663783659682737d0/rhol**2d0
     fac_arr(14,3)=0.06372694925323242808889581d0/rhol**2d0
     fac_arr(15,3)=0.06372694925323242808889581d0/rhol**2d0
     fac_arr(16,3)=0.03641539957327567319365475d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.3 .and. m.eq.3) then
     nterm_arr(1)=16
     nterm_arr(2)=16
     nterm_arr(3)=20
     lxyz_arr(1,1,1)=5 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=1
     lxyz_arr(1,2,1)=3 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=1
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=4 ; lxyz_arr(3,3,1)=1
     lxyz_arr(1,4,1)=3 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=3
     lxyz_arr(1,5,1)=1 ; lxyz_arr(2,5,1)=2 ; lxyz_arr(3,5,1)=3
     lxyz_arr(1,6,1)=1 ; lxyz_arr(2,6,1)=0 ; lxyz_arr(3,6,1)=5
     lxyz_arr(1,7,1)=7 ; lxyz_arr(2,7,1)=0 ; lxyz_arr(3,7,1)=1
     lxyz_arr(1,8,1)=5 ; lxyz_arr(2,8,1)=2 ; lxyz_arr(3,8,1)=1
     lxyz_arr(1,9,1)=3 ; lxyz_arr(2,9,1)=4 ; lxyz_arr(3,9,1)=1
     lxyz_arr(1,10,1)=1 ; lxyz_arr(2,10,1)=6 ; lxyz_arr(3,10,1)=1
     lxyz_arr(1,11,1)=5 ; lxyz_arr(2,11,1)=0 ; lxyz_arr(3,11,1)=3
     lxyz_arr(1,12,1)=3 ; lxyz_arr(2,12,1)=2 ; lxyz_arr(3,12,1)=3
     lxyz_arr(1,13,1)=1 ; lxyz_arr(2,13,1)=4 ; lxyz_arr(3,13,1)=3
     lxyz_arr(1,14,1)=3 ; lxyz_arr(2,14,1)=0 ; lxyz_arr(3,14,1)=5
     lxyz_arr(1,15,1)=1 ; lxyz_arr(2,15,1)=2 ; lxyz_arr(3,15,1)=5
     lxyz_arr(1,16,1)=1 ; lxyz_arr(2,16,1)=0 ; lxyz_arr(3,16,1)=7
     fac_arr(1,1)=0.1337987216011345233133409d0
     fac_arr(2,1)=0.2675974432022690466266818d0
     fac_arr(3,1)=0.1337987216011345233133409d0
     fac_arr(4,1)=0.1189321969787862429451919d0
     fac_arr(5,1)=0.1189321969787862429451919d0
     fac_arr(6,1)=-0.01486652462234828036814899d0
     fac_arr(7,1)=-0.02229978693352242055222348d0/rhol**2d0
     fac_arr(8,1)=-0.06689936080056726165667044d0/rhol**2d0
     fac_arr(9,1)=-0.06689936080056726165667044d0/rhol**2d0
     fac_arr(10,1)=-0.02229978693352242055222348d0/rhol**2d0
     fac_arr(11,1)=-0.02973304924469656073629797d0/rhol**2d0
     fac_arr(12,1)=-0.05946609848939312147259594d0/rhol**2d0
     fac_arr(13,1)=-0.02973304924469656073629797d0/rhol**2d0
     fac_arr(14,1)=0.007433262311174140184074493d0/rhol**2d0
     fac_arr(15,1)=0.007433262311174140184074493d0/rhol**2d0
     fac_arr(16,1)=0.01486652462234828036814899d0/rhol**2d0
     lxyz_arr(1,1,2)=4 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=1
     lxyz_arr(1,2,2)=2 ; lxyz_arr(2,2,2)=3 ; lxyz_arr(3,2,2)=1
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=5 ; lxyz_arr(3,3,2)=1
     lxyz_arr(1,4,2)=2 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=3
     lxyz_arr(1,5,2)=0 ; lxyz_arr(2,5,2)=3 ; lxyz_arr(3,5,2)=3
     lxyz_arr(1,6,2)=0 ; lxyz_arr(2,6,2)=1 ; lxyz_arr(3,6,2)=5
     lxyz_arr(1,7,2)=6 ; lxyz_arr(2,7,2)=1 ; lxyz_arr(3,7,2)=1
     lxyz_arr(1,8,2)=4 ; lxyz_arr(2,8,2)=3 ; lxyz_arr(3,8,2)=1
     lxyz_arr(1,9,2)=2 ; lxyz_arr(2,9,2)=5 ; lxyz_arr(3,9,2)=1
     lxyz_arr(1,10,2)=0 ; lxyz_arr(2,10,2)=7 ; lxyz_arr(3,10,2)=1
     lxyz_arr(1,11,2)=4 ; lxyz_arr(2,11,2)=1 ; lxyz_arr(3,11,2)=3
     lxyz_arr(1,12,2)=2 ; lxyz_arr(2,12,2)=3 ; lxyz_arr(3,12,2)=3
     lxyz_arr(1,13,2)=0 ; lxyz_arr(2,13,2)=5 ; lxyz_arr(3,13,2)=3
     lxyz_arr(1,14,2)=2 ; lxyz_arr(2,14,2)=1 ; lxyz_arr(3,14,2)=5
     lxyz_arr(1,15,2)=0 ; lxyz_arr(2,15,2)=3 ; lxyz_arr(3,15,2)=5
     lxyz_arr(1,16,2)=0 ; lxyz_arr(2,16,2)=1 ; lxyz_arr(3,16,2)=7
     fac_arr(1,2)=0.1337987216011345233133409d0
     fac_arr(2,2)=0.2675974432022690466266818d0
     fac_arr(3,2)=0.1337987216011345233133409d0
     fac_arr(4,2)=0.1189321969787862429451919d0
     fac_arr(5,2)=0.1189321969787862429451919d0
     fac_arr(6,2)=-0.01486652462234828036814899d0
     fac_arr(7,2)=-0.02229978693352242055222348d0/rhol**2d0
     fac_arr(8,2)=-0.06689936080056726165667044d0/rhol**2d0
     fac_arr(9,2)=-0.06689936080056726165667044d0/rhol**2d0
     fac_arr(10,2)=-0.02229978693352242055222348d0/rhol**2d0
     fac_arr(11,2)=-0.02973304924469656073629797d0/rhol**2d0
     fac_arr(12,2)=-0.05946609848939312147259594d0/rhol**2d0
     fac_arr(13,2)=-0.02973304924469656073629797d0/rhol**2d0
     fac_arr(14,2)=0.007433262311174140184074493d0/rhol**2d0
     fac_arr(15,2)=0.007433262311174140184074493d0/rhol**2d0
     fac_arr(16,2)=0.01486652462234828036814899d0/rhol**2d0
     lxyz_arr(1,1,3)=6 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=4 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=0
     lxyz_arr(1,3,3)=2 ; lxyz_arr(2,3,3)=4 ; lxyz_arr(3,3,3)=0
     lxyz_arr(1,4,3)=0 ; lxyz_arr(2,4,3)=6 ; lxyz_arr(3,4,3)=0
     lxyz_arr(1,5,3)=4 ; lxyz_arr(2,5,3)=0 ; lxyz_arr(3,5,3)=2
     lxyz_arr(1,6,3)=2 ; lxyz_arr(2,6,3)=2 ; lxyz_arr(3,6,3)=2
     lxyz_arr(1,7,3)=0 ; lxyz_arr(2,7,3)=4 ; lxyz_arr(3,7,3)=2
     lxyz_arr(1,8,3)=2 ; lxyz_arr(2,8,3)=0 ; lxyz_arr(3,8,3)=4
     lxyz_arr(1,9,3)=0 ; lxyz_arr(2,9,3)=2 ; lxyz_arr(3,9,3)=4
     lxyz_arr(1,10,3)=0 ; lxyz_arr(2,10,3)=0 ; lxyz_arr(3,10,3)=6
     lxyz_arr(1,11,3)=6 ; lxyz_arr(2,11,3)=0 ; lxyz_arr(3,11,3)=2
     lxyz_arr(1,12,3)=4 ; lxyz_arr(2,12,3)=2 ; lxyz_arr(3,12,3)=2
     lxyz_arr(1,13,3)=2 ; lxyz_arr(2,13,3)=4 ; lxyz_arr(3,13,3)=2
     lxyz_arr(1,14,3)=0 ; lxyz_arr(2,14,3)=6 ; lxyz_arr(3,14,3)=2
     lxyz_arr(1,15,3)=4 ; lxyz_arr(2,15,3)=0 ; lxyz_arr(3,15,3)=4
     lxyz_arr(1,16,3)=2 ; lxyz_arr(2,16,3)=2 ; lxyz_arr(3,16,3)=4
     lxyz_arr(1,17,3)=0 ; lxyz_arr(2,17,3)=4 ; lxyz_arr(3,17,3)=4
     lxyz_arr(1,18,3)=2 ; lxyz_arr(2,18,3)=0 ; lxyz_arr(3,18,3)=6
     lxyz_arr(1,19,3)=0 ; lxyz_arr(2,19,3)=2 ; lxyz_arr(3,19,3)=6
     lxyz_arr(1,20,3)=0 ; lxyz_arr(2,20,3)=0 ; lxyz_arr(3,20,3)=8
     fac_arr(1,3)=0.02229978693352242055222348d0
     fac_arr(2,3)=0.06689936080056726165667044d0
     fac_arr(3,3)=0.06689936080056726165667044d0
     fac_arr(4,3)=0.02229978693352242055222348d0
     fac_arr(5,3)=0.08919914773408968220889392d0
     fac_arr(6,3)=0.1783982954681793644177878d0
     fac_arr(7,3)=0.08919914773408968220889392d0
     fac_arr(8,3)=-0.03716631155587070092037247d0
     fac_arr(9,3)=-0.03716631155587070092037247d0
     fac_arr(10,3)=-0.1040656723564379625770429d0
     fac_arr(11,3)=-0.02229978693352242055222348d0/rhol**2d0
     fac_arr(12,3)=-0.06689936080056726165667044d0/rhol**2d0
     fac_arr(13,3)=-0.06689936080056726165667044d0/rhol**2d0
     fac_arr(14,3)=-0.02229978693352242055222348d0/rhol**2d0
     fac_arr(15,3)=-0.02973304924469656073629797d0/rhol**2d0
     fac_arr(16,3)=-0.05946609848939312147259594d0/rhol**2d0
     fac_arr(17,3)=-0.02973304924469656073629797d0/rhol**2d0
     fac_arr(18,3)=0.007433262311174140184074493d0/rhol**2d0
     fac_arr(19,3)=0.007433262311174140184074493d0/rhol**2d0
     fac_arr(20,3)=0.01486652462234828036814899d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.3 .and. m.eq.4) then
     nterm_arr(1)=18
     nterm_arr(2)=15
     nterm_arr(3)=14
     lxyz_arr(1,1,1)=6 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=4 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=2 ; lxyz_arr(2,3,1)=4 ; lxyz_arr(3,3,1)=0
     lxyz_arr(1,4,1)=0 ; lxyz_arr(2,4,1)=6 ; lxyz_arr(3,4,1)=0
     lxyz_arr(1,5,1)=4 ; lxyz_arr(2,5,1)=0 ; lxyz_arr(3,5,1)=2
     lxyz_arr(1,6,1)=2 ; lxyz_arr(2,6,1)=2 ; lxyz_arr(3,6,1)=2
     lxyz_arr(1,7,1)=0 ; lxyz_arr(2,7,1)=4 ; lxyz_arr(3,7,1)=2
     lxyz_arr(1,8,1)=2 ; lxyz_arr(2,8,1)=0 ; lxyz_arr(3,8,1)=4
     lxyz_arr(1,9,1)=0 ; lxyz_arr(2,9,1)=2 ; lxyz_arr(3,9,1)=4
     lxyz_arr(1,10,1)=8 ; lxyz_arr(2,10,1)=0 ; lxyz_arr(3,10,1)=0
     lxyz_arr(1,11,1)=6 ; lxyz_arr(2,11,1)=2 ; lxyz_arr(3,11,1)=0
     lxyz_arr(1,12,1)=4 ; lxyz_arr(2,12,1)=4 ; lxyz_arr(3,12,1)=0
     lxyz_arr(1,13,1)=2 ; lxyz_arr(2,13,1)=6 ; lxyz_arr(3,13,1)=0
     lxyz_arr(1,14,1)=6 ; lxyz_arr(2,14,1)=0 ; lxyz_arr(3,14,1)=2
     lxyz_arr(1,15,1)=4 ; lxyz_arr(2,15,1)=2 ; lxyz_arr(3,15,1)=2
     lxyz_arr(1,16,1)=2 ; lxyz_arr(2,16,1)=4 ; lxyz_arr(3,16,1)=2
     lxyz_arr(1,17,1)=4 ; lxyz_arr(2,17,1)=0 ; lxyz_arr(3,17,1)=4
     lxyz_arr(1,18,1)=2 ; lxyz_arr(2,18,1)=2 ; lxyz_arr(3,18,1)=4
     fac_arr(1,1)=0.08227113772079145865717289d0
     fac_arr(2,1)=-0.05876509837199389904083778d0
     fac_arr(3,1)=-0.1762952951159816971225133d0
     fac_arr(4,1)=-0.03525905902319633942450267d0
     fac_arr(5,1)=0.1175301967439877980816756d0
     fac_arr(6,1)=-0.1410362360927853576980107d0
     fac_arr(7,1)=-0.07051811804639267884900533d0
     fac_arr(8,1)=0.03525905902319633942450267d0
     fac_arr(9,1)=-0.03525905902319633942450267d0
     fac_arr(10,1)=-0.01175301967439877980816756d0/rhol**2d0
     fac_arr(11,1)=0.01175301967439877980816756d0/rhol**2d0
     fac_arr(12,1)=0.05876509837199389904083778d0/rhol**2d0
     fac_arr(13,1)=0.03525905902319633942450267d0/rhol**2d0
     fac_arr(14,1)=-0.02350603934879755961633511d0/rhol**2d0
     fac_arr(15,1)=0.04701207869759511923267022d0/rhol**2d0
     fac_arr(16,1)=0.07051811804639267884900533d0/rhol**2d0
     fac_arr(17,1)=-0.01175301967439877980816756d0/rhol**2d0
     fac_arr(18,1)=0.03525905902319633942450267d0/rhol**2d0
     lxyz_arr(1,1,2)=5 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=3 ; lxyz_arr(2,2,2)=3 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=1 ; lxyz_arr(2,3,2)=5 ; lxyz_arr(3,3,2)=0
     lxyz_arr(1,4,2)=3 ; lxyz_arr(2,4,2)=1 ; lxyz_arr(3,4,2)=2
     lxyz_arr(1,5,2)=1 ; lxyz_arr(2,5,2)=3 ; lxyz_arr(3,5,2)=2
     lxyz_arr(1,6,2)=1 ; lxyz_arr(2,6,2)=1 ; lxyz_arr(3,6,2)=4
     lxyz_arr(1,7,2)=7 ; lxyz_arr(2,7,2)=1 ; lxyz_arr(3,7,2)=0
     lxyz_arr(1,8,2)=5 ; lxyz_arr(2,8,2)=3 ; lxyz_arr(3,8,2)=0
     lxyz_arr(1,9,2)=3 ; lxyz_arr(2,9,2)=5 ; lxyz_arr(3,9,2)=0
     lxyz_arr(1,10,2)=1 ; lxyz_arr(2,10,2)=7 ; lxyz_arr(3,10,2)=0
     lxyz_arr(1,11,2)=5 ; lxyz_arr(2,11,2)=1 ; lxyz_arr(3,11,2)=2
     lxyz_arr(1,12,2)=3 ; lxyz_arr(2,12,2)=3 ; lxyz_arr(3,12,2)=2
     lxyz_arr(1,13,2)=1 ; lxyz_arr(2,13,2)=5 ; lxyz_arr(3,13,2)=2
     lxyz_arr(1,14,2)=3 ; lxyz_arr(2,14,2)=1 ; lxyz_arr(3,14,2)=4
     lxyz_arr(1,15,2)=1 ; lxyz_arr(2,15,2)=3 ; lxyz_arr(3,15,2)=4
     fac_arr(1,2)=-0.02350603934879755961633511d0
     fac_arr(2,2)=-0.2350603934879755961633511d0
     fac_arr(3,2)=-0.211554354139178036547016d0
     fac_arr(4,2)=-0.09402415739519023846534044d0
     fac_arr(5,2)=-0.2820724721855707153960213d0
     fac_arr(6,2)=-0.07051811804639267884900533d0
     fac_arr(7,2)=-0.01175301967439877980816756d0/rhol**2d0
     fac_arr(8,2)=0.01175301967439877980816756d0/rhol**2d0
     fac_arr(9,2)=0.05876509837199389904083778d0/rhol**2d0
     fac_arr(10,2)=0.03525905902319633942450267d0/rhol**2d0
     fac_arr(11,2)=-0.02350603934879755961633511d0/rhol**2d0
     fac_arr(12,2)=0.04701207869759511923267022d0/rhol**2d0
     fac_arr(13,2)=0.07051811804639267884900533d0/rhol**2d0
     fac_arr(14,2)=-0.01175301967439877980816756d0/rhol**2d0
     fac_arr(15,2)=0.03525905902319633942450267d0/rhol**2d0
     lxyz_arr(1,1,3)=5 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=3 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=1 ; lxyz_arr(2,3,3)=4 ; lxyz_arr(3,3,3)=1
     lxyz_arr(1,4,3)=3 ; lxyz_arr(2,4,3)=0 ; lxyz_arr(3,4,3)=3
     lxyz_arr(1,5,3)=1 ; lxyz_arr(2,5,3)=2 ; lxyz_arr(3,5,3)=3
     lxyz_arr(1,6,3)=7 ; lxyz_arr(2,6,3)=0 ; lxyz_arr(3,6,3)=1
     lxyz_arr(1,7,3)=5 ; lxyz_arr(2,7,3)=2 ; lxyz_arr(3,7,3)=1
     lxyz_arr(1,8,3)=3 ; lxyz_arr(2,8,3)=4 ; lxyz_arr(3,8,3)=1
     lxyz_arr(1,9,3)=1 ; lxyz_arr(2,9,3)=6 ; lxyz_arr(3,9,3)=1
     lxyz_arr(1,10,3)=5 ; lxyz_arr(2,10,3)=0 ; lxyz_arr(3,10,3)=3
     lxyz_arr(1,11,3)=3 ; lxyz_arr(2,11,3)=2 ; lxyz_arr(3,11,3)=3
     lxyz_arr(1,12,3)=1 ; lxyz_arr(2,12,3)=4 ; lxyz_arr(3,12,3)=3
     lxyz_arr(1,13,3)=3 ; lxyz_arr(2,13,3)=0 ; lxyz_arr(3,13,3)=5
     lxyz_arr(1,14,3)=1 ; lxyz_arr(2,14,3)=2 ; lxyz_arr(3,14,3)=5
     fac_arr(1,3)=0.04701207869759511923267022d0
     fac_arr(2,3)=-0.09402415739519023846534044d0
     fac_arr(3,3)=-0.1410362360927853576980107d0
     fac_arr(4,3)=0.04701207869759511923267022d0
     fac_arr(5,3)=-0.1410362360927853576980107d0
     fac_arr(6,3)=-0.01175301967439877980816756d0/rhol**2d0
     fac_arr(7,3)=0.01175301967439877980816756d0/rhol**2d0
     fac_arr(8,3)=0.05876509837199389904083778d0/rhol**2d0
     fac_arr(9,3)=0.03525905902319633942450267d0/rhol**2d0
     fac_arr(10,3)=-0.02350603934879755961633511d0/rhol**2d0
     fac_arr(11,3)=0.04701207869759511923267022d0/rhol**2d0
     fac_arr(12,3)=0.07051811804639267884900533d0/rhol**2d0
     fac_arr(13,3)=-0.01175301967439877980816756d0/rhol**2d0
     fac_arr(14,3)=0.03525905902319633942450267d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.3 .and. m.eq.5) then
     nterm_arr(1)=15
     nterm_arr(2)=18
     nterm_arr(3)=14
     lxyz_arr(1,1,1)=5 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=0
     lxyz_arr(1,2,1)=3 ; lxyz_arr(2,2,1)=3 ; lxyz_arr(3,2,1)=0
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=5 ; lxyz_arr(3,3,1)=0
     lxyz_arr(1,4,1)=3 ; lxyz_arr(2,4,1)=1 ; lxyz_arr(3,4,1)=2
     lxyz_arr(1,5,1)=1 ; lxyz_arr(2,5,1)=3 ; lxyz_arr(3,5,1)=2
     lxyz_arr(1,6,1)=1 ; lxyz_arr(2,6,1)=1 ; lxyz_arr(3,6,1)=4
     lxyz_arr(1,7,1)=7 ; lxyz_arr(2,7,1)=1 ; lxyz_arr(3,7,1)=0
     lxyz_arr(1,8,1)=5 ; lxyz_arr(2,8,1)=3 ; lxyz_arr(3,8,1)=0
     lxyz_arr(1,9,1)=3 ; lxyz_arr(2,9,1)=5 ; lxyz_arr(3,9,1)=0
     lxyz_arr(1,10,1)=1 ; lxyz_arr(2,10,1)=7 ; lxyz_arr(3,10,1)=0
     lxyz_arr(1,11,1)=5 ; lxyz_arr(2,11,1)=1 ; lxyz_arr(3,11,1)=2
     lxyz_arr(1,12,1)=3 ; lxyz_arr(2,12,1)=3 ; lxyz_arr(3,12,1)=2
     lxyz_arr(1,13,1)=1 ; lxyz_arr(2,13,1)=5 ; lxyz_arr(3,13,1)=2
     lxyz_arr(1,14,1)=3 ; lxyz_arr(2,14,1)=1 ; lxyz_arr(3,14,1)=4
     lxyz_arr(1,15,1)=1 ; lxyz_arr(2,15,1)=3 ; lxyz_arr(3,15,1)=4
     fac_arr(1,1)=-0.211554354139178036547016d0
     fac_arr(2,1)=-0.2350603934879755961633511d0
     fac_arr(3,1)=-0.02350603934879755961633511d0
     fac_arr(4,1)=-0.2820724721855707153960213d0
     fac_arr(5,1)=-0.09402415739519023846534044d0
     fac_arr(6,1)=-0.07051811804639267884900533d0
     fac_arr(7,1)=0.03525905902319633942450267d0/rhol**2d0
     fac_arr(8,1)=0.05876509837199389904083778d0/rhol**2d0
     fac_arr(9,1)=0.01175301967439877980816756d0/rhol**2d0
     fac_arr(10,1)=-0.01175301967439877980816756d0/rhol**2d0
     fac_arr(11,1)=0.07051811804639267884900533d0/rhol**2d0
     fac_arr(12,1)=0.04701207869759511923267022d0/rhol**2d0
     fac_arr(13,1)=-0.02350603934879755961633511d0/rhol**2d0
     fac_arr(14,1)=0.03525905902319633942450267d0/rhol**2d0
     fac_arr(15,1)=-0.01175301967439877980816756d0/rhol**2d0
     lxyz_arr(1,1,2)=6 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=0
     lxyz_arr(1,2,2)=4 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=0
     lxyz_arr(1,3,2)=2 ; lxyz_arr(2,3,2)=4 ; lxyz_arr(3,3,2)=0
     lxyz_arr(1,4,2)=0 ; lxyz_arr(2,4,2)=6 ; lxyz_arr(3,4,2)=0
     lxyz_arr(1,5,2)=4 ; lxyz_arr(2,5,2)=0 ; lxyz_arr(3,5,2)=2
     lxyz_arr(1,6,2)=2 ; lxyz_arr(2,6,2)=2 ; lxyz_arr(3,6,2)=2
     lxyz_arr(1,7,2)=0 ; lxyz_arr(2,7,2)=4 ; lxyz_arr(3,7,2)=2
     lxyz_arr(1,8,2)=2 ; lxyz_arr(2,8,2)=0 ; lxyz_arr(3,8,2)=4
     lxyz_arr(1,9,2)=0 ; lxyz_arr(2,9,2)=2 ; lxyz_arr(3,9,2)=4
     lxyz_arr(1,10,2)=6 ; lxyz_arr(2,10,2)=2 ; lxyz_arr(3,10,2)=0
     lxyz_arr(1,11,2)=4 ; lxyz_arr(2,11,2)=4 ; lxyz_arr(3,11,2)=0
     lxyz_arr(1,12,2)=2 ; lxyz_arr(2,12,2)=6 ; lxyz_arr(3,12,2)=0
     lxyz_arr(1,13,2)=0 ; lxyz_arr(2,13,2)=8 ; lxyz_arr(3,13,2)=0
     lxyz_arr(1,14,2)=4 ; lxyz_arr(2,14,2)=2 ; lxyz_arr(3,14,2)=2
     lxyz_arr(1,15,2)=2 ; lxyz_arr(2,15,2)=4 ; lxyz_arr(3,15,2)=2
     lxyz_arr(1,16,2)=0 ; lxyz_arr(2,16,2)=6 ; lxyz_arr(3,16,2)=2
     lxyz_arr(1,17,2)=2 ; lxyz_arr(2,17,2)=2 ; lxyz_arr(3,17,2)=4
     lxyz_arr(1,18,2)=0 ; lxyz_arr(2,18,2)=4 ; lxyz_arr(3,18,2)=4
     fac_arr(1,2)=-0.03525905902319633942450267d0
     fac_arr(2,2)=-0.1762952951159816971225133d0
     fac_arr(3,2)=-0.05876509837199389904083778d0
     fac_arr(4,2)=0.08227113772079145865717289d0
     fac_arr(5,2)=-0.07051811804639267884900533d0
     fac_arr(6,2)=-0.1410362360927853576980107d0
     fac_arr(7,2)=0.1175301967439877980816756d0
     fac_arr(8,2)=-0.03525905902319633942450267d0
     fac_arr(9,2)=0.03525905902319633942450267d0
     fac_arr(10,2)=0.03525905902319633942450267d0/rhol**2d0
     fac_arr(11,2)=0.05876509837199389904083778d0/rhol**2d0
     fac_arr(12,2)=0.01175301967439877980816756d0/rhol**2d0
     fac_arr(13,2)=-0.01175301967439877980816756d0/rhol**2d0
     fac_arr(14,2)=0.07051811804639267884900533d0/rhol**2d0
     fac_arr(15,2)=0.04701207869759511923267022d0/rhol**2d0
     fac_arr(16,2)=-0.02350603934879755961633511d0/rhol**2d0
     fac_arr(17,2)=0.03525905902319633942450267d0/rhol**2d0
     fac_arr(18,2)=-0.01175301967439877980816756d0/rhol**2d0
     lxyz_arr(1,1,3)=4 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=1
     lxyz_arr(1,2,3)=2 ; lxyz_arr(2,2,3)=3 ; lxyz_arr(3,2,3)=1
     lxyz_arr(1,3,3)=0 ; lxyz_arr(2,3,3)=5 ; lxyz_arr(3,3,3)=1
     lxyz_arr(1,4,3)=2 ; lxyz_arr(2,4,3)=1 ; lxyz_arr(3,4,3)=3
     lxyz_arr(1,5,3)=0 ; lxyz_arr(2,5,3)=3 ; lxyz_arr(3,5,3)=3
     lxyz_arr(1,6,3)=6 ; lxyz_arr(2,6,3)=1 ; lxyz_arr(3,6,3)=1
     lxyz_arr(1,7,3)=4 ; lxyz_arr(2,7,3)=3 ; lxyz_arr(3,7,3)=1
     lxyz_arr(1,8,3)=2 ; lxyz_arr(2,8,3)=5 ; lxyz_arr(3,8,3)=1
     lxyz_arr(1,9,3)=0 ; lxyz_arr(2,9,3)=7 ; lxyz_arr(3,9,3)=1
     lxyz_arr(1,10,3)=4 ; lxyz_arr(2,10,3)=1 ; lxyz_arr(3,10,3)=3
     lxyz_arr(1,11,3)=2 ; lxyz_arr(2,11,3)=3 ; lxyz_arr(3,11,3)=3
     lxyz_arr(1,12,3)=0 ; lxyz_arr(2,12,3)=5 ; lxyz_arr(3,12,3)=3
     lxyz_arr(1,13,3)=2 ; lxyz_arr(2,13,3)=1 ; lxyz_arr(3,13,3)=5
     lxyz_arr(1,14,3)=0 ; lxyz_arr(2,14,3)=3 ; lxyz_arr(3,14,3)=5
     fac_arr(1,3)=-0.1410362360927853576980107d0
     fac_arr(2,3)=-0.09402415739519023846534044d0
     fac_arr(3,3)=0.04701207869759511923267022d0
     fac_arr(4,3)=-0.1410362360927853576980107d0
     fac_arr(5,3)=0.04701207869759511923267022d0
     fac_arr(6,3)=0.03525905902319633942450267d0/rhol**2d0
     fac_arr(7,3)=0.05876509837199389904083778d0/rhol**2d0
     fac_arr(8,3)=0.01175301967439877980816756d0/rhol**2d0
     fac_arr(9,3)=-0.01175301967439877980816756d0/rhol**2d0
     fac_arr(10,3)=0.07051811804639267884900533d0/rhol**2d0
     fac_arr(11,3)=0.04701207869759511923267022d0/rhol**2d0
     fac_arr(12,3)=-0.02350603934879755961633511d0/rhol**2d0
     fac_arr(13,3)=0.03525905902319633942450267d0/rhol**2d0
     fac_arr(14,3)=-0.01175301967439877980816756d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.3 .and. m.eq.6) then
     nterm_arr(1)=13
     nterm_arr(2)=13
     nterm_arr(3)=16
     lxyz_arr(1,1,1)=5 ; lxyz_arr(2,1,1)=0 ; lxyz_arr(3,1,1)=1
     lxyz_arr(1,2,1)=3 ; lxyz_arr(2,2,1)=2 ; lxyz_arr(3,2,1)=1
     lxyz_arr(1,3,1)=1 ; lxyz_arr(2,3,1)=4 ; lxyz_arr(3,3,1)=1
     lxyz_arr(1,4,1)=3 ; lxyz_arr(2,4,1)=0 ; lxyz_arr(3,4,1)=3
     lxyz_arr(1,5,1)=1 ; lxyz_arr(2,5,1)=0 ; lxyz_arr(3,5,1)=5
     lxyz_arr(1,6,1)=7 ; lxyz_arr(2,6,1)=0 ; lxyz_arr(3,6,1)=1
     lxyz_arr(1,7,1)=5 ; lxyz_arr(2,7,1)=2 ; lxyz_arr(3,7,1)=1
     lxyz_arr(1,8,1)=3 ; lxyz_arr(2,8,1)=4 ; lxyz_arr(3,8,1)=1
     lxyz_arr(1,9,1)=1 ; lxyz_arr(2,9,1)=6 ; lxyz_arr(3,9,1)=1
     lxyz_arr(1,10,1)=5 ; lxyz_arr(2,10,1)=0 ; lxyz_arr(3,10,1)=3
     lxyz_arr(1,11,1)=1 ; lxyz_arr(2,11,1)=4 ; lxyz_arr(3,11,1)=3
     lxyz_arr(1,12,1)=3 ; lxyz_arr(2,12,1)=0 ; lxyz_arr(3,12,1)=5
     lxyz_arr(1,13,1)=1 ; lxyz_arr(2,13,1)=2 ; lxyz_arr(3,13,1)=5
     fac_arr(1,1)=0.1727334068350121925245643d0
     fac_arr(2,1)=0.1151556045566747950163762d0
     fac_arr(3,1)=-0.05757780227833739750818811d0
     fac_arr(4,1)=0.2303112091133495900327524d0
     fac_arr(5,1)=0.05757780227833739750818811d0
     fac_arr(6,1)=-0.02878890113916869875409405d0/rhol**2d0
     fac_arr(7,1)=-0.02878890113916869875409405d0/rhol**2d0
     fac_arr(8,1)=0.02878890113916869875409405d0/rhol**2d0
     fac_arr(9,1)=0.02878890113916869875409405d0/rhol**2d0
     fac_arr(10,1)=-0.05757780227833739750818811d0/rhol**2d0
     fac_arr(11,1)=0.05757780227833739750818811d0/rhol**2d0
     fac_arr(12,1)=-0.02878890113916869875409405d0/rhol**2d0
     fac_arr(13,1)=0.02878890113916869875409405d0/rhol**2d0
     lxyz_arr(1,1,2)=4 ; lxyz_arr(2,1,2)=1 ; lxyz_arr(3,1,2)=1
     lxyz_arr(1,2,2)=2 ; lxyz_arr(2,2,2)=3 ; lxyz_arr(3,2,2)=1
     lxyz_arr(1,3,2)=0 ; lxyz_arr(2,3,2)=5 ; lxyz_arr(3,3,2)=1
     lxyz_arr(1,4,2)=0 ; lxyz_arr(2,4,2)=3 ; lxyz_arr(3,4,2)=3
     lxyz_arr(1,5,2)=0 ; lxyz_arr(2,5,2)=1 ; lxyz_arr(3,5,2)=5
     lxyz_arr(1,6,2)=6 ; lxyz_arr(2,6,2)=1 ; lxyz_arr(3,6,2)=1
     lxyz_arr(1,7,2)=4 ; lxyz_arr(2,7,2)=3 ; lxyz_arr(3,7,2)=1
     lxyz_arr(1,8,2)=2 ; lxyz_arr(2,8,2)=5 ; lxyz_arr(3,8,2)=1
     lxyz_arr(1,9,2)=0 ; lxyz_arr(2,9,2)=7 ; lxyz_arr(3,9,2)=1
     lxyz_arr(1,10,2)=4 ; lxyz_arr(2,10,2)=1 ; lxyz_arr(3,10,2)=3
     lxyz_arr(1,11,2)=0 ; lxyz_arr(2,11,2)=5 ; lxyz_arr(3,11,2)=3
     lxyz_arr(1,12,2)=2 ; lxyz_arr(2,12,2)=1 ; lxyz_arr(3,12,2)=5
     lxyz_arr(1,13,2)=0 ; lxyz_arr(2,13,2)=3 ; lxyz_arr(3,13,2)=5
     fac_arr(1,2)=0.05757780227833739750818811d0
     fac_arr(2,2)=-0.1151556045566747950163762d0
     fac_arr(3,2)=-0.1727334068350121925245643d0
     fac_arr(4,2)=-0.2303112091133495900327524d0
     fac_arr(5,2)=-0.05757780227833739750818811d0
     fac_arr(6,2)=-0.02878890113916869875409405d0/rhol**2d0
     fac_arr(7,2)=-0.02878890113916869875409405d0/rhol**2d0
     fac_arr(8,2)=0.02878890113916869875409405d0/rhol**2d0
     fac_arr(9,2)=0.02878890113916869875409405d0/rhol**2d0
     fac_arr(10,2)=-0.05757780227833739750818811d0/rhol**2d0
     fac_arr(11,2)=0.05757780227833739750818811d0/rhol**2d0
     fac_arr(12,2)=-0.02878890113916869875409405d0/rhol**2d0
     fac_arr(13,2)=0.02878890113916869875409405d0/rhol**2d0
     lxyz_arr(1,1,3)=6 ; lxyz_arr(2,1,3)=0 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=4 ; lxyz_arr(2,2,3)=2 ; lxyz_arr(3,2,3)=0
     lxyz_arr(1,3,3)=2 ; lxyz_arr(2,3,3)=4 ; lxyz_arr(3,3,3)=0
     lxyz_arr(1,4,3)=0 ; lxyz_arr(2,4,3)=6 ; lxyz_arr(3,4,3)=0
     lxyz_arr(1,5,3)=4 ; lxyz_arr(2,5,3)=0 ; lxyz_arr(3,5,3)=2
     lxyz_arr(1,6,3)=0 ; lxyz_arr(2,6,3)=4 ; lxyz_arr(3,6,3)=2
     lxyz_arr(1,7,3)=2 ; lxyz_arr(2,7,3)=0 ; lxyz_arr(3,7,3)=4
     lxyz_arr(1,8,3)=0 ; lxyz_arr(2,8,3)=2 ; lxyz_arr(3,8,3)=4
     lxyz_arr(1,9,3)=6 ; lxyz_arr(2,9,3)=0 ; lxyz_arr(3,9,3)=2
     lxyz_arr(1,10,3)=4 ; lxyz_arr(2,10,3)=2 ; lxyz_arr(3,10,3)=2
     lxyz_arr(1,11,3)=2 ; lxyz_arr(2,11,3)=4 ; lxyz_arr(3,11,3)=2
     lxyz_arr(1,12,3)=0 ; lxyz_arr(2,12,3)=6 ; lxyz_arr(3,12,3)=2
     lxyz_arr(1,13,3)=4 ; lxyz_arr(2,13,3)=0 ; lxyz_arr(3,13,3)=4
     lxyz_arr(1,14,3)=0 ; lxyz_arr(2,14,3)=4 ; lxyz_arr(3,14,3)=4
     lxyz_arr(1,15,3)=2 ; lxyz_arr(2,15,3)=0 ; lxyz_arr(3,15,3)=6
     lxyz_arr(1,16,3)=0 ; lxyz_arr(2,16,3)=2 ; lxyz_arr(3,16,3)=6
     fac_arr(1,3)=0.02878890113916869875409405d0
     fac_arr(2,3)=0.02878890113916869875409405d0
     fac_arr(3,3)=-0.02878890113916869875409405d0
     fac_arr(4,3)=-0.02878890113916869875409405d0
     fac_arr(5,3)=0.1727334068350121925245643d0
     fac_arr(6,3)=-0.1727334068350121925245643d0
     fac_arr(7,3)=0.1439445056958434937704703d0
     fac_arr(8,3)=-0.1439445056958434937704703d0
     fac_arr(9,3)=-0.02878890113916869875409405d0/rhol**2d0
     fac_arr(10,3)=-0.02878890113916869875409405d0/rhol**2d0
     fac_arr(11,3)=0.02878890113916869875409405d0/rhol**2d0
     fac_arr(12,3)=0.02878890113916869875409405d0/rhol**2d0
     fac_arr(13,3)=-0.05757780227833739750818811d0/rhol**2d0
     fac_arr(14,3)=0.05757780227833739750818811d0/rhol**2d0
     fac_arr(15,3)=-0.02878890113916869875409405d0/rhol**2d0
     fac_arr(16,3)=0.02878890113916869875409405d0/rhol**2d0
  else if (l.eq.4 .and. i.eq.3 .and. m.eq.7) then
     nterm_arr(1)=12
     nterm_arr(2)=12
     nterm_arr(3)=12
     lxyz_arr(1,1,1)=4 ; lxyz_arr(2,1,1)=1 ; lxyz_arr(3,1,1)=1
     lxyz_arr(1,2,1)=2 ; lxyz_arr(2,2,1)=3 ; lxyz_arr(3,2,1)=1
     lxyz_arr(1,3,1)=0 ; lxyz_arr(2,3,1)=5 ; lxyz_arr(3,3,1)=1
     lxyz_arr(1,4,1)=2 ; lxyz_arr(2,4,1)=1 ; lxyz_arr(3,4,1)=3
     lxyz_arr(1,5,1)=0 ; lxyz_arr(2,5,1)=3 ; lxyz_arr(3,5,1)=3
     lxyz_arr(1,6,1)=0 ; lxyz_arr(2,6,1)=1 ; lxyz_arr(3,6,1)=5
     lxyz_arr(1,7,1)=6 ; lxyz_arr(2,7,1)=1 ; lxyz_arr(3,7,1)=1
     lxyz_arr(1,8,1)=4 ; lxyz_arr(2,8,1)=3 ; lxyz_arr(3,8,1)=1
     lxyz_arr(1,9,1)=2 ; lxyz_arr(2,9,1)=5 ; lxyz_arr(3,9,1)=1
     lxyz_arr(1,10,1)=4 ; lxyz_arr(2,10,1)=1 ; lxyz_arr(3,10,1)=3
     lxyz_arr(1,11,1)=2 ; lxyz_arr(2,11,1)=3 ; lxyz_arr(3,11,1)=3
     lxyz_arr(1,12,1)=2 ; lxyz_arr(2,12,1)=1 ; lxyz_arr(3,12,1)=5
     fac_arr(1,1)=0.2878890113916869875409405d0
     fac_arr(2,1)=0.3454668136700243850491286d0
     fac_arr(3,1)=0.05757780227833739750818811d0
     fac_arr(4,1)=0.3454668136700243850491286d0
     fac_arr(5,1)=0.1151556045566747950163762d0
     fac_arr(6,1)=0.05757780227833739750818811d0
     fac_arr(7,1)=-0.05757780227833739750818811d0/rhol**2d0
     fac_arr(8,1)=-0.1151556045566747950163762d0/rhol**2d0
     fac_arr(9,1)=-0.05757780227833739750818811d0/rhol**2d0
     fac_arr(10,1)=-0.1151556045566747950163762d0/rhol**2d0
     fac_arr(11,1)=-0.1151556045566747950163762d0/rhol**2d0
     fac_arr(12,1)=-0.05757780227833739750818811d0/rhol**2d0
     lxyz_arr(1,1,2)=5 ; lxyz_arr(2,1,2)=0 ; lxyz_arr(3,1,2)=1
     lxyz_arr(1,2,2)=3 ; lxyz_arr(2,2,2)=2 ; lxyz_arr(3,2,2)=1
     lxyz_arr(1,3,2)=1 ; lxyz_arr(2,3,2)=4 ; lxyz_arr(3,3,2)=1
     lxyz_arr(1,4,2)=3 ; lxyz_arr(2,4,2)=0 ; lxyz_arr(3,4,2)=3
     lxyz_arr(1,5,2)=1 ; lxyz_arr(2,5,2)=2 ; lxyz_arr(3,5,2)=3
     lxyz_arr(1,6,2)=1 ; lxyz_arr(2,6,2)=0 ; lxyz_arr(3,6,2)=5
     lxyz_arr(1,7,2)=5 ; lxyz_arr(2,7,2)=2 ; lxyz_arr(3,7,2)=1
     lxyz_arr(1,8,2)=3 ; lxyz_arr(2,8,2)=4 ; lxyz_arr(3,8,2)=1
     lxyz_arr(1,9,2)=1 ; lxyz_arr(2,9,2)=6 ; lxyz_arr(3,9,2)=1
     lxyz_arr(1,10,2)=3 ; lxyz_arr(2,10,2)=2 ; lxyz_arr(3,10,2)=3
     lxyz_arr(1,11,2)=1 ; lxyz_arr(2,11,2)=4 ; lxyz_arr(3,11,2)=3
     lxyz_arr(1,12,2)=1 ; lxyz_arr(2,12,2)=2 ; lxyz_arr(3,12,2)=5
     fac_arr(1,2)=0.05757780227833739750818811d0
     fac_arr(2,2)=0.3454668136700243850491286d0
     fac_arr(3,2)=0.2878890113916869875409405d0
     fac_arr(4,2)=0.1151556045566747950163762d0
     fac_arr(5,2)=0.3454668136700243850491286d0
     fac_arr(6,2)=0.05757780227833739750818811d0
     fac_arr(7,2)=-0.05757780227833739750818811d0/rhol**2d0
     fac_arr(8,2)=-0.1151556045566747950163762d0/rhol**2d0
     fac_arr(9,2)=-0.05757780227833739750818811d0/rhol**2d0
     fac_arr(10,2)=-0.1151556045566747950163762d0/rhol**2d0
     fac_arr(11,2)=-0.1151556045566747950163762d0/rhol**2d0
     fac_arr(12,2)=-0.05757780227833739750818811d0/rhol**2d0
     lxyz_arr(1,1,3)=5 ; lxyz_arr(2,1,3)=1 ; lxyz_arr(3,1,3)=0
     lxyz_arr(1,2,3)=3 ; lxyz_arr(2,2,3)=3 ; lxyz_arr(3,2,3)=0
     lxyz_arr(1,3,3)=1 ; lxyz_arr(2,3,3)=5 ; lxyz_arr(3,3,3)=0
     lxyz_arr(1,4,3)=3 ; lxyz_arr(2,4,3)=1 ; lxyz_arr(3,4,3)=2
     lxyz_arr(1,5,3)=1 ; lxyz_arr(2,5,3)=3 ; lxyz_arr(3,5,3)=2
     lxyz_arr(1,6,3)=1 ; lxyz_arr(2,6,3)=1 ; lxyz_arr(3,6,3)=4
     lxyz_arr(1,7,3)=5 ; lxyz_arr(2,7,3)=1 ; lxyz_arr(3,7,3)=2
     lxyz_arr(1,8,3)=3 ; lxyz_arr(2,8,3)=3 ; lxyz_arr(3,8,3)=2
     lxyz_arr(1,9,3)=1 ; lxyz_arr(2,9,3)=5 ; lxyz_arr(3,9,3)=2
     lxyz_arr(1,10,3)=3 ; lxyz_arr(2,10,3)=1 ; lxyz_arr(3,10,3)=4
     lxyz_arr(1,11,3)=1 ; lxyz_arr(2,11,3)=3 ; lxyz_arr(3,11,3)=4
     lxyz_arr(1,12,3)=1 ; lxyz_arr(2,12,3)=1 ; lxyz_arr(3,12,3)=6
     fac_arr(1,3)=0.05757780227833739750818811d0
     fac_arr(2,3)=0.1151556045566747950163762d0
     fac_arr(3,3)=0.05757780227833739750818811d0
     fac_arr(4,3)=0.3454668136700243850491286d0
     fac_arr(5,3)=0.3454668136700243850491286d0
     fac_arr(6,3)=0.2878890113916869875409405d0
     fac_arr(7,3)=-0.05757780227833739750818811d0/rhol**2d0
     fac_arr(8,3)=-0.1151556045566747950163762d0/rhol**2d0
     fac_arr(9,3)=-0.05757780227833739750818811d0/rhol**2d0
     fac_arr(10,3)=-0.1151556045566747950163762d0/rhol**2d0
     fac_arr(11,3)=-0.1151556045566747950163762d0/rhol**2d0
     fac_arr(12,3)=-0.05757780227833739750818811d0/rhol**2d0
  else
     stop 'PSP format error'
  end if
END SUBROUTINE calc_coeff_derproj

subroutine plr_segs_and_vctrs(plr,nseg_c,nseg_f,nvctr_c,nvctr_f)
  use locregs
  implicit none
  type(locreg_descriptors), intent(in) :: plr
  integer, intent(out) :: nseg_c,nseg_f,nvctr_c,nvctr_f
  !local variables
  
  nseg_c=plr%wfd%nseg_c
  nseg_f=plr%wfd%nseg_f
  nvctr_c=plr%wfd%nvctr_c
  nvctr_f=plr%wfd%nvctr_f

end subroutine plr_segs_and_vctrs
