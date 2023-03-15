!> @file
!!  Routines related to the definition of the wavefunctions
!! @author
!!    Copyright (C) 2010-2012 BigDFT group
!!    This file is distributed under the terms of the
!!    GNU General Public License, see ~/COPYING file
!!    or http://www.gnu.org/copyleft/gpl.txt .
!!    For the list of contributors, see ~/AUTHORS 


!> Define the descriptors of the orbitals from a given norb
!! It uses the cubic strategy for partitioning the orbitals
!! @param basedist   optional argument indicating the base orbitals distribution to start from
subroutine orbitals_descriptors(iproc,nproc,norb,norbu,norbd,nspin,nspinor,nkpt,kpt,wkpt,&
     orbs,linear_partition,basedist,basedistu,basedistd)
  use module_precisions
  use module_bigdft_profiling
  use module_bigdft_errors
  use module_bigdft_mpi
  use module_types
  use public_enums
  use module_bigdft_arrays
  use f_precisions, only: UNINITIALIZED
  implicit none
  integer, intent(in) :: linear_partition !< repartition mode for the linear scaling version
  integer, intent(in) :: iproc,nproc,norb,norbu,norbd,nkpt,nspin
  integer, intent(in) :: nspinor
  type(orbitals_data), intent(inout) :: orbs
  real(gp), dimension(nkpt), intent(in) :: wkpt
  real(gp), dimension(3,nkpt), intent(in) :: kpt
  integer, dimension(0:nproc-1,nkpt), intent(in), optional :: basedist !> optional argument indicating the base orbitals distribution to start from local variables
  integer, dimension(0:nproc-1,nkpt), intent(in), optional :: basedistu !> optional argument indicating the base orbitals distribution (up orbitals) to start from local variables
  integer, dimension(0:nproc-1,nkpt), intent(in), optional :: basedistd !> optional argument indicating the base orbitals distribution (down orbitals) to start from local variables
  character(len=*), parameter :: subname='orbitals_descriptors'
  integer :: iorb,jproc,norb_tot,norbu_tot,norbd_tot,ikpt,jorb,ierr,norb_base,iiorb,mpiflag
  logical, dimension(:), allocatable :: GPU_for_orbs
  integer, dimension(:,:), allocatable :: norb_par, norbu_par, norbd_par !(with k-pts)

  call f_routine(id='orbitals_descriptors')

  ! basedist and basedistu must both be present at the same time
  !write(*,*) 'present(basedist)',present(basedist)
  !write(*,*) 'present(basedistu)',present(basedistu)
  !write(*,*) 'present(basedistd)',present(basedistd)
  !write(*,*) 'any((/present(basedist),present(basedistu),present(basedistd)/))',any((/present(basedist),present(basedistu),present(basedistd)/))
  !write(*,*) 'all((/present(basedist),present(basedistu),present(basedistd)/))',all((/present(basedist),present(basedistu),present(basedistd)/))
  if (any((/present(basedist),present(basedistu),present(basedistd)/))) then
      if (.not. all((/present(basedist),present(basedistu),present(basedistd)/))) then
          call f_err_throw('basedist, basedistu and basedistd must all be present at the same time')
      end if
  end if

  !eTS value, updated in evaltocc
  orbs%eTS=0.0_gp

  orbs%norb_par = f_malloc0_ptr((/ 0.to.nproc-1 , 0.to.nkpt /),id='orbs%norb_par')
  orbs%norbu_par = f_malloc0_ptr((/ 0.to.nproc-1 , 0.to.nkpt /),id='orbs%norbu_par')
  orbs%norbd_par = f_malloc0_ptr((/ 0.to.nproc-1 , 0.to.nkpt /),id='orbs%norbd_par')

  !assign the value of the k-points
  orbs%nkpts=nkpt
  !allocate vectors related to k-points
  orbs%kpts = f_malloc_ptr( (/3 , orbs%nkpts/),id='orbs%kpts')
  orbs%kwgts = f_malloc_ptr(orbs%nkpts,id='orbs%kwgts')
  orbs%kpts(:,1:nkpt) = kpt(:,:)
  orbs%kwgts(1:nkpt) = wkpt(:)

  ! Change the wavefunctions to complex if k-points are used (except gamma).
  orbs%nspinor=nspinor
  if (nspinor == 1) then
     if (maxval(abs(orbs%kpts)) > 0._gp) orbs%nspinor=2
     !nspinor=2 !fake, used for testing with gamma
  end if
  orbs%nspin = nspin


!!$  !create an array which indicate which processor has a GPU associated 
!!$  !from the viewpoint of the BLAS routines (deprecated, not used anymore)
!!$  if (.not. GPUshare) then
!!$     GPU_for_orbs = f_malloc(0.to.nproc-1,id='GPU_for_orbs')
!!$     
!!$     if (nproc > 1) then
!!$        call MPI_ALLGATHER(GPUconv,1,MPI_LOGICAL,GPU_for_orbs(0),1,MPI_LOGICAL,&
!!$             bigdft_mpi%mpi_comm,ierr)
!!$     else
!!$        GPU_for_orbs(0)=GPUconv
!!$     end if
!!$     
!!$     call f_free(GPU_for_orbs)
!!$  end if

  norb_par = f_malloc((/ 0.to.nproc-1, 1.to.orbs%nkpts /),id='norb_par')
  norbu_par = f_malloc((/ 0.to.nproc-1, 1.to.orbs%nkpts /),id='norbu_par')
  norbd_par = f_malloc((/ 0.to.nproc-1, 1.to.orbs%nkpts /),id='norbd_par')

  !old system for calculating k-point repartition
!!$  call parallel_repartition_with_kpoints(nproc,orbs%nkpts,norb,orbs%norb_par)
!!$
!!$  !check the distribution
!!$  norb_tot=0
!!$  do jproc=0,iproc-1
!!$     norb_tot=norb_tot+orbs%norb_par(jproc)
!!$  end do
!!$  !reference orbital for process
!!$  orbs%isorb=norb_tot
!!$  do jproc=iproc,nproc-1
!!$     norb_tot=norb_tot+orbs%norb_par(jproc)
!!$  end do
!!$
!!$  if(norb_tot /= norb*orbs%nkpts) then
!!$     write(*,*)'ERROR: partition of orbitals incorrect, report bug.'
!!$     write(*,*)orbs%norb_par(:),norb*orbs%nkpts
!!$     stop
!!$  end if
!!$
!!$  !calculate the k-points related quantities
!!$  allocate(mykpts(orbs%nkpts+ndebug),stat=i_stat)
!!$  call memocc(i_stat,mykpts,'mykpts',subname)
!!$
!!$  call parallel_repartition_per_kpoints(iproc,nproc,orbs%nkpts,norb,orbs%norb_par,&
!!$       orbs%nkptsp,mykpts,norb_par)
!!$  if (orbs%norb_par(iproc) >0) then
!!$     orbs%iskpts=mykpts(1)-1
!!$  else
!!$     orbs%iskpts=0
!!$  end if
!!$  i_all=-product(shape(mykpts))*kind(mykpts)
!!$  deallocate(mykpts,stat=i_stat)
!!$  call memocc(i_stat,i_all,'mykpts',subname)

  !new system for k-point repartition
  if (present(basedist)) then
     !the first k-point takes the number of orbitals
     norb_base=0
     do jproc=0,nproc-1
        norb_base=norb_base+basedist(jproc,1)
     end do
     call components_kpt_distribution(nproc,orbs%nkpts,norb_base,norb,basedist,norb_par)
     norb_base=0
     do jproc=0,nproc-1
        norb_base=norb_base+basedistu(jproc,1)
     end do
     call components_kpt_distribution(nproc,orbs%nkpts,norb_base,norbu,basedistu,norbu_par)
     norb_base=0
     do jproc=0,nproc-1
        norb_base=norb_base+basedistd(jproc,1)
     end do
     !write(*,*) 'norbd, basedistd', norbd, basedistd
     if (norb_base>0) then
         call components_kpt_distribution(nproc,orbs%nkpts,norb_base,norbd,basedistd,norbd_par)
     else
         norbd_par(:,:)=0
     end if
  else
     call kpts_to_procs_via_obj(nproc,orbs%nkpts,norb,norb_par)
     call kpts_to_procs_via_obj(nproc,orbs%nkpts,norbu,norbu_par)
     if (norbd>0) then
         call kpts_to_procs_via_obj(nproc,orbs%nkpts,norbd,norbd_par)
     else
         norbd_par(:,:)=0
     end if
  end if
  !assign the values for norb_par and check the distribution
  norb_tot=0
  norbu_tot=0
  norbd_tot=0
  do jproc=0,nproc-1
     if (jproc==iproc) then
         orbs%isorb=norb_tot
         orbs%isorbu=norbu_tot
         orbs%isorbd=norbd_tot
     end if
     do ikpt=1,orbs%nkpts
        orbs%norb_par(jproc,0)=orbs%norb_par(jproc,0)+norb_par(jproc,ikpt)
        orbs%norb_par(jproc,ikpt)=norb_par(jproc,ikpt)
        orbs%norbu_par(jproc,0)=orbs%norbu_par(jproc,0)+norbu_par(jproc,ikpt)
        orbs%norbu_par(jproc,ikpt)=norbu_par(jproc,ikpt)
        orbs%norbd_par(jproc,0)=orbs%norbd_par(jproc,0)+norbd_par(jproc,ikpt)
        orbs%norbd_par(jproc,ikpt)=norbd_par(jproc,ikpt)
     end do
     norb_tot=norb_tot+orbs%norb_par(jproc,0)
     norbu_tot=norbu_tot+orbs%norbu_par(jproc,0)
     norbd_tot=norbd_tot+orbs%norbd_par(jproc,0)
  end do

  if(norb_tot /= norb*orbs%nkpts) then
     write(*,*)'ERROR: partition of orbitals incorrect, report bug.'
     write(*,*)orbs%norb_par(:,0),norb*orbs%nkpts
     stop
  end if
  if(norbu_tot /= norbu*orbs%nkpts) then
     write(*,*)'ERROR: partition of up orbitals incorrect, report bug.'
     write(*,*)orbs%norbu_par(:,0),norbu*orbs%nkpts
     stop
  end if
  if(norbd_tot /= norbd*orbs%nkpts) then
      write(*,*)'ERROR: partition of down orbitals incorrect, report bug.'
     write(*,*)orbs%norbd_par(:,0),norbd*orbs%nkpts
     stop
  end if

  !this array will be reconstructed in the orbitals_communicators routine
  call f_free(norb_par)
  call f_free(norbu_par)
  call f_free(norbd_par)

  !assign the values of the orbitals data
  orbs%norb=norb
  orbs%norbp=orbs%norb_par(iproc,0)
  orbs%norbup=orbs%norbu_par(iproc,0)
  orbs%norbdp=orbs%norbd_par(iproc,0)
  orbs%norbu=norbu
  orbs%norbd=norbd


 ! Modify these values
  if (linear_partition==LINEAR_PARTITION_SIMPLE) then
      call repartitionOrbitals2(iproc,nproc,orbs%norb,orbs%norb_par,&
           orbs%norbp,orbs%isorb)
      call repartitionOrbitals2(iproc,nproc,orbs%norbu,orbs%norbu_par,&
           orbs%norbup,orbs%isorbu)
      call repartitionOrbitals2(iproc,nproc,orbs%norbd,orbs%norbd_par,&
           orbs%norbdp,orbs%isorbd)
  else if (linear_partition==LINEAR_PARTITION_OPTIMAL) then
      if (.not.present(basedist)) stop 'basedist not present'
      call repartition_orbitals_optimal(iproc,nproc,basedist,orbs%norb_par,&
           orbs%norbp,orbs%isorb)
      if (.not.present(basedistu)) stop 'basedistu not present'
      call repartition_orbitals_optimal(iproc,nproc,basedistu,orbs%norbu_par,&
           orbs%norbup,orbs%isorbu)
      if (.not.present(basedistd)) stop 'basedistd not present'
      call repartition_orbitals_optimal(iproc,nproc,basedistd,orbs%norbd_par,&
           orbs%norbdp,orbs%isorbd)
  else if (linear_partition==LINEAR_PARTITION_NONE) then
  else
      stop 'wrong value of linear_partition'
  end if

  orbs%iokpt = f_malloc_ptr(orbs%norbp,id='orbs%iokpt')

  !assign the k-point to the given orbital, counting one orbital after each other
  jorb=0
  do ikpt=1,orbs%nkpts
     do iorb=1,orbs%norb
        jorb=jorb+1 !this runs over norb*nkpts values
        if (jorb > orbs%isorb .and. jorb <= orbs%isorb+orbs%norbp) then
           orbs%iokpt(jorb-orbs%isorb)=ikpt
        end if
     end do
  end do

  !allocate occupation number and spinsign
  !fill them in normal way
  orbs%occup = f_malloc_ptr(orbs%norb*orbs%nkpts,id='orbs%occup')
  orbs%spinsgn = f_malloc_ptr(orbs%norb*orbs%nkpts,id='orbs%spinsgn')
  orbs%occup(1:orbs%norb*orbs%nkpts)=1.0_gp 
  do ikpt=1,orbs%nkpts
     do iorb=1,orbs%norbu
        orbs%spinsgn(iorb+(ikpt-1)*orbs%norb)=1.0_gp
     end do
     do iorb=1,orbs%norbd
        orbs%spinsgn(iorb+orbs%norbu+(ikpt-1)*orbs%norb)=-1.0_gp
     end do
  end do

  !put a default value for the fermi energy
  orbs%efermi = UNINITIALIZED(orbs%efermi)
  !and also for the gap
  orbs%HLgap = UNINITIALIZED(orbs%HLgap)

  ! allocate inwhichlocreg
  orbs%inwhichlocreg = f_malloc_ptr(orbs%norb*orbs%nkpts,id='orbs%inwhichlocreg')
  ! default for inwhichlocreg (all orbitals are situated in the same locreg)
  orbs%inwhichlocreg = 1

  ! allocate onwhichatom
  orbs%onwhichatom = f_malloc_ptr(orbs%norb*orbs%nkpts,id='orbs%onwhichatom')
  ! default for onwhichatom (all orbitals are situated in the same locreg)
  orbs%onwhichatom = 1

  !initialize the starting point of the potential for each orbital (to be removed?)
  orbs%ispot = f_malloc_ptr(orbs%norbp,id='orbs%ispot')
  orbs%ispot = 1

  !allocate the array which assign the k-point to processor in transposed version
  orbs%ikptproc = f_malloc_ptr(orbs%nkpts,id='orbs%ikptproc')

  ! Define two new arrays:
  ! - orbs%isorb_par is the same as orbs%isorb, but every process also knows
  !   the reference orbital of each other process.
  ! - orbs%onWhichMPI indicates on which MPI process a given orbital
  !   is located.
  orbs%isorb_par = f_malloc_ptr(0.to.nproc-1,id='orbs%isorb_par')
  iiorb=0
  orbs%isorb_par=0
  do jproc=0,nproc-1
      if(iproc==jproc) then
          orbs%isorb_par(jproc)=orbs%isorb
      end if
  end do

  !this mpiflag is added to make memguess working
  !call MPI_Initialized(mpiflag,ierr)
  if(nproc >1 .and. mpiinitialized()) &
       call fmpi_allreduce(orbs%isorb_par(0),nproc,FMPI_SUM,comm=bigdft_mpi%mpi_comm)

  call f_release_routine()

END SUBROUTINE orbitals_descriptors

subroutine repartitionOrbitals2(iproc, nproc, norb, norb_par, norbp, isorb)
  implicit none
  
  ! Calling arguments
  integer,intent(in):: iproc, nproc, norb
  integer,dimension(0:nproc-1),intent(out):: norb_par
  integer,intent(out):: norbp, isorb

  ! Local variables
  integer:: ii, kk, jproc
  real(8):: tt

  ! Determine norb_par
  norb_par=0
  tt=dble(norb)/dble(nproc)
  ii=floor(tt)
  ! ii is now the number of orbitals that every process has. Distribute the remaining ones.
  norb_par(0:nproc-1)=ii
  kk=norb-nproc*ii
  norb_par(0:kk-1)=ii+1

  ! Determine norbp
  norbp=norb_par(iproc)

  ! Determine isorb
  isorb=0
  do jproc=0,iproc-1
      isorb=isorb+norb_par(jproc)
  end do


end subroutine repartitionOrbitals2


subroutine repartition_orbitals_optimal(iproc, nproc, norb_par_ref, norb_par, norbp, isorb)
  use module_bigdft_arrays
  implicit none
  
  ! Calling arguments
  integer,intent(in):: iproc, nproc
  integer,dimension(0:nproc-1),intent(in):: norb_par_ref
  integer,dimension(0:nproc-1),intent(out):: norb_par
  integer,intent(out):: norbp, isorb

  ! Local variables
  integer:: jproc


  ! Take norb_par from the reference
  call vcopy(nproc, norb_par_ref(0), 1, norb_par(0), 1)

  ! Determine norbp
  norbp=norb_par(iproc)

  ! Determine isorb
  isorb=0
  do jproc=0,iproc-1
      isorb=isorb+norb_par(jproc)
  end do

end subroutine repartition_orbitals_optimal

!!$subroutine lzd_set_hgrids(Lzd, hgrids)
!!$  use module_base
!!$  use module_types
!!$  implicit none
!!$  type(local_zone_descriptors), intent(inout) :: Lzd
!!$  real(gp), intent(in) :: hgrids(3)
!!$  !initial values
!!$  Lzd%hgrids = hgrids
!!$END SUBROUTINE lzd_set_hgrids

!!$!> Fill the arrays occup and spinsgn
!!$!! if iunit /=0 this means that the file 'input.occ' does exist and it opens
!!$subroutine occupation_input_variables(verb,iunit,nelec,norb,norbu,norbuempty,norbdempty,nspin,occup,spinsgn)
!!$  use module_base
!!$  !use module_input
!!$  use yaml_output
!!$  use yaml_strings, only: read_fraction_string
!!$  implicit none
!!$  ! Arguments
!!$  logical, intent(in) :: verb
!!$  integer, intent(in) :: nelec,nspin,norb,norbu,iunit,norbuempty,norbdempty
!!$  real(gp), dimension(norb), intent(out) :: occup,spinsgn
!!$  ! Local variables
!!$  integer :: iorb,nt,ne,it,ierror,iorb1,i
!!$  real(gp) :: rocc
!!$  character(len=20) :: string
!!$  character(len=100) :: line
!!$
!!$  do iorb=1,norb
!!$     spinsgn(iorb)=1.0_gp
!!$  end do
!!$  if (nspin/=1) then
!!$     do iorb=1,norbu
!!$        spinsgn(iorb)=1.0_gp
!!$     end do
!!$     do iorb=norbu+1,norb
!!$        spinsgn(iorb)=-1.0_gp
!!$     end do
!!$  end if
!!$  ! write(*,'(1x,a,5i4,30f6.2)')'Spins: ',norb,norbu,norbd,norbup,norbdp,(spinsgn(iorb),iorb=1,norb)
!!$
!!$  ! First fill the occupation numbers by default
!!$  nt=0
!!$  if (nspin==1) then
!!$     ne=(nelec+1)/2
!!$     do iorb=1,ne
!!$        it=min(2,nelec-nt)
!!$        occup(iorb)=real(it,gp)
!!$        nt=nt+it
!!$     enddo
!!$     do iorb=ne+1,norb
!!$        occup(iorb)=0._gp
!!$     end do
!!$  else
!!$     if (norbuempty+norbdempty == 0) then
!!$        if (norb > nelec) then
!!$           do iorb=1,min(norbu,norb/2+1)
!!$              it=min(1,nelec-nt)
!!$              occup(iorb)=real(it,gp)
!!$              nt=nt+it
!!$           enddo
!!$           do iorb=min(norbu,norb/2+1)+1,norbu
!!$              occup(iorb)=0.0_gp
!!$           end do
!!$           do iorb=norbu+1,norbu+min(norb-norbu,norb/2+1)
!!$              it=min(1,nelec-nt)
!!$              occup(iorb)=real(it,gp)
!!$              nt=nt+it
!!$           enddo
!!$           do iorb=norbu+min(norb-norbu,norb/2+1)+1,norb
!!$              occup(iorb)=0.0_gp
!!$           end do
!!$        else
!!$           do iorb=1,norb
!!$              occup(iorb)=1.0_gp
!!$           end do
!!$        end if
!!$     else
!!$        do iorb=1,norbu-norbuempty
!!$           occup(iorb)=1.0_gp
!!$        end do
!!$        do iorb=norbu-norbuempty+1,norbu
!!$           occup(iorb)=0.0_gp
!!$        end do
!!$        do iorb=1,norb-norbu-norbdempty
!!$           occup(norbu+iorb)=1.0_gp
!!$        end do
!!$        do iorb=norb-norbu-norbdempty+1,norb-norbu
!!$           occup(norbu+iorb)=0.0_gp
!!$        end do
!!$     end if
!!$  end if
!!$  ! Then read the file "input.occ" if does exist
!!$  if (iunit /= 0) then
!!$     nt=0
!!$     do
!!$        read(unit=iunit,fmt='(a100)',iostat=ierror) line
!!$        if (ierror /= 0) then
!!$           exit
!!$        end if
!!$        !Transform the line in case there are slashes (to ease the parsing)
!!$        do i=1,len(line)
!!$           if (line(i:i) == '/') then
!!$              line(i:i) = ':'
!!$           end if
!!$        end do
!!$        read(line,*,iostat=ierror) iorb,string
!!$        call read_fraction_string(string,rocc,ierror) 
!!$        if (ierror /= 0) then
!!$           exit
!!$        end if
!!$
!!$        if (ierror/=0) then
!!$           exit
!!$        else
!!$           nt=nt+1
!!$           if (iorb<0 .or. iorb>norb) then
!!$              !if (iproc==0) then
!!$              write(*,'(1x,a,i0,a)') 'ERROR in line ',nt+1,' of the file "[name].occ"'
!!$              write(*,'(10x,a,i0,a)') 'The orbital index ',iorb,' is incorrect'
!!$              !end if
!!$              stop
!!$           elseif (rocc<0._gp .or. rocc>2._gp) then
!!$              !if (iproc==0) then
!!$              write(*,'(1x,a,i0,a)') 'ERROR in line ',nt+1,' of the file "[name].occ"'
!!$              write(*,'(10x,a,f5.2,a)') 'The occupation number ',rocc,' is not between 0. and 2.'
!!$              !end if
!!$              stop
!!$           else
!!$              occup(iorb)=rocc
!!$           end if
!!$        end if
!!$     end do
!!$     if (verb) then
!!$        call yaml_comment('('//adjustl(trim(yaml_toa(nt)))//'lines read)')
!!$        !write(*,'(1x,a,i0,a)') &
!!$        !     'The occupation numbers are read from the file "[name].occ" (',nt,' lines read)'
!!$     end if
!!$     close(unit=iunit)
!!$
!!$     if (nspin/=1) then
!!$!!!        !Check if the polarisation is respected (mpol)
!!$!!!        rup=sum(occup(1:norbu))
!!$!!!        rdown=sum(occup(norbu+1:norb))
!!$!!!        if (abs(rup-rdown-real(norbu-norbd,gp))>1.e-6_gp) then
!!$!!!           if (iproc==0) then
!!$!!!              write(*,'(1x,a,f13.6,a,i0)') 'From the file "input.occ", the polarization ',rup-rdown,&
!!$!!!                             ' is not equal to ',norbu-norbd
!!$!!!           end if
!!$!!!           stop
!!$!!!        end if
!!$        !Fill spinsgn
!!$        do iorb=1,norbu
!!$           spinsgn(iorb)=1.0_gp
!!$        end do
!!$        do iorb=norbu+1,norb
!!$           spinsgn(iorb)=-1.0_gp
!!$        end do
!!$     end if
!!$  end if
!!$  if (verb) then 
!!$     call yaml_sequence(advance='no')
!!$     call yaml_mapping_open('Occupation Numbers',flow=.true.)
!!$     !write(*,'(1x,a,t28,i8)') 'Total Number of Orbitals',norb
!!$     iorb1=1
!!$     rocc=occup(1)
!!$     do iorb=1,norb
!!$        if (occup(iorb) /= rocc) then
!!$           if (iorb1 == iorb-1) then
!!$              call yaml_map('Orbital No.'//trim(yaml_toa(iorb1)),rocc,fmt='(f6.4)')
!!$              !write(*,'(1x,a,i0,a,f6.4)') 'occup(',iorb1,')= ',rocc
!!$           else
!!$           call yaml_map('Orbitals No.'//trim(yaml_toa(iorb1))//'-'//&
!!$                adjustl(trim(yaml_toa(iorb-1))),rocc,fmt='(f6.4)')
!!$           !write(*,'(1x,a,i0,a,i0,a,f6.4)') 'occup(',iorb1,':',iorb-1,')= ',rocc
!!$           end if
!!$           rocc=occup(iorb)
!!$           iorb1=iorb
!!$        end if
!!$     enddo
!!$     if (iorb1 == norb) then
!!$        call yaml_map('Orbital No.'//trim(yaml_toa(norb)),occup(norb),fmt='(f6.4)')
!!$        !write(*,'(1x,a,i0,a,f6.4)') 'occup(',norb,')= ',occup(norb)
!!$     else
!!$        call yaml_map('Orbitals No.'//trim(yaml_toa(iorb1))//'-'//&
!!$             adjustl(trim(yaml_toa(norb))),occup(norb),fmt='(f6.4)')
!!$        !write(*,'(1x,a,i0,a,i0,a,f6.4)') 'occup(',iorb1,':',norb,')= ',occup(norb)
!!$     end if
!!$     call yaml_mapping_close()
!!$  endif
!!$
!!$  !Check if sum(occup)=nelec
!!$  rocc=sum(occup)
!!$  if (abs(rocc-real(nelec,gp))>1.e-6_gp) then
!!$     call yaml_warning('ERROR in determining the occupation numbers: the total number of electrons ' &
!!$        & // trim(yaml_toa(rocc,fmt='(f13.6)')) // ' is not equal to' // trim(yaml_toa(nelec)))
!!$     !if (iproc==0) then
!!$     !write(*,'(1x,a,f13.6,a,i0)') 'ERROR in determining the occupation numbers: the total number of electrons ',rocc,&
!!$     !     ' is not equal to ',nelec
!!$     !end if
!!$     stop
!!$  end if
!!$
!!$END SUBROUTINE occupation_input_variables

!> Routine which assigns to each processor the repartition of nobj*nkpts objects
subroutine kpts_to_procs_via_obj(nproc,nkpts,nobj,nobj_par)
  use module_precisions
  use module_bigdft_profiling
  implicit none
  integer, intent(in) :: nproc !< No. of proc
  integer, intent(in) :: nkpts !< No. K points
  integer, intent(in) :: nobj  !< Object number (i.e. nvctr)
  integer, dimension(0:nproc-1,nkpts), intent(out) :: nobj_par !< iresult of the partition
  !local varaibles
  logical :: intrep
  integer :: jproc,ikpt,iobj,nobjp_max_kpt,nprocs_with_floor,jobj,nobjp
  integer :: jkpt,nproc_per_kpt,nproc_left,kproc,nkpt_per_proc,nkpts_left
  real(gp) :: robjp,rounding_ratio

  call f_routine(id='kpts_to_procs_via_obj')

  !decide the naive number of objects which should go to each processor.
  robjp=real(nobj,gp)*real(nkpts,gp)/real(nproc,gp)
  !print *,'hereweare',robjp,nobj
  !maximum number of objects which has to go to each processor per k-point
  nobjp_max_kpt=ceiling(modulo(robjp-epsilon(1.0_gp),real(nobj,gp)))


!see the conditions for the integer repartition of k-points
  if (nobjp_max_kpt == nobj .or. (nobjp_max_kpt==1 .and. robjp < 1.0_gp)) then
     intrep=.true.
     rounding_ratio=0.0_gp
     nprocs_with_floor=0
  else
     intrep=.false.
     !the repartition is not obvious, some processors take nobj_max_kpt objects, others take the previous integer.
     !to understand how many, we round the percentage of processors which is given by
     rounding_ratio=(robjp-real(floor(robjp), gp))
     !then this is the number of processors which will take the floor
     nprocs_with_floor=ceiling((1.0_gp-rounding_ratio)*real(nproc,gp))!nproc-(nobj*nkpts-floor(robjp)*nproc)
     !print *,'rounding_ratio,nprocs_with_floor',rounding_ratio,nprocs_with_floor
     if (nprocs_with_floor > nproc) stop 'ERROR: should not happen'
     !if (nprocs_with_floor == nproc) nprocs_with_floor=nproc-1
  end if

  !start separating the objects for the repartition which is suggested by rounding_ratio and nprocs_with_floor
  nobj_par(0:nproc-1,1:nkpts)=0
  !integer repartition
  if (intrep) then
     !strategy for the repartition
     if (nproc >= nkpts) then
        !decide in how many processors a single k-point can be partitioned
        nproc_per_kpt=max((nproc-1),1)/nkpts !this is the minimum
        !count how many processors are left that way
        !distribute the k-point among these
        nproc_left=nproc-nproc_per_kpt*nkpts
        ikpt=0
        jproc=0
        !print *,'here',nproc_left,nproc_per_kpt
        do kproc=0,nproc_left-1
           ikpt=ikpt+1
           if (ikpt > nkpts) stop 'ERROR: also this should not happen3'
           do iobj=0,nobj-1
              nobj_par(jproc+modulo(iobj,nproc_per_kpt+1),ikpt)=nobj_par(jproc+modulo(iobj,nproc_per_kpt+1),ikpt)+1
           end do
           jproc=jproc+nproc_per_kpt+1
        end do
        !print *,'debug'
        if ((nproc_per_kpt+1)*nproc_left < nproc) then
           do jproc=(nproc_per_kpt+1)*nproc_left,nproc-1,nproc_per_kpt
              ikpt=ikpt+1
              !print *,'passed through here',modulo(nproc,nkpts),nkpts,ikpt,nproc_per_kpt,nproc,jproc,nproc_left
              if (ikpt > nkpts .or. jproc > nproc-1) stop 'ERROR: also this should not happen3b'
              do iobj=0,nobj-1
                 nobj_par(jproc+modulo(iobj,nproc_per_kpt),ikpt)=nobj_par(jproc+modulo(iobj,nproc_per_kpt),ikpt)+1
              end do
           end do
        end if
        !print *,'passed through here',modulo(nproc,nkpts),nkpts,ikpt,nproc_per_kpt,nproc
     else
        !decide in how many kpoints single processor can be partitioned
        nkpt_per_proc=max((nkpts-1),1)/nproc !this is the minimum
        !count how many k-points are left that way
        !distribute the processors among these
        nkpts_left=nkpts-nkpt_per_proc*nproc
        ikpt=1
        jproc=-1
        !print *,'hello',nkpts_left,nkpts_per_proc
        do jkpt=1,nkpts_left
           jproc=jproc+1
           if (jproc > nproc-1) stop 'ERROR: also this should not happen4'
           do iobj=0,(nobj)*(nkpt_per_proc+1)-1
              nobj_par(jproc,ikpt+modulo(iobj,nkpt_per_proc+1))=nobj_par(jproc,ikpt+modulo(iobj,nkpt_per_proc+1))+1
           end do
           ikpt=ikpt+nkpt_per_proc+1
        end do
        !print *,'ciao'
        if ((nkpt_per_proc+1)*nkpts_left < nkpts) then
           do ikpt=(nkpt_per_proc+1)*nkpts_left+1,nkpts,nkpt_per_proc
              jproc=jproc+1
              !print *,'passed through here',modulo(nproc,nkpts),nkpts,ikpt,nproc_per_kpt,nproc,jproc,nproc_left
              if (ikpt > nkpts .or. jproc > nproc-1) stop 'ERROR: also this should not happen4b'
              do iobj=0,(nobj)*(nkpt_per_proc)-1
                 nobj_par(jproc,ikpt+modulo(iobj,nkpt_per_proc))=nobj_par(jproc,ikpt+modulo(iobj,nkpt_per_proc))+1
              end do
           end do
        end if
           !print *,'passed through here',modulo(nproc,nkpts),nkpts,ikpt,nproc_per_kpt,nproc
     end if
  else
     !non-integer repartition
     iobj=0
     ikpt=0
     do jproc=0,nproc-2 !leave the last processor at the end
        nobjp=floor(robjp)
        !respect the rounding ratio
        if (nproc-jproc > nprocs_with_floor) nobjp=nobjp+1
        !print *,'jproc,nobjp',jproc,nobjp,nkpts,nobj,nkpts*nobj,iobj,nprocs_with_floor
        do jobj=1,nobjp
           if (modulo(iobj,nobj) ==0) ikpt=ikpt+1
           iobj=iobj+1
           if (iobj > nobj*nkpts) stop 'ERROR: also this should not happen'
           nobj_par(jproc,ikpt)=nobj_par(jproc,ikpt)+1
        end do
     end do
     !in the last processor we put the objects which are lacking
     nobjp=nobj*nkpts-iobj
     do jobj=1,nobjp
        if (modulo(iobj,nobj) ==0) ikpt=ikpt+1
        iobj=iobj+1
        !print *,'finished',jobj,nobjp,iobj,nobj*nkpts,jproc,ikpt
        if (iobj > nobj*nkpts) stop 'ERROR: also this should not happen2'
        nobj_par(nproc-1,ikpt)=nobj_par(nproc-1,ikpt)+1
     end do
  end if

  call f_release_routine()

END SUBROUTINE kpts_to_procs_via_obj


subroutine components_kpt_distribution(nproc,nkpts,norb,nvctr,norb_par,nvctr_par)
  use module_precisions
  use module_bigdft_errors
  use f_precisions, only: UNINITIALIZED
  use module_bigdft_arrays
  implicit none
  !Arguments
  integer, intent(in) :: nproc,nkpts,nvctr,norb
  integer, dimension(0:nproc-1,nkpts), intent(in) :: norb_par
  integer, dimension(0:nproc-1,nkpts), intent(out) :: nvctr_par
  !local variables
  integer :: ikpt,jsproc,jeproc,kproc,icount,ivctr,jproc,numproc
  real(gp) :: strprc,endprc

  !for any of the k-points find the processors which have such k-point associated
  call f_zero(nvctr_par)

  !Loop over each k point
  do ikpt=1,nkpts
     jsproc=UNINITIALIZED(1)
     jeproc=UNINITIALIZED(1)
     find_start: do jproc=0,nproc-1
        if(norb_par(jproc,ikpt) > 0) then
           jsproc=jproc
           exit find_start
        end if
     end do find_start
     if (jsproc == UNINITIALIZED(1)) call f_err_throw('ERROR in kpt assignments',err_id=BIGDFT_RUNTIME_ERROR)
     if(norb_par(jsproc,ikpt) /= norb) then
        strprc=real(norb_par(jsproc,ikpt),gp)/real(norb,gp)
     else
        strprc=1.0_gp
     end if
     if (ikpt < nkpts) then
        find_end: do jproc=jsproc,nproc-1
           if(norb_par(jproc,ikpt+1) > 0) then
              if (norb_par(jproc,ikpt)==0) then
                 jeproc=jproc-1
              else
                 jeproc=jproc
              end if
              exit find_end
           end if
        end do find_end
        if (jeproc == UNINITIALIZED(1)) call f_err_throw('ERROR in kpt assignments',err_id=BIGDFT_RUNTIME_ERROR)
     else
        jeproc=nproc-1
     end if
     if (jeproc /= jsproc) then
        endprc=real(norb_par(jeproc,ikpt),gp)/real(norb,gp)
     else
        endprc=0.0_gp
     end if
     !if the number of processors is bigger than the number of orbitals this means
     !that strprc and endprc are not correctly evaluated
     !evaluate the percentage on the number of components
     if (jeproc-jsproc+1 > norb) then
        strprc=1.0_gp/real(jeproc-jsproc+1,gp)
        endprc=strprc
     end if

     !assign the number of components which corresponds to the same orbital distribution
     numproc=jeproc-jsproc+1
     icount=0

     !print *,'kpoint',ikpt,jsproc,jeproc,strprc,endprc,ceiling(strprc*real(nvctr,gp)),nvctr
     !start filling the first processor
     ivctr=min(ceiling(strprc*real(nvctr,gp)-epsilon(1.0_gp)),nvctr)
     nvctr_par(jsproc,ikpt)=ivctr!min(ceiling(strprc*real(nvctr,gp)),nvctr)
     fill_array: do
        if (ivctr==nvctr) exit fill_array
        icount=icount+1
        kproc=jsproc+modulo(icount,numproc)
        !put the floor of the components to the first processor
        if (strprc /= 1.0_gp .and. kproc==jsproc .and. &
             nvctr_par(kproc,ikpt)==ceiling(strprc*real(nvctr,gp)-epsilon(1.0_gp))) then
           !do nothing, skip away
        else
           nvctr_par(kproc,ikpt) = nvctr_par(kproc,ikpt)+1
           ivctr=ivctr+1
        end if
     end do fill_array
     !print '(a,i3,i3,i6,2(1pe25.17),i7,20i5)','here',ikpt,jsproc,jeproc,strprc,endprc,sum(nvctr_par(:,ikpt)),nvctr_par(:,ikpt)
     !print '(a,i3,i3,i6,2(1pe25.17),i7,20i5)','there',ikpt,jsproc,jeproc,strprc,endprc,sum(nvctr_par(:,ikpt)),norb_par(:,ikpt)
  end do

END SUBROUTINE components_kpt_distribution


!> Check the distribution of k points over the processors
subroutine check_kpt_distributions(nproc,nkpts,norb,ncomp,norb_par,ncomp_par,info,lub_orbs,lub_comps)
  use module_bigdft_errors
  use module_bigdft_arrays
  use f_precisions, only: UNINITIALIZED
  implicit none
  integer, intent(in) :: nproc,nkpts,norb,ncomp
  integer, dimension(0:nproc-1,nkpts), intent(in) :: norb_par
  integer, dimension(0:nproc-1,nkpts), intent(in) :: ncomp_par
  integer, intent(inout) :: info
  integer, intent(out) :: lub_orbs,lub_comps
  !local variables
  character(len=*), parameter :: subname='check_kpt_distributions'
  logical :: notcompatible,couldbe
  integer :: ikpt,jproc,norbs,ncomps,kproc,ieproc,isproc,jkpt
  integer, dimension(:,:), allocatable :: load_unbalancing
  !before printing the distribution schemes, check that the two distributions contain
  !the same k-points
  if (info == 0) call print_distribution_schemes(nproc,nkpts,norb_par,ncomp_par)

  do ikpt=1,nkpts
     isproc=UNINITIALIZED(1)
     find_isproc : do kproc=0,nproc-1
        if (ncomp_par(kproc,ikpt) > 0) then
           isproc=kproc
           exit find_isproc
        end if
     end do find_isproc
     !if (isproc == UNINITIALIZED(1)) stop 'ERROR(check_kpt_distributions): isproc cannot be found'
     if (isproc == UNINITIALIZED(1)) call f_err_throw( &
        & 'isproc cannot be found',err_name='BIGDFT_RUNTIME_ERROR')
     ieproc=UNINITIALIZED(1)
     find_ieproc : do kproc=nproc-1,0,-1
        if (ncomp_par(kproc,ikpt) > 0) then
           ieproc=kproc
           exit find_ieproc
        end if
     end do find_ieproc
     !if (ieproc == UNINITIALIZED(1)) stop 'ERROR(check_kpt_distributions): ieproc cannot be found'
     if (ieproc == UNINITIALIZED(1)) call f_err_throw( &
        & 'ieproc cannot be found', err_name='BIGDFT_RUNTIME_ERROR')

     norbs=0
     ncomps=0
     do jproc=0,nproc-1
        !count the total number of components
        norbs=norbs+norb_par(jproc,ikpt)
        ncomps=ncomps+ncomp_par(jproc,ikpt)
        notcompatible=(ncomp_par(jproc,ikpt) == 0 .neqv. norb_par(jproc,ikpt) == 0)
        !check whether there are only 0 orbitals
        if (notcompatible .and. norb_par(jproc,ikpt)==0) then
           !if the processor is the last one then there should not be other k-points on this processors
           couldbe=.false.
           if (jproc == ieproc) then
              couldbe=.true.
              do jkpt=ikpt+1,nkpts
                 couldbe=couldbe .and. (norb_par(jproc,jkpt) ==0 .and. ncomp_par(jproc,jkpt)==0)
              end do
           end if
           if ((isproc < jproc .and. jproc < ieproc) .or. couldbe) notcompatible=.false.
        end if
        if (notcompatible) then
           if (info == 0) write(*,*)' ERROR: processor ', jproc,' kpt,',ikpt,&
                'have components and orbital distributions not compatible'
           info=1
           return
           !call MPI_ABORT(bigdft_mpi%mpi_comm, ierr)
        end if
     end do
     if (norb/=norbs .or. ncomps /= ncomp) then
        if (info == 0) write(*,*)' ERROR: kpt,',ikpt,&
             'has components or orbital distributions not correct'
        info=2
        return
        !call MPI_ABORT(bigdft_mpi%mpi_comm, ierr)
     end if
  end do

  load_unbalancing = f_malloc((/ 0.to.nproc-1, 1.to.2 /),id='load_unbalancing')

  do jproc=0,nproc-1
     load_unbalancing(jproc,:)=0
     do ikpt=1,nkpts
        load_unbalancing(jproc,1)=load_unbalancing(jproc,1)+norb_par(jproc,ikpt)
        load_unbalancing(jproc,2)=load_unbalancing(jproc,2)+ncomp_par(jproc,ikpt)
     end do
  end do

  !calculate the maximum load_unbalancing
  lub_orbs=0
  lub_comps=0
  do jproc=0,nproc-1
     do kproc=0,nproc-1
        lub_orbs=max(lub_orbs,load_unbalancing(jproc,1)-load_unbalancing(kproc,1))
        lub_comps=max(lub_comps,load_unbalancing(jproc,2)-load_unbalancing(kproc,2))
     end do
  end do

  if (info==0) write(*,*)' Kpoints Distribuitions are compatible, load unbalancings, orbs,comps:',lub_orbs,&
       '/',max(minval(load_unbalancing(:,1)),1),lub_comps,'/',minval(load_unbalancing(:,2))
  info=0
  call f_free(load_unbalancing)


END SUBROUTINE check_kpt_distributions
