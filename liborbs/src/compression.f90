!> @file
!! Datatypes and associated methods relative to the descriptors for the compressions wavelet descriptions
!! @author
!!    Copyright (C) 2016-2017 BigDFT group
!!    This file is distributed under the terms of the
!!    GNU General Public License, see ~/COPYING file
!!    or http://www.gnu.org/copyleft/gpl.txt .
!!    For the list of contributors, see ~/AUTHORS
!> Datatypes for wavefunction descriptors
module compression
  use liborbs_precisions
  use f_precisions, only: f_address
  implicit none

  private

  !> Parameters identifying the different strategy for the application of a projector
  !! in a localisation region
  integer, parameter :: STRATEGY_SKIP=0 !< The projector is not applied. This might happend when ilr and iat does not interact
  integer, parameter :: STRATEGY_MASK=1         !< Use mask arrays. The mask array has to be created before.
  integer, parameter :: STRATEGY_KEYS=2         !< Use keys. No mask nor packing. Equivalend to traditional application
  integer, parameter :: STRATEGY_MASK_PACK=3    !< Use masking and creates a pack arrays from them.
  !! Most likely this is the common usage for atoms
  !! with lots of projectors and localization regions "close" to them
  integer, parameter :: STRATEGY_KEYS_PACK=4    !< Use keys and pack arrays. Useful especially when there is no memory to create a lot of packing arrays,
  !! for example when lots of lrs interacts with lots of atoms


  !> Used for lookup table for compressed wavefunctions
  type, public :: wavefunctions_descriptors
     integer :: nvctr_c=0
     integer :: nvctr_f=0
     integer :: nseg_c=0
     integer :: nseg_f=0
     integer, dimension(:,:), pointer :: keyglob=>null()
     integer, dimension(:,:), pointer :: keygloc=>null()
     integer, dimension(:), pointer :: keyvloc=>null()
     integer, dimension(:), pointer :: keyvglob=>null()
     integer, dimension(:), pointer :: buffer=>null()
  end type wavefunctions_descriptors

  type, public :: ocl_wavefunctions_descriptors
     integer(f_address) :: keyg_c = 0_f_address, keyg_f = 0_f_address
     integer(f_address) :: keyv_c = 0_f_address, keyv_f = 0_f_address
     integer(f_address) :: keyg_c_host,keyg_f_host,keyv_c_host,keyv_f_host
  end type ocl_wavefunctions_descriptors

  !> arrays defining how a given projector and a given wavefunction descriptor should interact
  type, public :: wfd_to_wfd
     integer :: strategy=STRATEGY_SKIP !< can be STRATEGY_MASK,STRATEGY_KEYS,STRATEGY_MASK_PACK,STRATEGY_KEYS_PACK,STRATEGY_SKIP
     integer :: nmseg_c=0 !< number of segments intersecting in the coarse region
     integer :: nmseg_f=0 !< number of segments intersecting in the fine region
     integer, dimension(:,:), pointer :: mask=>null() !<mask array of dimesion 3,nmseg_c+nmseg_f for psp application
  end type wfd_to_wfd

  type, public :: workarrays_tolr
     integer :: nseg
     integer, dimension(:), pointer :: nbsegs_cf, keyag_lin_cf
  end type workarrays_tolr

  ! API used outside liborbs:
  public :: deallocate_wfd
  public :: init_wfd_from_full_grids, init_wfd_from_sub_grids
  public :: wfd_keys_from_buffer, wfd_keys_broadcast
  public :: copy_wfd
  public :: read_array_bin, read_array_txt, dump_array_bin, dump_array_txt
  public :: read_wfd_bin, read_wfd_txt, dump_wfd_bin, dump_wfd_txt
  public :: segment_to_grid, local_segment_to_grid, wfd_check
  public :: wfd_compress, wfd_decompress

  interface wfd_compress
     module procedure compress, compress_c
  end interface wfd_compress
  interface wfd_decompress
     module procedure decompress, decompress_c, decompress_1d, decompress_cf_1d
  end interface wfd_decompress
  
  public :: cproj_dot,cproj_pr_p_psi,pr_dot_psi

  public :: create_ocl_wfd, deallocate_ocl_wfd

  ! API used within liborbs:
  public :: nullify_wfd,wfd_null,allocate_wfd
  public :: nullify_wfd_pointers
  public :: extract_from_box, extract_from_sphere
  public :: send_wfd_keys, recv_wfd_keys
  public :: wfd_is_global, wfd_to_logrids
  public :: print_wfd

  public :: deallocate_wfd_to_wfd, deallocate_wfd_to_wfd_ptr
  public :: nullify_wfd_to_wfd,tolr_set_strategy
  public :: init_tolr
  public :: wfd_to_wfd_keys, wfd_to_wfd_keys_pack, wfd_to_wfd_mask, wfd_to_wfd_mask_pack
  public :: wfd_to_wfd_null
  public :: wfd_to_wfd_skip


  public :: set_workarrays_tolr, deallocate_workarrays_tolr, workarrays_tolr_add_wfd, workarrays_tolr_allocate

  public :: operator(==)

  interface operator(==)
     module procedure wfd_equals, wfd_to_wfd_equals
  end interface operator(==)

contains

  pure function a1_equals(a1, a2) result(equal)
    implicit none
    integer, dimension(:), intent(in) :: a1, a2

    logical :: equal

    equal = all(shape(a1) == shape(a2))
    if (equal) equal = all(a1 == a2)
  end function a1_equals

  pure function a2_equals(a1, a2) result(equal)
    implicit none
    integer, dimension(:, :), intent(in) :: a1, a2

    logical :: equal

    equal = all(shape(a1) == shape(a2))
    if (equal) equal = all(a1 == a2)
  end function a2_equals

  elemental pure function wfd_equals(wfd1, wfd2) result(equal)
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd1, wfd2
    logical :: equal

    equal = .false.
    if (wfd1%nvctr_c /= wfd2%nvctr_c .or. &
         wfd1%nvctr_f /= wfd2%nvctr_f .or. &
         wfd1%nseg_c /= wfd2%nseg_c .or. &
         wfd1%nseg_f /= wfd2%nseg_f) return
    if (associated(wfd1%keyglob) .neqv. associated(wfd2%keyglob)) return
    if (associated(wfd1%keyglob)) then
       if (.not. a2_equals(wfd1%keyglob, wfd2%keyglob)) return
    end if

    if (associated(wfd1%keygloc) .neqv. associated(wfd2%keygloc)) return
    if (associated(wfd1%keygloc)) then
       if (.not. a2_equals(wfd1%keygloc, wfd2%keygloc)) return
    end if

    if (associated(wfd1%keyvglob) .neqv. associated(wfd2%keyvglob)) return
    if (associated(wfd1%keyvglob)) then
       if (.not. a1_equals(wfd1%keyvglob, wfd2%keyvglob)) return
    end if

    if (associated(wfd1%keyvloc) .neqv. associated(wfd2%keyvloc)) return
    if (associated(wfd1%keyvloc)) then
       if (.not. a1_equals(wfd1%keyvloc, wfd2%keyvloc)) return
    end if

    equal = .true.
  end function wfd_equals

  pure function wfd_null() result(wfd)
    implicit none
    type(wavefunctions_descriptors) :: wfd
    call nullify_wfd(wfd)
  end function wfd_null

  pure subroutine nullify_wfd(wfd)
    implicit none
    type(wavefunctions_descriptors), intent(out) :: wfd
    wfd%nvctr_c=0
    wfd%nvctr_f=0
    wfd%nseg_c=0
    wfd%nseg_f=0
    call nullify_wfd_pointers(wfd)
  end subroutine nullify_wfd

  pure subroutine nullify_wfd_pointers(wfd)
    implicit none
    type(wavefunctions_descriptors), intent(inout) :: wfd
    call release_wfd(wfd)
    nullify(wfd%buffer)
  end subroutine nullify_wfd_pointers

  elemental pure function wfd_to_wfd_equals(wfd1, wfd2) result(equal)
    implicit none
    type(wfd_to_wfd), intent(in) :: wfd1, wfd2
    logical :: equal

    equal = .false.
    if (wfd1%strategy /= wfd2%strategy .or. &
         wfd1%nmseg_c /= wfd2%nmseg_c .or. &
         wfd1%nmseg_f /= wfd2%nmseg_f) return
    if (associated(wfd1%mask) .neqv. associated(wfd2%mask)) return
    if (associated(wfd1%mask)) then
       if (.not. a2_equals(wfd1%mask, wfd2%mask)) return
    end if

    equal = .true.
  end function wfd_to_wfd_equals

  !creators
  pure function wfd_to_wfd_null() result(tolr)
    implicit none
    type(wfd_to_wfd) :: tolr
    call nullify_wfd_to_wfd(tolr)
  end function wfd_to_wfd_null
  pure subroutine nullify_wfd_to_wfd(tolr)
    implicit none
    type(wfd_to_wfd), intent(out) :: tolr
    tolr%strategy=STRATEGY_SKIP
    tolr%nmseg_c=0
    tolr%nmseg_f=0
    nullify(tolr%mask)
  end subroutine nullify_wfd_to_wfd

  !destructors
  subroutine deallocate_wfd_to_wfd(tolr)
    use dynamic_memory
    implicit none
    type(wfd_to_wfd), intent(inout) :: tolr

    call f_free_ptr(tolr%mask)
  end subroutine deallocate_wfd_to_wfd

  pure function wfd_to_wfd_skip(tolr)
    implicit none
    type(wfd_to_wfd), intent(in) :: tolr
    logical :: wfd_to_wfd_skip

    wfd_to_wfd_skip = tolr%strategy == STRATEGY_SKIP
  end function wfd_to_wfd_skip

  pure function wfd_to_wfd_keys_pack(tolr)
    implicit none
    type(wfd_to_wfd), intent(in) :: tolr
    logical :: wfd_to_wfd_keys_pack

    wfd_to_wfd_keys_pack = tolr%strategy == STRATEGY_KEYS_PACK
  end function wfd_to_wfd_keys_pack

  pure function wfd_to_wfd_mask_pack(tolr)
    implicit none
    type(wfd_to_wfd), intent(in) :: tolr
    logical :: wfd_to_wfd_mask_pack

    wfd_to_wfd_mask_pack = tolr%strategy == STRATEGY_MASK_PACK
  end function wfd_to_wfd_mask_pack

  pure function wfd_to_wfd_mask(tolr)
    implicit none
    type(wfd_to_wfd), intent(in) :: tolr
    logical :: wfd_to_wfd_mask

    wfd_to_wfd_mask = tolr%strategy == STRATEGY_MASK
  end function wfd_to_wfd_mask

  pure function wfd_to_wfd_keys(tolr)
    implicit none
    type(wfd_to_wfd), intent(in) :: tolr
    logical :: wfd_to_wfd_keys

    wfd_to_wfd_keys = tolr%strategy == STRATEGY_KEYS
  end function wfd_to_wfd_keys

  subroutine deallocate_wfd_to_wfd_ptr(tolr)
    implicit none
    type(wfd_to_wfd), dimension(:), pointer :: tolr
    !local variables
    integer :: ilr
    if (.not. associated(tolr)) return
    do ilr=lbound(tolr,1),ubound(tolr,1)
       call deallocate_wfd_to_wfd(tolr(ilr))
    end do
    deallocate(tolr)
    nullify(tolr)
  end subroutine deallocate_wfd_to_wfd_ptr

  subroutine set_workarrays_tolr(w, wfd)
    use dynamic_memory
    implicit none
    type(workarrays_tolr), intent(out) :: w
    type(wavefunctions_descriptors), intent(in) :: wfd

    w%keyag_lin_cf = f_malloc_ptr(wfd%nseg_c + wfd%nseg_f, id="nbsegs_cf")
    nullify(w%nbsegs_cf)
    w%nseg = 0
  end subroutine set_workarrays_tolr
  
  subroutine workarrays_tolr_add_wfd(w, wfd)
    use dynamic_memory
    implicit none
    type(workarrays_tolr), intent(inout) :: w
    type(wavefunctions_descriptors), intent(in) :: wfd

    w%nseg = max(w%nseg, wfd%nseg_c + wfd%nseg_f)
  end subroutine workarrays_tolr_add_wfd

  subroutine workarrays_tolr_allocate(w)
    use dynamic_memory
    implicit none
    type(workarrays_tolr), intent(inout) :: w

    w%nbsegs_cf = f_malloc_ptr(w%nseg, id = "nbsegs_cf")
  end subroutine workarrays_tolr_allocate

  subroutine deallocate_workarrays_tolr(w)
    use dynamic_memory
    implicit none
    type(workarrays_tolr), intent(inout) :: w

    call f_free_ptr(w%nbsegs_cf)
    call f_free_ptr(w%keyag_lin_cf)
  end subroutine deallocate_workarrays_tolr

  !> here we should have already defined the number of segments
  subroutine allocate_wfd(wfd,global)
    use dynamic_memory
    use f_utils, only: f_get_option
    implicit none
    type(wavefunctions_descriptors), intent(inout) :: wfd
    logical, intent(in), optional :: global
    !local variables
    logical :: global_
    integer :: nsegs

    global_=f_get_option(opt=global,default=.false.)
!!$    global_=.false.
!!$    if(present(global)) global_=global

    nsegs=max(1,wfd%nseg_c+wfd%nseg_f)
!!$    wfd%keyvloc=f_malloc_ptr(nsegs,id='wfd%keyvloc')
!!$    wfd%keyvglob=f_malloc_ptr(nsegs,id='wfd%keyvglob')
!!$    wfd%keyglob=f_malloc_ptr((/2,nsegs/),id='wfd%keyglob')
!!$    wfd%keygloc=f_malloc_ptr((/2,nsegs/),id='wfd%keygloc')

    !allocate continguous array for communications
    if (.not. global_) then
!!$    wfd%keyvloc=f_malloc_ptr(nsegs,id='wfd%keyvloc')
!!$    wfd%keyvglob=f_malloc_ptr(nsegs,id='wfd%keyvglob')
!!$    wfd%keyglob=f_malloc_ptr((/2,nsegs/),id='wfd%keyglob')
!!$    wfd%keygloc=f_malloc_ptr((/2,nsegs/),id='wfd%keygloc')
       wfd%buffer=f_malloc_ptr(6*nsegs,id='wfd%buffer')
    else
       wfd%buffer=f_malloc_ptr(3*nsegs,id='wfd%buffer')
!!$       wfd%keyvglob=f_malloc_ptr(nsegs,id='wfd%keyvglob')
!!$       wfd%keyvloc=>wfd%keyvglob
!!$       wfd%keyglob=f_malloc_ptr((/2,nsegs/),id='wfd%keyglob')
!!$       wfd%keygloc=>wfd%keyglob
    end if
    call associate_wfd(wfd,nsegs,global_)

  END SUBROUTINE allocate_wfd

  pure function wfd_is_global(wfd) result(yes)
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd
    logical :: yes
    yes=associated(wfd%keyvloc, target = wfd%keyvglob) .and. &
         associated(wfd%keygloc, target = wfd%keyglob)

  end function wfd_is_global

  !wfd must be associated
  pure function wfd_has_global_shape(wfd) result(yes)
    type(wavefunctions_descriptors), intent(in) :: wfd
    logical :: yes
    !local variables
    integer :: nseg_buffer,nseg

    nseg=max(1,wfd%nseg_c+wfd%nseg_f)
    nseg_buffer=size(wfd%buffer)

    yes = nseg_buffer == 3*nseg
  end function wfd_has_global_shape

  subroutine assemble_wfd(wfd,global)
    use f_utils, only: f_get_option
    implicit none
    type(wavefunctions_descriptors), intent(inout) :: wfd
    logical, intent(in), optional :: global
    !local variables
    logical :: global_

!!$    global_=wfd_has_global_shape(wfd) !.false.
!!$    if(present(global)) global_=global

    global_=f_get_option(opt=global,default=wfd_has_global_shape(wfd))

    call associate_wfd(wfd,max(1,wfd%nseg_c+wfd%nseg_f),global_)
  end subroutine assemble_wfd

  subroutine associate_wfd(wfd,nsegs,global)
    use dynamic_memory
    implicit none
    integer, intent(in) :: nsegs
    type(wavefunctions_descriptors), intent(inout) :: wfd
    logical, intent(in) :: global
    !local variables
    integer, dimension(2) :: shp

    shp=[2,nsegs]
    if (.not. global) then
       wfd%keyvloc=>f_subptr(wfd%buffer,from=1,size=nsegs)
       wfd%keyvglob=>f_subptr(wfd%buffer,from=nsegs+1,size=nsegs)
       wfd%keyglob=>f_subptr2(wfd%buffer,from=2*nsegs+1,shape=shp)
       wfd%keygloc=>f_subptr2(wfd%buffer,from=4*nsegs+1,shape=shp)
    else
       wfd%keyvglob=>f_subptr(wfd%buffer,from=1,size=nsegs)
       wfd%keyglob=>f_subptr2(wfd%buffer,from=nsegs+1,shape=shp)
       wfd%keygloc => wfd%keyglob
       wfd%keyvloc => wfd%keyvglob
    end if
  end subroutine associate_wfd

  pure subroutine release_wfd(wfd)
    implicit none
    type(wavefunctions_descriptors), intent(inout) :: wfd

    nullify(wfd%keyvloc)
    nullify(wfd%keyvglob)
    nullify(wfd%keyglob)
    nullify(wfd%keygloc)
  end subroutine release_wfd

  subroutine send_wfd_keys(wfd,dest,tag,request,mpi_comm)
    use wrapper_MPI
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd
    integer, intent(in) :: dest !destination process
    integer, intent(in) :: tag !tag of the communication
    integer, intent(out) :: request !request of the immediate send
    integer, intent(in) :: mpi_comm

    call fmpi_send(wfd%buffer,dest=dest,tag=tag,comm=mpi_comm,request=request)
  end subroutine send_wfd_keys

  subroutine recv_wfd_keys(wfd,source,tag,request,mpi_comm)
    use wrapper_MPI
    implicit none
    type(wavefunctions_descriptors), intent(inout) :: wfd
    integer, intent(in) :: source !destination process
    integer, intent(in) :: tag !tag of the communication
    integer, intent(out) :: request !request of the immediate recv
    integer, intent(in) :: mpi_comm

    call fmpi_recv(wfd%buffer,source=source,tag=tag,comm=mpi_comm,request=request)
  end subroutine recv_wfd_keys

  !> bring one localization region on all the mpi processes
  !assume the in-place approach
  subroutine wfd_keys_broadcast(wfd,source,mpi_comm, global)
    use wrapper_MPI
    implicit none
    integer, intent(in) :: source
    type(wavefunctions_descriptors), intent(inout) :: wfd !assume that the segments are known by everyone
    integer, intent(in) :: mpi_comm
    logical, intent(in), optional :: global

    integer :: iproc, ierr

    call mpi_comm_rank(mpi_comm, iproc, ierr)
    if (iproc /= source .and. associated(wfd%buffer)) call deallocate_wfd(wfd)

    !assume the local approach with glob and loc allocated differently
    if (.not. associated(wfd%buffer)) then
       call allocate_wfd(wfd, global)
    end if
    !then fill the array
    call fmpi_bcast(wfd%buffer,root=source,comm=mpi_comm)
  end subroutine wfd_keys_broadcast


  !> De-Allocate wavefunctions_descriptors
  subroutine deallocate_wfd(wfd)
    use dynamic_memory
    implicit none
    type(wavefunctions_descriptors), intent(inout) :: wfd

    call release_wfd(wfd)
    call f_free_ptr(wfd%buffer)
!!$
!!$    !in case the two objects points to the same target
!!$    if (associated(wfd%keyglob, target = wfd%keygloc)) then
!!$       !assuming that globals has been created afterwards
!!$       nullify(wfd%keygloc)
!!$       call f_free_ptr(wfd%keyglob)
!!$    else
!!$       call f_free_ptr(wfd%keygloc)
!!$       call f_free_ptr(wfd%keyglob)
!!$    end if
!!$    if (associated(wfd%keyvloc, target= wfd%keyvglob)) then
!!$       nullify(wfd%keyvloc)
!!$       call f_free_ptr(wfd%keyvglob)
!!$    else
!!$       call f_free_ptr(wfd%keyvloc)
!!$       call f_free_ptr(wfd%keyvglob)
!!$    end if
  END SUBROUTINE deallocate_wfd


  subroutine copy_wfd(wfdin, wfdout)
    use dynamic_memory
    implicit none
    ! Calling arguments
    type(wavefunctions_descriptors), intent(in) :: wfdin
    type(wavefunctions_descriptors), intent(out) :: wfdout

    ! Local variables
    !integer:: istat,iis1, iie1, iis2, iie2,i1, i2, iall

    !nullify all pointers first
    call nullify_wfd(wfdout)

    wfdout%nvctr_c = wfdin%nvctr_c
    wfdout%nvctr_f = wfdin%nvctr_f
    wfdout%nseg_c = wfdin%nseg_c
    wfdout%nseg_f = wfdin%nseg_f

    !new method
    if (.not. associated(wfdin%buffer)) return
    call wfd_keys_from_buffer(wfdout,wfdin%buffer)

!!$    wfdout%buffer=f_malloc_ptr(src_ptr=wfdin%buffer,id='wfdout%buffer')
!!$    if (.not. associated(wfdout%buffer)) return
!!$    call assemble_wfd(wfdout,wfd_is_global(wfdin))

!!$    wfdout%keygloc=f_malloc_ptr(src_ptr=wfdin%keygloc,id='wfdout%keygloc')
!!$    wfdout%keyglob=f_malloc_ptr(src_ptr=wfdin%keyglob,id='wfdout%keyglob')
!!$    wfdout%keyvloc=f_malloc_ptr(src_ptr=wfdin%keyvloc,id='wfdout%keyvloc')
!!$    wfdout%keyvglob=f_malloc_ptr(src_ptr=wfdin%keyvglob,id='wfdout%keyvglob')

  end subroutine copy_wfd

  !to be used if buffer is not a nullified pointer
  subroutine wfd_keys_from_buffer(wfd,buffer)
    use dynamic_memory
    implicit none
    type(wavefunctions_descriptors), intent(inout) :: wfd
    integer, dimension(:), intent(in) :: buffer

    !new method
    wfd%buffer=f_malloc_ptr(src=buffer,id='wfd%buffer')
    call assemble_wfd(wfd)

  end subroutine wfd_keys_from_buffer

  !> Initialize the wfd_to_wfd descriptor starting from
  !! the descriptors of the localization regions
  subroutine init_tolr(tolr,wfd_lr,wfd_p,keyag_lin_cf,nbsegs_cf)
    use dynamic_memory
    use wrapper_linalg
    use f_utils
    implicit none
    !>descriptors of the localization region to mask
    type(wavefunctions_descriptors), intent(in) :: wfd_lr
    !>descriptors of the projectors
    type(wavefunctions_descriptors), intent(in) :: wfd_p
    !> array of the unstrided keyglob starting points of wfd_w
    integer, dimension(wfd_lr%nseg_c+wfd_lr%nseg_f), intent(inout) :: keyag_lin_cf
    !> number of common segments of the wfd_w for each of the segment of wfd_p.
    integer, dimension(wfd_p%nseg_c+wfd_p%nseg_f), intent(inout) :: nbsegs_cf
    !> structure for apply the projector to the corresponding locreg
    type(wfd_to_wfd), intent(inout) :: tolr

    call f_routine(id='init_tolr')

    !calculate the size of the mask array
    call vcopy(wfd_lr%nseg_c+wfd_lr%nseg_f,&
         wfd_lr%keyglob(1,1),2,keyag_lin_cf(1),1)
    call f_zero(nbsegs_cf)
    call mask_sizes(wfd_lr,wfd_p,keyag_lin_cf,nbsegs_cf,&
         tolr%nmseg_c,tolr%nmseg_f)
    !then allocate and fill it
    tolr%mask=&
         f_malloc0_ptr((/3,tolr%nmseg_c+tolr%nmseg_f/),&
         id='mask')
    !and filled
    call init_mask(wfd_lr,wfd_p,keyag_lin_cf,nbsegs_cf,&
         tolr%nmseg_c,tolr%nmseg_f,tolr%mask)

    call f_release_routine()

  end subroutine init_tolr

  subroutine tolr_set_strategy(tolr,strategy)
    use liborbs_errors
    implicit none
    character(len=*), intent(in) :: strategy
    type(wfd_to_wfd), intent(inout) :: tolr
    select case(trim(strategy))
    case('MASK_PACK','mask_pack')
       tolr%strategy=STRATEGY_MASK_PACK
    case('MASK','mask')
       tolr%strategy=STRATEGY_MASK
    case('KEYS','keys')
       tolr%strategy=STRATEGY_KEYS
    case('KEYS_PACK','keys_pack')
       tolr%strategy=STRATEGY_KEYS_PACK
    case default
       call f_err_throw('Unknown wfd_to_wfd strategy', err_id = LIBORBS_COMPRESSION_ERROR())
    end select

  end subroutine tolr_set_strategy

  !>find the size of the mask array for a given couple plr - llr
  subroutine mask_sizes(wfd_w,wfd_p,keyag_lin_cf,nbsegs_cf,nmseg_c,nmseg_f)

    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd_w,wfd_p
    !> array of the unstrided keyglob starting points of wfd_w, pre-filled
    integer, dimension(wfd_w%nseg_c+wfd_w%nseg_f), intent(in) :: keyag_lin_cf
    !> number of common segments of the wfd_w for each of the segment of wfd_p.
    !! should be initialized to zero at input
    integer, dimension(wfd_p%nseg_c+wfd_p%nseg_f), intent(inout) :: nbsegs_cf
    integer, intent(out) :: nmseg_c,nmseg_f

    call count_wblas_segs(wfd_w%nseg_c,wfd_p%nseg_c,keyag_lin_cf(1),&
         wfd_w%keyglob(1,1),wfd_p%keyglob(1,1),nbsegs_cf(1))
    !  print *,'no of points',sum(nbsegs_cf),wfd_w%nseg_c,wfd_p%nseg_c
    call integrate_nseg(wfd_p%nseg_c,nbsegs_cf(1),nmseg_c)
    !  print *,'no of points',nmseg_c

    if (wfd_w%nseg_f >0 .and. wfd_p%nseg_f > 0 ) then
       call count_wblas_segs(wfd_w%nseg_f,wfd_p%nseg_f,keyag_lin_cf(wfd_w%nseg_c+1),&
            wfd_w%keyglob(1,wfd_w%nseg_c+1),wfd_p%keyglob(1,wfd_p%nseg_c+1),&
            nbsegs_cf(wfd_p%nseg_c+1))
       call integrate_nseg(wfd_p%nseg_f,nbsegs_cf(wfd_p%nseg_c+1),nmseg_f)
    else
       nmseg_f=0
    end if

  contains

    !> count the total number of segments and define the integral array of displacements
    pure subroutine integrate_nseg(mseg,msegs,nseg_tot)
      implicit none
      integer, intent(in) :: mseg
      integer, dimension(mseg), intent(inout) :: msegs
      integer, intent(out) :: nseg_tot
      !local variables
      integer :: iseg,jseg

      nseg_tot=0
      do iseg=1,mseg
         jseg=msegs(iseg)
         msegs(iseg)=nseg_tot
         nseg_tot=nseg_tot+jseg
      end do
    end subroutine integrate_nseg

  end subroutine mask_sizes

  !>fill the mask array which has been previoulsly allocated and cleaned
  subroutine init_mask(wfd_w,wfd_p,keyag_lin_cf,nbsegs_cf,nmseg_c,nmseg_f,mask)
    implicit none
    integer, intent(in) :: nmseg_c,nmseg_f
    type(wavefunctions_descriptors), intent(in) :: wfd_w,wfd_p
    !> array of the unstrided keyglob starting points of wfd_w, pre-filled
    integer, dimension(wfd_w%nseg_c+wfd_w%nseg_f), intent(in) :: keyag_lin_cf
    !> number of common segments of the wfd_w for each of the segment of wfd_p.
    !! should be created by mask_sizes routine
    integer, dimension(wfd_p%nseg_c+wfd_p%nseg_f), intent(in) :: nbsegs_cf
    !>masking array. On output, it indicates for any of the segments
    !which are common between the wavefunction and the projector
    !the starting positions in the packed arrays of projectors and wavefunction
    !respectively
    integer, dimension(3,nmseg_c+nmseg_f), intent(inout) :: mask

    call fill_wblas_segs(wfd_w%nseg_c,wfd_p%nseg_c,nmseg_c,&
         nbsegs_cf(1),keyag_lin_cf(1),wfd_w%keyglob(1,1),wfd_p%keyglob(1,1),&
         wfd_w%keyvglob(1),wfd_p%keyvglob(1),mask)
    if (nmseg_f > 0) then
       call fill_wblas_segs(wfd_w%nseg_f,wfd_p%nseg_f,nmseg_f,&
            nbsegs_cf(wfd_p%nseg_c+1),keyag_lin_cf(wfd_w%nseg_c+1),&
            wfd_w%keyglob(1,wfd_w%nseg_c+1),wfd_p%keyglob(1,wfd_p%nseg_c+1),&
            wfd_w%keyvglob(wfd_w%nseg_c+1),wfd_p%keyvglob(wfd_p%nseg_c+1),&
            mask(1,nmseg_c+1))
    end if

  end subroutine init_mask

  subroutine pr_dot_psi(ncplx_p,n_p,wfd_p,pr,ncplx_w,n_w,wfd_w,psi,tolr,&
       wpack,scpr,cproj)
    use f_utils
    implicit none
    integer, intent(in) :: ncplx_p !< number of complex components of the projector
    integer, intent(in) :: n_p !< number of elements of the projector
    integer, intent(in) :: ncplx_w !< number of complex components of the wavefunction
    integer, intent(in) :: n_w !< number of complex components of the wavefunction
    type(wavefunctions_descriptors), intent(in) :: wfd_p !< descriptors of projectors
    type(wavefunctions_descriptors), intent(in) :: wfd_w !< descriptors of wavefunction
    !> interaction between the wavefunction and the psp projector
    type(wfd_to_wfd), intent(in) :: tolr
    !> components of the projectors, real and imaginary parts
    real(wp), dimension(wfd_p%nvctr_c+7*wfd_p%nvctr_f,ncplx_p,n_p), intent(in) :: pr
    !> components of wavefunctions, real and imaginary parts
    real(wp), dimension(wfd_w%nvctr_c+7*wfd_w%nvctr_f,ncplx_w,n_w), intent(in) :: psi
    !> workspaces for the packing array
    real(wp), dimension(wfd_p%nvctr_c+7*wfd_p%nvctr_f,n_w*ncplx_w), intent(out) :: wpack
    !> array of the scalar product between the projectors and the wavefunctions
    real(wp), dimension(ncplx_w,n_w,ncplx_p,n_p), intent(out) :: scpr
    !> array of the coefficients of the hgh projectors
    real(wp), dimension(max(ncplx_w,ncplx_p),n_w,n_p), intent(out) :: cproj

    call f_zero(wpack)
    !here also the strategy can be considered
    call proj_dot_psi(n_p*ncplx_p,wfd_p,pr,n_w*ncplx_w,wfd_w,psi,&
         tolr,wpack,scpr)
    !first create the coefficients for the application of the matrix
    !pdpsi = < p_i | psi >
    call full_coefficients('C',ncplx_p,n_p,'N',ncplx_w,n_w,scpr,'N',cproj)

  end subroutine pr_dot_psi

  !>perform the scalar product between two cproj arrays.
  !useful to calculate the nl projector energy
  subroutine cproj_dot(ncplx_p,n_p,ncplx_w,n_w,scpr,a,b,eproj)
    use wrapper_linalg, only: dot
    implicit none
    integer, intent(in) :: ncplx_p !< number of complex components of the projector
    integer, intent(in) :: n_p !< number of elements of the projector
    integer, intent(in) :: ncplx_w !< number of complex components of the wavefunction
    integer, intent(in) :: n_w !< number of elements of the wavefunction
    !> array of the scalar product between the projectors and the wavefunctions
    real(wp), dimension(ncplx_w,n_w,ncplx_p,n_p), intent(in) :: scpr
    real(wp), dimension(max(ncplx_w,ncplx_p),n_w,n_p), intent(out) :: a !<cproj, conjugated in output
    real(wp), dimension(max(ncplx_w,ncplx_p),n_w,n_p), intent(in) :: b !<cproj arrays
    real(wp), intent(out) :: eproj
  
    !then create the coefficients for the evaluation of the projector energy
    !pdpsi= < psi | p_i> = conj(< p_i | psi >)
    call full_coefficients('N',ncplx_p,n_p,'C',ncplx_w,n_w,scpr,'C',a)

    !the energy can be calculated here
      ! eproj=dot(max(ncplx_p,ncplx_w)*n_w*n_p,a(1,1,1),1,b(1,1,1),1)
    eproj=my_dot(max(ncplx_p,ncplx_w)*n_w*n_p,a,b)
  
    contains

    pure function my_dot(n,x,y) result(tt)
       implicit none
       integer , intent(in) :: n
       real(wp) :: tt
       real(wp), dimension(n), intent(in) :: x,y
       !local variables
       integer :: i

       tt=0.d0
       do i=1,n
          tt=tt+x(i)*y(i)
       end do
     end function

  end subroutine cproj_dot

  !> update of the psi
  subroutine cproj_pr_p_psi(cproj,ncplx_p,n_p,wfd_p,pr,ncplx_w,n_w,wfd_w,psi,tolr,&
       wpack,scpr)
    implicit none
    integer, intent(in) :: ncplx_p !< number of complex components of the projector
    integer, intent(in) :: n_p !< number of elements of the projector
    integer, intent(in) :: ncplx_w !< number of complex components of the wavefunction
    integer, intent(in) :: n_w !< number of complex components of the wavefunction
    type(wavefunctions_descriptors), intent(in) :: wfd_p !< descriptors of projectors
    type(wavefunctions_descriptors), intent(in) :: wfd_w !< descriptors of wavefunction
    !> interaction between the wavefuntion and the psp projector
    type(wfd_to_wfd), intent(in) :: tolr
    !> array of the coefficients of the hgh projectors
    real(wp), dimension(max(ncplx_w,ncplx_p),n_w,n_p), intent(in) :: cproj
    !> components of the projectors, real and imaginary parts
    real(wp), dimension(wfd_p%nvctr_c+7*wfd_p%nvctr_f,ncplx_p,n_p), intent(in) :: pr
    !> components of wavefunctions, real and imaginary parts
    real(wp), dimension(wfd_w%nvctr_c+7*wfd_w%nvctr_f,ncplx_w,n_w), intent(inout) :: psi
    !> workspaces for the packing array
    real(wp), dimension(wfd_p%nvctr_c+7*wfd_p%nvctr_f,n_w*ncplx_w), intent(out) :: wpack
    !> array of the scalar product between the projectors and the wavefunctions
    real(wp), dimension(ncplx_w,n_w,ncplx_p,n_p), intent(out) :: scpr

    !then the coefficients have to be transformed for the projectors
    call reverse_coefficients(ncplx_p,n_p,ncplx_w,n_w,cproj,scpr)

    call scpr_proj_p_hpsi(n_p*ncplx_p,wfd_p,pr,n_w*ncplx_w,wfd_w,&
         tolr,wpack,scpr,psi)
  end subroutine cproj_pr_p_psi


  !> Performs the scalar product of a projector with a wavefunction each one writeen in Daubechies basis
  !! with its own descriptors.
  !! A masking array is then calculated to avoid the calculation of bitonic search for the scalar product
  !! If the number of projectors is bigger than 1 the wavefunction is also packed in the number of components
  !! of the projector to ease its successive application
  subroutine proj_dot_psi(n_p,wfd_p,proj,n_w,wfd_w,psi,tolr,psi_pack,scpr)
    use wrapper_linalg
    implicit none
    integer, intent(in) :: n_p !< number of projectors (real and imaginary part included)
    integer, intent(in) :: n_w !< number of wavefunctions (real and imaginary part included)
!!$      integer, intent(in) :: nmseg_c,nmseg_f !< segments of the masking array
    type(wavefunctions_descriptors), intent(in) :: wfd_p !< descriptors of projectors
    type(wavefunctions_descriptors), intent(in) :: wfd_w !< descriptors of wavefunction
    real(wp), dimension(wfd_p%nvctr_c+7*wfd_p%nvctr_f,n_p), intent(in) :: proj !< components of the projectors
    real(wp), dimension(wfd_w%nvctr_c+7*wfd_w%nvctr_f,n_w), intent(in) :: psi !< components of wavefunction
    type(wfd_to_wfd), intent(in) :: tolr !< datatype for strategy information
!!$      integer, dimension(3,nmseg_c+nmseg_f), intent(in) :: tolr%mask !<lookup array in the wfn segments
!!$      !indicating the points where data have to be taken for dot product
!!$      ! always produced. Has to be initialized to zero first
    real(wp), dimension(wfd_p%nvctr_c+7*wfd_p%nvctr_f,n_w), intent(inout) :: psi_pack !< packed array of psi in projector form
    !needed only when n_p is bigger than one
    real(wp), dimension(n_w,n_p), intent(out) :: scpr !< array of the scalar product of all the components
    !local variables
    logical :: mask,pack!, parameter :: mask=.true.,pack=.true.
    integer :: is_w,is_sw,is_p,is_sp,iw,ip,is_sm
    !intensive routines
    external :: wpdot_keys_pack,wpdot_mask_pack

    if (tolr%strategy==STRATEGY_SKIP) return

    !calculate starting points of the fine regions
    !they have to be calculated considering that there could be no fine grid points
    !therefore the array values should not go out of bounds even though their value is actually not used
    is_w=wfd_w%nvctr_c+min(wfd_w%nvctr_f,1)
    is_sw=wfd_w%nseg_c+min(wfd_w%nseg_f,1)

    is_p=wfd_p%nvctr_c+min(wfd_p%nvctr_f,1)
    is_sp=wfd_p%nseg_c+min(wfd_p%nseg_f,1)

    is_sm=tolr%nmseg_c+min(tolr%nmseg_f,1)

    pack=(tolr%strategy==STRATEGY_MASK_PACK) .or. (tolr%strategy==STRATEGY_KEYS_PACK)
    mask=(tolr%strategy==STRATEGY_MASK_PACK) .or. (tolr%strategy==STRATEGY_MASK)

    if (pack) then
       if (.not. mask) then
          do iw=1,n_w
             call wpdot_keys_pack(wfd_w%nvctr_c,wfd_w%nvctr_f,wfd_w%nseg_c,wfd_w%nseg_f,&
                  wfd_w%keyvglob(1),wfd_w%keyvglob(is_sw),wfd_w%keyglob(1,1),wfd_w%keyglob(1,is_sw),&
                  psi(1,iw),psi(is_w,iw),&
                  wfd_p%nvctr_c,wfd_p%nvctr_f,wfd_p%nseg_c,wfd_p%nseg_f,&
                  wfd_p%keyvglob(1),wfd_p%keyvglob(is_sp),wfd_p%keyglob(1,1),wfd_p%keyglob(1,is_sp),&
                  proj(1,1),proj(is_p,1),&
                  psi_pack(1,iw),psi_pack(is_p,iw),scpr(iw,1))
          end do
       else
          do iw=1,n_w
             call wpdot_mask_pack(wfd_w%nvctr_c,wfd_w%nvctr_f,tolr%nmseg_c,tolr%nmseg_f,&
                  tolr%mask(1,1),tolr%mask(1,is_sm),psi(1,iw),psi(is_w,iw),&
                  wfd_p%nvctr_c,wfd_p%nvctr_f,proj(1,1),proj(is_p,1),&
                  psi_pack(1,iw),psi_pack(is_p,iw),scpr(iw,1))
          end do
       end if

       !now that the packed array is constructed linear algebra routine can be used to calculate
       !use multithreaded dgemm or customized ones in the case of no OMP parallelized algebra
       !scpr(iw,ip) = < psi_iw| p_ip >
       if (n_p > 1) then
!!$            call f_gemm(trans_a='T',a=psi_pack,&
!!$                 shape_b=[wfd_p%nvctr_c+7*wfd_p%nvctr_f,n_p-1],b=proj(1,2),&
!!$                 c=scpr(1,2),shape_c=[n_w,n_p-1])

          call gemm('T','N',n_w,n_p-1,wfd_p%nvctr_c+7*wfd_p%nvctr_f,1.0_wp,psi_pack(1,1),&
               wfd_p%nvctr_c+7*wfd_p%nvctr_f,proj(1,2),wfd_p%nvctr_c+7*wfd_p%nvctr_f,0.0_wp,&
               scpr(1,2),n_w)
       end if

    else
       do ip=1,n_p
          do iw=1,n_w
             call wpdot_keys(wfd_w%nvctr_c,wfd_w%nvctr_f,wfd_w%nseg_c,wfd_w%nseg_f,&
                  wfd_w%keyvglob(1),wfd_w%keyvglob(is_sw),wfd_w%keyglob(1,1),wfd_w%keyglob(1,is_sw),&
                  psi(1,iw),psi(is_w,iw),&
                  wfd_p%nvctr_c,wfd_p%nvctr_f,wfd_p%nseg_c,wfd_p%nseg_f,&
                  wfd_p%keyvglob(1),wfd_p%keyvglob(is_sp),wfd_p%keyglob(1,1),wfd_p%keyglob(1,is_sp),&
                  proj(1,ip),proj(is_p,ip),&
                  scpr(iw,ip))
          end do
       end do
    end if
  end subroutine proj_dot_psi


  !> Performs the update of a set of wavefunctions with a projector each one written in Daubechies basis
  !! with its own descriptors.
  !! A masking array is used calculated to avoid the calculation of bitonic search for the scalar product
  !! If the number of projectors is bigger than 1 the wavefunction is also given by packing in the number of components
  !! of the projector to ease its successive application
  subroutine scpr_proj_p_hpsi(n_p,wfd_p,proj,n_w,wfd_w,tolr,hpsi_pack,scpr,hpsi)
    use wrapper_linalg
    use f_utils
    implicit none
    integer, intent(in) :: n_p !< number of projectors (real and imaginary part included)
    integer, intent(in) :: n_w !< number of wavefunctions (real and imaginary part included)
!!$      integer, intent(in) :: nmseg_c,nmseg_f !< segments of the masking array
    type(wavefunctions_descriptors), intent(in) :: wfd_p !< descriptors of projectors
    type(wavefunctions_descriptors), intent(in) :: wfd_w !< descriptors of wavefunction
    real(wp), dimension(n_w,n_p), intent(in) :: scpr !< array of the scalar product of all the components
    real(wp), dimension(wfd_p%nvctr_c+7*wfd_p%nvctr_f,n_p), intent(in) :: proj !< components of the projectors
    type(wfd_to_wfd), intent(in) :: tolr
!!$      integer, dimension(3,nmseg_c+nmseg_f), intent(in) :: psi_mask !<lookup array in the wfn segments
    !indicating the points where data have to be taken for dot product
    ! always produced. Has to be initialized to zero first
    real(wp), dimension(wfd_p%nvctr_c+7*wfd_p%nvctr_f,n_w), intent(inout) :: hpsi_pack !< work array of hpsi in projector form
    !needed only when n_p is bigger than one

    real(wp), dimension(wfd_w%nvctr_c+7*wfd_w%nvctr_f,n_w), intent(inout) :: hpsi !< wavefunction result
    !local variables
    logical :: mask,pack !parameter :: mask=.false.,pack=.true.
    external :: waxpy_mask_unpack
    integer :: is_w,is_sw,is_p,is_sp,iw,is_sm

    if (tolr%strategy==STRATEGY_SKIP) return


    is_w=wfd_w%nvctr_c+min(wfd_w%nvctr_f,1)
    is_sw=wfd_w%nseg_c+min(wfd_w%nseg_f,1)

    is_p=wfd_p%nvctr_c+min(wfd_p%nvctr_f,1)
    is_sp=wfd_p%nseg_c+min(wfd_p%nseg_f,1)

    is_sm=tolr%nmseg_c+min(tolr%nmseg_f,1)

    pack=(tolr%strategy==STRATEGY_MASK_PACK) .or. (tolr%strategy==STRATEGY_KEYS_PACK)
    mask=(tolr%strategy==STRATEGY_MASK_PACK) .or. (tolr%strategy==STRATEGY_MASK)


    if (pack) then
       !once the coefficients are determined fill the components of the wavefunction with the last projector
       !linear algebra up to the second last projector
       !|psi_iw>=O_iw,jp| p_jp>

       if (n_p > 1) then
!!$            call f_gemm(a=proj(1,1),shape_a=[wfd_p%nvctr_c+7*wfd_p%nvctr_f,n_p-1],&
!!$                 b=scpr(1,1),shape_b=[n_w,n_p-1],trans_b='T',c=hpsi_pack)

          call gemm('N','T',wfd_p%nvctr_c+7*wfd_p%nvctr_f,n_w,n_p-1,&
               1.0_wp,proj(1,1),wfd_p%nvctr_c+7*wfd_p%nvctr_f,&
               scpr(1,1),n_w,0.0_wp,&
               hpsi_pack(1,1),wfd_p%nvctr_c+7*wfd_p%nvctr_f)
       else
          call f_zero(hpsi_pack)
       end if

       !then last projector
       if (mask) then
          do iw=1,n_w
             call waxpy_mask_unpack(wfd_w%nvctr_c,wfd_w%nvctr_f,tolr%nmseg_c,tolr%nmseg_f,&
                  tolr%mask(1,1),tolr%mask(1,is_sm),hpsi_pack(1,iw),hpsi_pack(is_p,iw),&
                  hpsi(1,iw),hpsi(is_w,iw),&
                  wfd_p%nvctr_c,wfd_p%nvctr_f,proj(1,n_p),proj(is_p,n_p),&
                  scpr(iw,n_p))
          end do
       else
          do iw=1,n_w
             call waxpy_keys_unpack(wfd_w%nvctr_c,wfd_w%nvctr_f,wfd_w%nseg_c,wfd_w%nseg_f,&
                  wfd_w%keyvglob(1),wfd_w%keyvglob(is_sw),wfd_w%keyglob(1,1),wfd_w%keyglob(1,is_sw),&
                  hpsi(1,iw),hpsi(is_w,iw),&
                  wfd_p%nvctr_c,wfd_p%nvctr_f,wfd_p%nseg_c,wfd_p%nseg_f,&
                  wfd_p%keyvglob(1),wfd_p%keyvglob(is_sp),&
                  wfd_p%keyglob(1,1),wfd_p%keyglob(1,is_sp),&
                  proj(1,n_p),proj(is_p,n_p),&
                  hpsi_pack(1,iw),hpsi_pack(is_p,iw),scpr(iw,n_p))
          end do
       end if
    else

    end if

  end subroutine scpr_proj_p_hpsi

  pure subroutine reverse_coefficients(ncplx_p,n_p,ncplx_w,n_w,pdpsi,scpr)
    implicit none
    integer, intent(in) :: ncplx_p,ncplx_w,n_p,n_w
    real(wp), dimension(max(ncplx_w,ncplx_p),n_w,n_p), intent(in) :: pdpsi
    real(wp), dimension(ncplx_w,n_w,ncplx_p,n_p), intent(out) :: scpr
    !local variables
    logical :: cplx_p,cplx_w,cplx_pw
    integer :: iw,ip,icplx

    cplx_p=ncplx_p==2
    cplx_w=ncplx_w==2
    cplx_pw=cplx_p .and. cplx_w

    if (cplx_pw) then
       do ip=1,n_p
          do iw=1,n_w
             scpr(1,iw,1,ip)=pdpsi(1,iw,ip)
             scpr(2,iw,1,ip)=pdpsi(2,iw,ip)
             scpr(1,iw,2,ip)=-pdpsi(2,iw,ip)
             scpr(2,iw,2,ip)=pdpsi(1,iw,ip)
          end do
       end do
       !copy the values, only one of the two might be 2
    else if (cplx_p) then
       do ip=1,n_p
          do icplx=1,ncplx_p
             do iw=1,n_w
                scpr(1,iw,icplx,ip)=pdpsi(icplx,iw,ip)
             end do
          end do
       end do
    else if (cplx_w) then
       do ip=1,n_p
          do iw=1,n_w
             do icplx=1,ncplx_w
                scpr(icplx,iw,1,ip)=pdpsi(icplx,iw,ip)
             end do
          end do
       end do
    else !real case
       do ip=1,n_p
          do iw=1,n_w
             scpr(1,iw,1,ip)=pdpsi(1,iw,ip)
          end do
       end do

    end if
  end subroutine reverse_coefficients

  !> Identify the coefficients
  pure subroutine full_coefficients(trans_p,ncplx_p,n_p,trans_w,ncplx_w,n_w,scpr,trans,pdpsi)
    implicit none
    integer, intent(in) :: ncplx_p,ncplx_w,n_p,n_w
    character(len=1), intent(in) :: trans_p,trans_w,trans
    real(wp), dimension(ncplx_w,n_w,ncplx_p,n_p), intent(in) :: scpr
    real(wp), dimension(max(ncplx_w,ncplx_p),n_w,n_p), intent(out) :: pdpsi
    !local variables
    logical :: cplx_p,cplx_w,cplx_pw
    integer :: iw,ip,ieps_p,ieps_w,ieps
    real(wp) :: prfr,prfi,pifr,pifi

    cplx_p=ncplx_p==2
    cplx_w=ncplx_w==2
    cplx_pw=cplx_p .and. cplx_w

    ieps_p=1
    if (trans_p=='C' .and. cplx_p) ieps_p=-1
    ieps_w=1
    if (trans_w=='C' .and. cplx_w) ieps_w=-1
    ieps=1
    if (trans=='C' .and. (cplx_p .or. cplx_w)) ieps=-1


    !the coefficients have to be transformed to the complex version
    if ((.not. cplx_p) .and. (.not.  cplx_w)) then
       !real case, simply copy the values
       do ip=1,n_p
          do iw=1,n_w
             pdpsi(1,iw,ip)=scpr(1,iw,1,ip)
          end do
       end do
    else
       !complex case, build real and imaginary part when applicable
       prfi=0.0_wp
       pifr=0.0_wp
       pifi=0.0_wp
       do ip=1,n_p
          do iw=1,n_w
             prfr=scpr(1,iw,1,ip)
             if (cplx_p) pifr=scpr(1,iw,2,ip)
             if (cplx_w) prfi=scpr(2,iw,1,ip)
             if (cplx_pw) pifi=scpr(2,iw,2,ip)
             !real part
             pdpsi(1,iw,ip)=prfr-ieps_p*ieps_w*pifi
             !imaginary part
             pdpsi(2,iw,ip)=ieps*ieps_w*prfi+ieps*ieps_p*pifr
          end do
       end do
    end if

  end subroutine full_coefficients

  subroutine init_wfd_from_full_grids(wfd, n1, n2, n3, logrid_c, logrid_f)
    use f_precisions, only: f_byte
    implicit none
    type(wavefunctions_descriptors), intent(out) :: wfd
    integer, intent(in) :: n1, n2, n3
    logical(f_byte), dimension(0:n1,0:n2,0:n3), intent(in) :: logrid_c,logrid_f

    integer, dimension(2,3) :: nbox

    nbox(:, 1) = (/ 0, n1 /)
    nbox(:, 2) = (/ 0, n2 /)
    nbox(:, 3) = (/ 0, n3 /)
    
    call init_wfd_from_sub_grids(wfd, n1, n2, n3, logrid_c, nbox, logrid_f, nbox, &
         .true.)
  end subroutine init_wfd_from_full_grids

  subroutine init_wfd_from_sub_grids(wfd, n1, n2, n3, logrid_c, nbox_c, logrid_f, nbox_f, do_allocate, nbox_local)
    use f_precisions, only: f_byte
    use dynamic_memory
    implicit none
    type(wavefunctions_descriptors), intent(out) :: wfd
    integer, intent(in) :: n1, n2, n3
    integer, dimension(2, 3), intent(in) :: nbox_c, nbox_f
    logical(f_byte), dimension(0:n1,0:n2,0:n3), intent(in) :: logrid_c,logrid_f
    logical, intent(in), optional :: do_allocate
    integer, dimension(2, 3), intent(in), optional :: nbox_local

    call nullify_wfd(wfd)
    
    ! Do the coarse region.
    call num_segkeys(n1,n2,n3, nbox_c(1,1),nbox_c(2,1), nbox_c(1,2),nbox_c(2,2), &
         nbox_c(1,3),nbox_c(2,3), logrid_c, wfd%nseg_c, wfd%nvctr_c)
    if (wfd%nseg_c == 0) return

    ! Do the fine region.
    call num_segkeys(n1,n2,n3, nbox_f(1,1),nbox_f(2,1), nbox_f(1,2),nbox_f(2,2), &
         nbox_f(1,3),nbox_f(2,3), logrid_f, wfd%nseg_f, wfd%nvctr_f)

    if (.not. present(do_allocate)) return
    if (.not. do_allocate) return

    ! allocations for arrays holding the wavefunctions and their data descriptors
    call allocate_wfd(wfd, global = .not. present(nbox_local))

    ! now fill the wavefunction descriptor arrays
    ! coarse grid quantities
    call segkeys(n1,n2,n3, nbox_c(1,1),nbox_c(2,1), nbox_c(1,2),nbox_c(2,2), &
         nbox_c(1,3),nbox_c(2,3), logrid_c, wfd%nseg_c, &
         wfd%keyglob(1,1), wfd%keyvglob(1))
    ! fine grid quantities
    if (wfd%nseg_f > 0) then
       call segkeys(n1,n2,n3,nbox_f(1,1),nbox_f(2,1), nbox_f(1,2),nbox_f(2,2), &
            nbox_f(1,3),nbox_f(2,3), logrid_f, wfd%nseg_f, &
            wfd%keyglob(1,wfd%nseg_c+1), wfd%keyvglob(wfd%nseg_c+1))
    end if

    if (present(nbox_local)) then
       call transform_keyglob_to_keygloc(n1 + 1, n2 + 1, n3 + 1, nbox_local, &
            wfd%nseg_c, wfd%keyglob(1,1), wfd%keygloc(1,1))
       if (wfd%nseg_f > 0) then
          call transform_keyglob_to_keygloc(n1 + 1, n2 + 1, n3 + 1, nbox_local, &
               wfd%nseg_f, wfd%keyglob(1, wfd%nseg_c + 1), wfd%keygloc(1, wfd%nseg_c + 1))
       end if
       call f_memcpy(n = wfd%nseg_c + wfd%nseg_f, src = wfd%keyvglob(1), dest = wfd%keyvloc(1))
    end if
  end subroutine init_wfd_from_sub_grids

  subroutine extract_from_box(wfd, n1, n2, n3, wfdG, nbox, outofzone)
    implicit none
    type(wavefunctions_descriptors), intent(out) :: wfd
    type(wavefunctions_descriptors), intent(in) :: wfdG
    integer, intent(in) :: n1, n2, n3
    integer, dimension(2, 3), intent(in) :: nbox
    integer, dimension(3), intent(in) :: outofzone

    ! define the wavefunction descriptors inside the localisation region
    !coarse part
    call num_segkeys_periodic(n1,n2,nbox(1,1),nbox(2,1), nbox(1,2),nbox(2,2), &
         nbox(1,3),nbox(2,3),wfdG%nseg_c,wfdG%nvctr_c,&
         wfdG%keygloc(1:,1:),wfd%nseg_c,wfd%nvctr_c,outofzone)
    !fine part
    call num_segkeys_periodic(n1,n2,nbox(1,1),nbox(2,1), nbox(1,2),nbox(2,2), &
         nbox(1,3),nbox(2,3),wfdG%nseg_f,wfdG%nvctr_f,&
         wfdG%keygloc(1:,wfdG%nseg_c+min(1,wfdG%nseg_f):),&
         wfd%nseg_f,wfd%nvctr_f,outofzone)

    !allocate the wavefunction descriptors following the needs
    call allocate_wfd(wfd)

    !Now, fill the descriptors:
    !coarse part
    call segkeys_periodic(n1,n2,n3,nbox(1,1),nbox(2,1), nbox(1,2),nbox(2,2), &
         nbox(1,3),nbox(2,3),&
         wfdG%nseg_c,wfdG%nvctr_c,wfdG%keygloc(1,1),&
         wfd%nseg_c,wfd%nvctr_c,&
         wfd%keygloc(1,1),wfd%keyglob(1,1),wfd%keyvloc(1),&
         wfd%keyvglob(1),&
         outofzone)

    !fine part
    if (wfd%nseg_f > 0) then
       call segkeys_periodic(n1,n2,n3,nbox(1,1),nbox(2,1), nbox(1,2),nbox(2,2), &
            nbox(1,3),nbox(2,3),wfdG%nseg_f,wfdG%nvctr_f,&
            wfdG%keygloc(1,wfdG%nseg_c+min(1,wfdG%nseg_f)),&
            wfd%nseg_f,wfd%nvctr_f,&
            wfd%keygloc(1,wfd%nseg_c+1),&
            wfd%keyglob(1,wfd%nseg_c+1),&
            wfd%keyvloc(wfd%nseg_c+1),&
            wfd%keyvglob(wfd%nseg_c+1),&
            outofzone)
    end if
  end subroutine extract_from_box

  subroutine extract_from_sphere(wfd, n1, n2, n3, ns1, ns2, ns3, perx, pery, perz, hx, hy, hz, wfdG, &
       at, radius, nbox)
    use liborbs_precisions
    use dynamic_memory
    implicit none
    type(wavefunctions_descriptors), intent(out) :: wfd
    type(wavefunctions_descriptors), intent(in) :: wfdG
    integer, intent(in) :: n1, n2, n3
    integer, intent(in) :: ns1, ns2, ns3
    logical, intent(in) :: perx, pery, perz
    real(gp), intent(in) :: hx, hy, hz
    real(gp), dimension(3), intent(in) :: at
    real(gp), intent(in) :: radius
    integer, dimension(2, 3), intent(in) :: nbox

    integer, allocatable :: keygloc_tmp(:,:)
    
    !coarse part
    call num_segkeys_sphere(perx, pery, perz, n1, n2, n3, &
         ns1, ns2, ns3, &
         hx, hy, hz, radius, at, &
         wfdG%nseg_c, wfdG%keygloc(1,1), &
         wfd%nseg_c, wfd%nvctr_c)

    !fine part
    call num_segkeys_sphere(perx, pery, perz, n1, n2, n3, &
         ns1, ns2, ns3, &
         hx, hy, hz, radius, at, &
         wfdG%nseg_f, wfdG%keygloc(1,wfdG%nseg_c+min(1,wfdG%nseg_f)), &
         wfd%nseg_f, wfd%nvctr_f)

    call allocate_wfd(wfd)
    
    keygloc_tmp = f_malloc((/2,max(1, wfd%nseg_c+wfd%nseg_f)/),id='keygloc_tmp')

    !coarse part
    call segkeys_Sphere(perx, pery, perz, n1, n2, n3, &
         ns1, ns2, ns3, &
         nbox(1,1),nbox(2,1), nbox(1,2),nbox(2,2), &
         nbox(1,3),nbox(2,3), &
         wfd%nseg_c, hx, hy, hz, radius, at, &
         wfdG%nseg_c, wfdG%keygloc, &
         wfd%nvctr_c, &
         wfd%keygloc(1,1),wfd%keyglob(1,1), &
         wfd%keyvloc(1), wfd%keyvglob(1), &
         keygloc_tmp(1,1))

    !fine part
    if (wfd%nseg_f > 0) then
       call segkeys_Sphere(perx, pery, perz, n1, n2, n3, &
            ns1, ns2, ns3, &
            nbox(1,1),nbox(2,1), nbox(1,2),nbox(2,2), &
            nbox(1,3),nbox(2,3), &
            wfd%nseg_f, hx, hy, hz, radius, at, &
            wfdG%nseg_f, wfdG%keygloc(1,wfdG%nseg_c+min(1,wfdG%nseg_f)),&
            wfd%nvctr_f, &
            wfd%keygloc(1,wfd%nseg_c+1), &
            wfd%keyglob(1,wfd%nseg_c+1), &
            wfd%keyvloc(wfd%nseg_c+1), &
            wfd%keyvglob(wfd%nseg_c+1), &
            keygloc_tmp(1,wfd%nseg_c+1))
    end if

    call f_free(keygloc_tmp)

  end subroutine extract_from_sphere

  subroutine decompress(wfd, n1, n2, n3, full, arr, scal)
    use liborbs_precisions
    use f_utils
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd
    integer, intent(in) :: n1, n2, n3
    real(wp), dimension(:, :, :, :, :, :), intent(out) :: full
    real(wp), dimension(wfd%nvctr_c + 7 * wfd%nvctr_f), intent(in) :: arr
    real(wp), dimension(0:7), optional :: scal

    integer :: iseg, n12, i0, i1, i2, i3, jj, i, nd1, nd2, nd3, ic
    real(wp), dimension(0:7) :: s

    call f_zero(full)
    n12 = n1 * n2
    nd1 = (size(full, 1) - n1) / 2 + 1
    nd2 = (size(full, 3) - n2) / 2 + 1
    nd3 = (size(full, 5) - n3) / 2 + 1
    s = 1._wp
    if (present(scal)) s = scal
    
    !$omp parallel default(private) shared(wfd,arr,full,n1,n12,nd1,nd2,nd3,s)
    !$omp do
    do iseg=1,wfd%nseg_c
       call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
       i2 = i2 + nd2
       i3 = i3 + nd3
       do i=i0+nd1,i1+nd1
          full(i,1,i2,1,i3,1) = arr(i-i0-nd1+jj) * s(0)
       enddo
    enddo
    !$omp enddo

    !$omp do
    do iseg=wfd%nseg_c+1,wfd%nseg_c+wfd%nseg_f
       call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
       i2 = i2 + nd2
       i3 = i3 + nd3
       ic = wfd%nvctr_c + 7*(jj-i0-nd1-1)
       do i=i0+nd1,i1+nd1
          full(i,2,i2,1,i3,1) = arr(ic + 7*i + 1) * s(1)
          full(i,1,i2,2,i3,1) = arr(ic + 7*i + 2) * s(2)
          full(i,2,i2,2,i3,1) = arr(ic + 7*i + 3) * s(3)
          full(i,1,i2,1,i3,2) = arr(ic + 7*i + 4) * s(4)
          full(i,2,i2,1,i3,2) = arr(ic + 7*i + 5) * s(5)
          full(i,1,i2,2,i3,2) = arr(ic + 7*i + 6) * s(6)
          full(i,2,i2,2,i3,2) = arr(ic + 7*i + 7) * s(7)
       enddo
    enddo
    !$omp enddo
    !$omp end parallel
  end subroutine decompress
  
  ! subroutine decompress_test_iter(wfd, n1, n2, n3, full, arr, scal)
  !   use liborbs_precisions
  !   use f_utils
  !   implicit none
  !   type(wavefunctions_descriptors), intent(in) :: wfd
  !   integer, intent(in) :: n1, n2, n3
  !   real(wp), dimension(:, :, :, :, :, :), intent(out) :: full
  !   real(wp), dimension(wfd%nvctr_c + 7 * wfd%nvctr_f), intent(in) :: arr
  !   real(wp), dimension(0:7), optional :: scal

  !   integer :: iseg, n12, i0, i1, i2, i3, jj, i, nd1, nd2, nd3, ic
  !   real(wp), dimension(0:7) :: s

  !   call f_zero(full)
  !   n12 = n1 * n2
  !   nd1 = (size(full, 1) - n1) / 2 + 1
  !   nd2 = (size(full, 3) - n2) / 2 + 1
  !   nd3 = (size(full, 5) - n3) / 2 + 1
  !   s = 1._wp
  !   if (present(scal)) s = scal
    
    ! nthreads=1
    ! !$omp parallel default(private) shared(wfd,arr,full,n1,n12,nd1,nd2,nd3,s)
    ! !$omp firstprivate(it)
    ! !$ nthreads = omp_get_num_threads()
    ! it = wfd_iterator(wfd)
    ! do while(iterating(on=it, group_by=['resolution']))
    !   call f_iter_getattr('resolution', res)
    !   select case(res)
    !   case(COARSE_)
    !     do while(iterating(on=it, keeping='resolution', equal_to=res))
    !       call f_iter_getattr('i2i3', iyz)
    !       call f_iter_getattr('starting_point_in_compressed', i0)
    !       call f_iter_getattr('local_point_in _compressed', jj)
    !       do i=i0+nd1,i1+nd1
    !           full(i,1,iyz(1)+nd2,1,iyz(2)+nd3,1) = arr(i-i0-nd1+jj) * s(0)
    !       enddo
    !     end do
    !   case(FINE_)
    !     do while(iterating(on=it, keeping='resolution', equal_to=res))
    !       call f_iter_getattr('i2i3', iyz)
    !       call f_iter_getattr('starting_point_in_compressed', i0)
    !       call f_iter_getattr('local_point_in _compressed', jj)
    !     do i=i0+nd1,i1+nd1
    !         full(i,2,i2,1,i3,1) = arr(ic + 7*i + 1) * s(1)
    !         full(i,1,i2,2,i3,1) = arr(ic + 7*i + 2) * s(2)
    !         full(i,2,i2,2,i3,1) = arr(ic + 7*i + 3) * s(3)
    !         full(i,1,i2,1,i3,2) = arr(ic + 7*i + 4) * s(4)
    !         full(i,2,i2,1,i3,2) = arr(ic + 7*i + 5) * s(5)
    !         full(i,1,i2,2,i3,2) = arr(ic + 7*i + 6) * s(6)
    !         full(i,2,i2,2,i3,2) = arr(ic + 7*i + 7) * s(7)
    !      enddo          
    !     end do

    !   end select
    ! end do
    ! !$omp end parallel

  !   !$omp parallel default(private) shared(wfd,arr,full,n1,n12,nd1,nd2,nd3,s)
  !   !$omp do
  !   do iseg=1,wfd%nseg_c
  !      call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
  !      i2 = i2 + nd2
  !      i3 = i3 + nd3
  !      do i=i0+nd1,i1+nd1
  !         full(i,1,i2,1,i3,1) = arr(i-i0-nd1+jj) * s(0)
  !      enddo
  !   enddo
  !   !$omp enddo

  !   !$omp do
  !   do iseg=wfd%nseg_c+1,wfd%nseg_c+wfd%nseg_f
  !      call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
  !      i2 = i2 + nd2
  !      i3 = i3 + nd3
  !      ic = wfd%nvctr_c + 7*(jj-i0-nd1-1)
  !      do i=i0+nd1,i1+nd1
  !         full(i,2,i2,1,i3,1) = arr(ic + 7*i + 1) * s(1)
  !         full(i,1,i2,2,i3,1) = arr(ic + 7*i + 2) * s(2)
  !         full(i,2,i2,2,i3,1) = arr(ic + 7*i + 3) * s(3)
  !         full(i,1,i2,1,i3,2) = arr(ic + 7*i + 4) * s(4)
  !         full(i,2,i2,1,i3,2) = arr(ic + 7*i + 5) * s(5)
  !         full(i,1,i2,2,i3,2) = arr(ic + 7*i + 6) * s(6)
  !         full(i,2,i2,2,i3,2) = arr(ic + 7*i + 7) * s(7)
  !      enddo
  !   enddo
  !   !$omp enddo
  !   !$omp end parallel
  ! end subroutine decompress


  subroutine decompress_1d(wfd, n1, n2, n3, full, arr)
    use liborbs_precisions
    use f_utils
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd
    integer, intent(in) :: n1, n2, n3
    real(wp), dimension(8*n1*n2*n3), intent(out) :: full
    real(wp), dimension(wfd%nvctr_c + 7 * wfd%nvctr_f), intent(in) :: arr

    integer :: iseg, n12, i0, i1, i2, i3, jj, i, ip, d1, d2, d3, ic

    call f_zero(full)
    
    d1 = n1
    d2 = n2 * 2 * n1
    d3 = n3 * 2 * n2 * 2 * n1

    n12 = n1 * n2

    !$omp parallel default(private) shared(wfd,arr,full,n12,n1,n2,n3,d1,d2,d3)
    !$omp do
    do iseg=1,wfd%nseg_c
       call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
       ip = 1 + i2 * 2 * n1 + i3 * 2 * n2 * 2 * n1
       do i=i0,i1
          full(ip + i) = arr(i-i0+jj)
       enddo
    enddo
    !$omp enddo

    !$omp do
    do iseg=wfd%nseg_c+1,wfd%nseg_c+wfd%nseg_f
       call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
       ip = 1 + i2 * 2 * d1 + i3 * 2 * d2
       ic = wfd%nvctr_c + 7*(jj-i0-1)
       do i=i0,i1
          full(ip + d1 + i) =           arr(ic + 7*i + 1)
          full(ip + d2 + i) =           arr(ic + 7*i + 2)
          full(ip + d1 + d2 + i) =      arr(ic + 7*i + 3)
          full(ip + d3 + i) =           arr(ic + 7*i + 4)
          full(ip + d1 + d3 + i) =      arr(ic + 7*i + 5)
          full(ip + d2 + d3 + i) =      arr(ic + 7*i + 6)
          full(ip + d1 + d2 + d3 + i) = arr(ic + 7*i + 7)
       enddo
    enddo
    !$omp enddo
    !$omp end parallel
  end subroutine decompress_1d
  
  subroutine decompress_c(wfd, n1, n2, n3, full, arr)
    use liborbs_precisions
    use f_utils
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd
    integer, intent(in) :: n1, n2, n3
    real(wp), dimension(0:n1-1, 0:n2-1, 0:n3-1), intent(out) :: full
    real(wp), dimension(wfd%nvctr_c + 7 * wfd%nvctr_f), intent(in) :: arr

    integer :: iseg, n12, i0, i1, i2, i3, jj, i

    call f_zero(full)
    n12 = n1 * n2
    
    !$omp parallel default(private) shared(wfd,arr,full,n1,n12)
    !$omp do
    do iseg=1,wfd%nseg_c
       call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
       do i=i0,i1
          full(i,i2,i3) = arr(i-i0+jj)
       enddo
    enddo
    !$omp enddo
    !$omp end parallel
  end subroutine decompress_c
  
  subroutine decompress_cf_1d(wfd, nc, nf, full_c, full_f, arr)
    use liborbs_precisions
    use f_utils
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd
    integer, dimension(2,3), intent(in) :: nc, nf
    real(wp), dimension(:), intent(inout) :: full_c, full_f
    real(wp), dimension(wfd%nvctr_c + 7 * wfd%nvctr_f), intent(in) :: arr

    !local variables
    integer :: iseg,jj,i1,i2,i3,i0,i, n1, n12, ip, ii, nf1, nf12

    call f_zero(full_c)
    call f_zero(full_f)
    n1 = nc(2,1) - nc(1,1) + 1
    n12 = n1 * (nc(2,2) - nc(1,2) + 1)
    nf1 = nf(2,1) - nf(1,1) + 1
    nf12 = nf1 * (nf(2,2) - nf(1,2) + 1)
    !$omp parallel default(private) &
    !$omp shared(full_c,full_f,arr,wfd,n1,n12,nf, nf1, nf12)
    ! coarse part
    !$omp do
    do iseg = 1, wfd%nseg_c
       call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
       ii = i3 * n12 + i2 * n1
       ip = jj - i0
       do i = i0, i1
          full_c(ii + i + 1) = arr(ip + i)
       enddo
    enddo
    !$omp enddo

    ! fine part
    !$omp do
    do iseg = wfd%nseg_c + 1, wfd%nseg_c + wfd%nseg_f
       call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
       ip = wfd%nvctr_c + 7 * (jj - i0 - 1)
       ii = 7*((i3 - nf(1,3)) * nf12 + (i2 - nf(1,2)) * nf1 - nf(1,1))
       do i=i0,i1
          full_f(ii + 7*i + 1) = arr(ip + 7*i + 1)
          full_f(ii + 7*i + 2) = arr(ip + 7*i + 2)
          full_f(ii + 7*i + 3) = arr(ip + 7*i + 3)
          full_f(ii + 7*i + 4) = arr(ip + 7*i + 4)
          full_f(ii + 7*i + 5) = arr(ip + 7*i + 5)
          full_f(ii + 7*i + 6) = arr(ip + 7*i + 6)
          full_f(ii + 7*i + 7) = arr(ip + 7*i + 7)
       enddo
    enddo
    !$omp enddo
    !$omp end parallel

  end subroutine decompress_cf_1d
  
  subroutine compress(wfd, n1, n2, n3, full, arr, scal)
    use liborbs_precisions
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd
    integer, intent(in) :: n1, n2, n3
    real(wp), dimension(:, :, :, :, :, :), intent(in) :: full
    real(wp), dimension(wfd%nvctr_c + 7 * wfd%nvctr_f), intent(out) :: arr
    real(wp), dimension(0:7), optional :: scal

    integer :: iseg, n12, i0, i1, i2, i3, jj, i, nd1, nd2, nd3
    real(wp), dimension(0:7) :: s

    n12 = n1 * n2
    nd1 = (size(full, 1) - n1) / 2 + 1
    nd2 = (size(full, 3) - n2) / 2 + 1
    nd3 = (size(full, 5) - n3) / 2 + 1
    s = 1._wp
    if (present(scal)) s = scal

    !$omp parallel default(private) shared(wfd,arr,full,n1,n12,nd1,nd2,nd3,s)
    !$omp do
    do iseg=1,wfd%nseg_c
       call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
       i2 = i2 + nd2
       i3 = i3 + nd3
       jj = jj - i0 - nd1
       do i=i0+nd1,i1+nd1
          arr(i+jj) = full(i,1,i2,1,i3,1) * s(0)
       enddo
    enddo
    !$omp enddo

    !$omp do
    do iseg=wfd%nseg_c+1,wfd%nseg_c+wfd%nseg_f
       call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
       i2 = i2 + nd2
       i3 = i3 + nd3
       jj = jj - i0 - nd1 - 1
       do i=i0+nd1,i1+nd1
          arr(wfd%nvctr_c + 7*(i+jj) + 1) = full(i,2,i2,1,i3,1) * s(1)
          arr(wfd%nvctr_c + 7*(i+jj) + 2) = full(i,1,i2,2,i3,1) * s(2)
          arr(wfd%nvctr_c + 7*(i+jj) + 3) = full(i,2,i2,2,i3,1) * s(3)
          arr(wfd%nvctr_c + 7*(i+jj) + 4) = full(i,1,i2,1,i3,2) * s(4)
          arr(wfd%nvctr_c + 7*(i+jj) + 5) = full(i,2,i2,1,i3,2) * s(5)
          arr(wfd%nvctr_c + 7*(i+jj) + 6) = full(i,1,i2,2,i3,2) * s(6)
          arr(wfd%nvctr_c + 7*(i+jj) + 7) = full(i,2,i2,2,i3,2) * s(7)
       enddo
    enddo
    !$omp enddo
    !$omp end parallel
  END SUBROUTINE compress

  subroutine compress_c(wfd, n1, n2, n3, full, arr)
    use liborbs_precisions
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd
    integer, intent(in) :: n1, n2, n3
    real(wp), dimension(0:n1-1, 0:n2-1, 0:n3-1), intent(in) :: full
    real(wp), dimension(wfd%nvctr_c + 7 * wfd%nvctr_f), intent(out) :: arr

    integer :: iseg, n12, i0, i1, i2, i3, jj, i

    n12 = n1 * n2

    !$omp parallel default(private) shared(wfd,arr,full,n1,n12)
    !$omp do
    do iseg=1,wfd%nseg_c
       call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
       do i=i0,i1
          arr(i-i0+jj) = full(i,i2,i3)
       enddo
    enddo
    !$omp enddo
    !$omp end parallel
  END SUBROUTINE compress_c

  subroutine wfd_to_logrids(n1,n2,n3,wfd,logrid_c,logrid_f)
    use f_precisions, only: f_byte
    use liborbs_errors
    implicit none
    !Arguments
    integer, intent(in) :: n1,n2,n3
    type(wavefunctions_descriptors), intent(in) :: wfd
    logical(f_byte), dimension(n1,n2,n3), intent(out) :: logrid_c,logrid_f
    !local variables
    integer :: iseg,i1,i2,i3,i0,nvctr_check,i,np

    np=n1*n2

    !coarse part
    logrid_c(:,:,:)=.false.
    !control variable
    nvctr_check=0
    !write(*,*) 'np, n1p1', np, n1p1
    do iseg=1,wfd%nseg_c
       call local_segment_to_grid(wfd, iseg, n1, np, i0, i1, i2, i3)
       do i=i0,i1
          nvctr_check=nvctr_check+1
          logrid_c(i+1,i2+1,i3+1)=.true.
       end do
    end do
    !check
    if (f_err_raise(nvctr_check /= wfd%nvctr_c, 'problem in wfd_to_logrid(coarse)', &
         err_id = LIBORBS_COMPRESSION_ERROR())) return

    !fine part
    logrid_f(:,:,:)=.false.
    !control variable
    nvctr_check=0
    do iseg=wfd%nseg_c+1,wfd%nseg_c+wfd%nseg_f
       call local_segment_to_grid(wfd, iseg, n1, np, i0, i1, i2, i3)
       do i=i0,i1
          nvctr_check=nvctr_check+1
          logrid_f(i+1,i2+1,i3+1)=.true.
       end do
    end do
    !check
    if (f_err_raise(nvctr_check /= wfd%nvctr_f, 'problem in wfd_to_logrid(coarse)', &
         err_id = LIBORBS_COMPRESSION_ERROR())) return

  END SUBROUTINE wfd_to_logrids

  subroutine print_wfd(wfd)
    use yaml_output
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd

    call yaml_mapping_open('Coarse resolution grid')!,flow=.true.)
    call yaml_map('No. of segments',wfd%nseg_c)
    call yaml_map('No. of points',wfd%nvctr_c)
    call yaml_mapping_close()

    call yaml_mapping_open('Fine resolution grid')!,flow=.true.)
    call yaml_map('No. of segments',wfd%nseg_f)
    call yaml_map('No. of points',wfd%nvctr_f)
    call yaml_mapping_close()

  END SUBROUTINE print_wfd

  subroutine create_ocl_wfd(GPU, context, queue, wfd, pin)
    implicit none
    type(ocl_wavefunctions_descriptors), intent(out) :: GPU
    integer(f_address), intent(in) :: context, queue
    type(wavefunctions_descriptors), intent(in) :: wfd
    logical, intent(in), optional :: pin

    logical :: pin_

    pin_ = .false.
    if (present(pin)) pin_ = pin

    !allocate and copy the compression-decompression keys
    call ocl_create_read_buffer(context,wfd%nseg_c*4*2,GPU%keyg_c)
    call ocl_create_read_buffer(context,wfd%nseg_c*4,GPU%keyv_c)
    call ocl_create_read_buffer(context,wfd%nseg_f*4*2,GPU%keyg_f)
    call ocl_create_read_buffer(context,wfd%nseg_f*4,GPU%keyv_f)

    if (pin_) call ocl_pin_read_buffer_async(context,queue,wfd%nseg_c*4*2,wfd%keygloc(1,1),GPU%keyg_c_host)
    call ocl_enqueue_write_buffer(queue,GPU%keyg_c,wfd%nseg_c*2*4,wfd%keygloc(1,1))
    if (pin_) call ocl_release_mem_object(GPU%keyg_c_host)

    if (pin_) call ocl_pin_read_buffer_async(context,queue,wfd%nseg_c*4,wfd%keyvloc,GPU%keyv_c_host)
    call ocl_enqueue_write_buffer(queue,GPU%keyv_c,wfd%nseg_c*4,wfd%keyvloc)
    if (pin_) call ocl_release_mem_object(GPU%keyv_c_host)

    if (wfd%nseg_f > 0) then
       if (pin_) call ocl_pin_read_buffer_async(context,queue,wfd%nseg_f*4*2,wfd%keygloc(1,wfd%nseg_c+1),GPU%keyg_f_host)
       call ocl_enqueue_write_buffer(queue,GPU%keyg_f,wfd%nseg_f*2*4,wfd%keygloc(1,wfd%nseg_c+1))
       if (pin_) call ocl_release_mem_object(GPU%keyg_f_host)

       if (pin_) call ocl_pin_read_buffer_async(context,queue,wfd%nseg_f*4,wfd%keyvloc(wfd%nseg_c+1),GPU%keyv_f_host)
       call ocl_enqueue_write_buffer(queue,GPU%keyv_f,wfd%nseg_f*4,wfd%keyvloc(wfd%nseg_c+1))
       if (pin_) call ocl_release_mem_object(GPU%keyv_f_host)
    end if
  end subroutine create_ocl_wfd

  subroutine deallocate_ocl_wfd(GPU)
    implicit none
    type(ocl_wavefunctions_descriptors), intent(inout) :: GPU

    if (GPU%keyg_c /= 0_f_address) call ocl_release_mem_object(GPU%keyg_c)
    if (GPU%keyv_c /= 0_f_address) call ocl_release_mem_object(GPU%keyv_c)
    if (GPU%keyg_f /= 0_f_address) call ocl_release_mem_object(GPU%keyg_f)
    if (GPU%keyv_f /= 0_f_address) call ocl_release_mem_object(GPU%keyv_f)

  end subroutine deallocate_ocl_wfd

  pure subroutine segment_to_grid(wfd,iseg,n1,n12,i0,i1,i2,i3,jj)
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd
    integer, intent(in) :: iseg
    integer, intent(in) :: n1,n12
    integer, intent(out) :: i0,i1,i2,i3
    integer, intent(out), optional :: jj
    !local variables
    integer :: j0,j1,ii

    if (present(jj)) jj=wfd%keyvglob(iseg)
    j0=wfd%keyglob(1,iseg)
    j1=wfd%keyglob(2,iseg)
    ii=j0-1
    i3=ii/n12
    ii=ii-i3*n12
    i2=ii/n1
    i0=ii-i2*n1
    i1=i0+j1-j0
  END SUBROUTINE segment_to_grid
  
  pure subroutine local_segment_to_grid(wfd,iseg,n1,n12,i0,i1,i2,i3,jj)
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd
    integer, intent(in) :: iseg
    integer, intent(in) :: n1,n12
    integer, intent(out) :: i0,i1,i2,i3
    integer, intent(out), optional :: jj
    !local variables
    integer :: j0,j1,ii

    if (present(jj)) jj=wfd%keyvloc(iseg)
    j0=wfd%keygloc(1,iseg)
    j1=wfd%keygloc(2,iseg)
    ii=j0-1
    i3=ii/n12
    ii=ii-i3*n12
    i2=ii/n1
    i0=ii-i2*n1
    i1=i0+j1-j0
  END SUBROUTINE local_segment_to_grid

  pure function wfd_check(wfd) result(valid)
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd
    logical :: valid

    integer :: mvctr1, mvctr2, iseg
    !check that the number of elements of the projector is coherent
    mvctr1=0
    do iseg=1,wfd%nseg_c
       mvctr1=mvctr1+wfd%keyglob(2,iseg)-wfd%keyglob(1,iseg)+1
    end do
    mvctr2=0
    do iseg=wfd%nseg_c+1,wfd%nseg_c+wfd%nseg_f
       mvctr2=mvctr2+wfd%keyglob(2,iseg)-wfd%keyglob(1,iseg)+1
    end do

    valid = (mvctr1 ==  wfd%nvctr_c) .and. (mvctr2 == wfd%nvctr_f)
  end function wfd_check

  subroutine dump_wfd_bin(wfd, unit)
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd
    integer, intent(in) :: unit

    integer :: iseg

    write(unit) wfd%nvctr_c, wfd%nvctr_f
    write(unit) wfd%nseg_c, wfd%nseg_f
    do iseg=1,wfd%nseg_c
       write(unit) wfd%keygloc(1:2,iseg), wfd%keyglob(1:2,iseg), &
            wfd%keyvloc(iseg), wfd%keyvglob(iseg)
    end do
    do iseg=wfd%nseg_c+1,wfd%nseg_c+wfd%nseg_f
       write(unit) wfd%keygloc(1:2,iseg), wfd%keyglob(1:2,iseg), &
            wfd%keyvloc(iseg), wfd%keyvglob(iseg)
    end do
  end subroutine dump_wfd_bin

  subroutine dump_wfd_txt(wfd, unit)
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd
    integer, intent(in) :: unit

    integer :: iseg

    write(unit,*) wfd%nvctr_c, wfd%nvctr_f
    write(unit,*) wfd%nseg_c, wfd%nseg_f
    do iseg=1,wfd%nseg_c
       write(unit,*) wfd%keygloc(:,iseg), wfd%keyglob(:,iseg), &
            wfd%keyvloc(iseg), wfd%keyvglob(iseg)
    end do
    do iseg=wfd%nseg_c+1,wfd%nseg_c+wfd%nseg_f
       write(unit,*) wfd%keygloc(:,iseg), wfd%keyglob(:,iseg), &
            wfd%keyvloc(iseg), wfd%keyvglob(iseg)
    end do
  end subroutine dump_wfd_txt

  subroutine read_wfd_bin(unit, wfd)
    use liborbs_errors
    implicit none
    type(wavefunctions_descriptors), intent(out), optional :: wfd
    integer, intent(in) :: unit

    integer :: i_stat, iseg, nvctr_c, nvctr_f, nseg_c, nseg_f
    integer :: ival(6)

    read(unit, iostat = i_stat) nvctr_c, nvctr_f
    if (f_err_raise(i_stat /= 0, 'nvctr read error', err_id = LIBORBS_COMPRESSION_ERROR())) return
    read(unit, iostat = i_stat) nseg_c, nseg_f
    if (f_err_raise(i_stat /= 0, 'nseg read error', err_id = LIBORBS_COMPRESSION_ERROR())) return
    if (present(wfd)) then
       wfd%nvctr_c = nvctr_c
       wfd%nvctr_f = nvctr_f
       wfd%nseg_c = nseg_c
       wfd%nseg_f = nseg_f
       call allocate_wfd(wfd)
       do iseg = 1, wfd%nseg_c + wfd%nseg_f
          read(unit, iostat = i_stat) wfd%keygloc(1:2,iseg), wfd%keyglob(1:2,iseg), wfd%keyvloc(iseg), wfd%keyvglob(iseg)
          if (f_err_raise(i_stat /= 0, 'keys read error', err_id = LIBORBS_COMPRESSION_ERROR())) return
       end do
    else
       do iseg = 1, nseg_c + nseg_f
          read(unit, iostat = i_stat) ival
          if (f_err_raise(i_stat /= 0, 'keys read error', err_id = LIBORBS_COMPRESSION_ERROR())) return
       end do
    end if
  end subroutine read_wfd_bin

  subroutine read_wfd_txt(unit, wfd)
    use liborbs_errors
    implicit none
    type(wavefunctions_descriptors), intent(out), optional :: wfd
    integer, intent(in) :: unit

    integer :: i_stat, iseg, nvctr_c, nvctr_f, nseg_c, nseg_f
    integer :: ival(6)

    read(unit, *, iostat = i_stat) nvctr_c, nvctr_f
    if (f_err_raise(i_stat /= 0, 'nvctr read error', err_id = LIBORBS_COMPRESSION_ERROR())) return
    read(unit, *, iostat = i_stat) nseg_c, nseg_f
    if (f_err_raise(i_stat /= 0, 'nseg read error', err_id = LIBORBS_COMPRESSION_ERROR())) return
    if (present(wfd)) then
       wfd%nvctr_c = nvctr_c
       wfd%nvctr_f = nvctr_f
       wfd%nseg_c = nseg_c
       wfd%nseg_f = nseg_f
       call allocate_wfd(wfd)
       do iseg = 1, wfd%nseg_c + wfd%nseg_f
          read(unit, *, iostat = i_stat) wfd%keygloc(1:2,iseg), wfd%keyglob(1:2,iseg), wfd%keyvloc(iseg), wfd%keyvglob(iseg)
          if (f_err_raise(i_stat /= 0, 'keys read error', err_id = LIBORBS_COMPRESSION_ERROR())) return
       end do
    else
       do iseg = 1, nseg_c + nseg_f
          read(unit, *, iostat = i_stat) ival
          if (f_err_raise(i_stat /= 0, 'keys read error', err_id = LIBORBS_COMPRESSION_ERROR())) return
       end do
    end if
  end subroutine read_wfd_txt

  subroutine dump_array_bin(wfd, unit, arr_c, arr_f, n1, n12)
    use liborbs_precisions
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd
    integer, intent(in) :: unit
    real(wp), dimension(wfd%nvctr_c), intent(in) :: arr_c
    real(wp), dimension(7,wfd%nvctr_f), intent(in) :: arr_f
    integer, intent(in) :: n1, n12

    integer :: i, i0, i1, i2, i3, jj, iseg
    real(wp) :: t1, t2, t3, t4, t5, t6, t7

    do iseg=1,wfd%nseg_c
       call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
       do i=i0,i1
          write(unit) i,i2,i3,arr_c(i-i0+jj)
       enddo
    enddo

    do iseg=wfd%nseg_c+1,wfd%nseg_c+wfd%nseg_f
       call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
       do i=i0,i1
          t1=arr_f(1,i-i0+jj)
          t2=arr_f(2,i-i0+jj)
          t3=arr_f(3,i-i0+jj)
          t4=arr_f(4,i-i0+jj)
          t5=arr_f(5,i-i0+jj)
          t6=arr_f(6,i-i0+jj)
          t7=arr_f(7,i-i0+jj)
          write(unit) i,i2,i3,t1,t2,t3,t4,t5,t6,t7
       enddo
    enddo
  end subroutine dump_array_bin

  subroutine dump_array_txt(wfd, unit, arr_c, arr_f, n1, n12)
    use liborbs_precisions
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd
    integer, intent(in) :: unit
    real(wp), dimension(wfd%nvctr_c), intent(in) :: arr_c
    real(wp), dimension(7,wfd%nvctr_f), intent(in) :: arr_f
    integer, intent(in) :: n1, n12

    integer :: i, i0, i1, i2, i3, jj, iseg
    real(wp) :: t1, t2, t3, t4, t5, t6, t7

    do iseg=1,wfd%nseg_c
       call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
       do i=i0,i1
          write(unit,'(3(i4),1x,e19.12)') i,i2,i3,arr_c(i-i0+jj)
       enddo
    enddo

    do iseg=wfd%nseg_c+1,wfd%nseg_c+wfd%nseg_f
       call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
       do i=i0,i1
          t1=arr_f(1,i-i0+jj)
          t2=arr_f(2,i-i0+jj)
          t3=arr_f(3,i-i0+jj)
          t4=arr_f(4,i-i0+jj)
          t5=arr_f(5,i-i0+jj)
          t6=arr_f(6,i-i0+jj)
          t7=arr_f(7,i-i0+jj)
          write(unit,'(3(i4),7(1x,e17.10))') i,i2,i3,t1,t2,t3,t4,t5,t6,t7
       enddo
    enddo
  end subroutine dump_array_txt

  subroutine read_array_bin(wfd, unit, arr)
    use liborbs_precisions
    use liborbs_errors
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd
    integer, intent(in) :: unit
    real(wp), dimension(wfd%nvctr_c+7*wfd%nvctr_f), intent(out) :: arr

    integer :: istat, i1, i2, i3, j
    
    do j = 1, wfd%nvctr_c
       read(unit, iostat = istat) i1, i2, i3, arr(j)
       if (f_err_raise(istat /= 0, "cannot read psi coarse values.", &
            err_id = LIBORBS_COMPRESSION_ERROR())) return
    end do
    do j = 1, wfd%nvctr_f
       read(unit, iostat = istat) i1, i2, i3, arr(wfd%nvctr_c + 7*(j-1) + 1), &
            arr(wfd%nvctr_c + 7*(j-1) + 2), arr(wfd%nvctr_c + 7*(j-1) + 3), &
            arr(wfd%nvctr_c + 7*(j-1) + 4), arr(wfd%nvctr_c + 7*(j-1) + 5), &
            arr(wfd%nvctr_c + 7*(j-1) + 6), arr(wfd%nvctr_c + 7*(j-1) + 7)
       if (f_err_raise(istat /= 0, "cannot read psi fine values.", &
            err_id = LIBORBS_COMPRESSION_ERROR())) return
    end do
  end subroutine read_array_bin

  subroutine read_array_txt(wfd, unit, arr)
    use liborbs_precisions
    use liborbs_errors
    implicit none
    type(wavefunctions_descriptors), intent(in) :: wfd
    integer, intent(in) :: unit
    real(wp), dimension(wfd%nvctr_c+7*wfd%nvctr_f), intent(out) :: arr

    integer :: istat, i1, i2, i3, j
    
    do j = 1, wfd%nvctr_c
       read(unit, *, iostat = istat) i1, i2, i3, arr(j)
       if (f_err_raise(istat /= 0, "cannot read psi coarse values.", &
            err_id = LIBORBS_COMPRESSION_ERROR())) return
    end do
    do j = 1, wfd%nvctr_f
       read(unit, *, iostat = istat) i1, i2, i3, arr(wfd%nvctr_c + 7*(j-1) + 1), &
            arr(wfd%nvctr_c + 7*(j-1) + 2), arr(wfd%nvctr_c + 7*(j-1) + 3), &
            arr(wfd%nvctr_c + 7*(j-1) + 4), arr(wfd%nvctr_c + 7*(j-1) + 5), &
            arr(wfd%nvctr_c + 7*(j-1) + 6), arr(wfd%nvctr_c + 7*(j-1) + 7)
       if (f_err_raise(istat /= 0, "cannot read psi fine values.", &
            err_id = LIBORBS_COMPRESSION_ERROR())) return
    end do
  end subroutine read_array_txt
  
end module compression

! Need to be out of the module to be able to be called with adresses.

!> Expands the compressed wavefunction in vector form (psi_c,psi_f) into the psig format
subroutine decompress_forstandard(wfd, nc, nf, full_c, full_f, arr, &
     scal, x_f1, x_f2, x_f3)
  use liborbs_precisions
  use compression
  implicit none
  type(wavefunctions_descriptors), intent(in) :: wfd
  integer, dimension(2, 3), intent(in) :: nc, nf
  real(wp), dimension(0:3), intent(in) :: scal
  real(wp), dimension(wfd%nvctr_c + 7 * wfd%nvctr_f), intent(in) :: arr
  real(wp), dimension(nc(1,1):nc(2,1), nc(1,2):nc(2,2), nc(1,3):nc(2,3)), &
       intent(inout) :: full_c
  real(wp), dimension(7, nf(1,1):nf(2,1), nf(1,2):nf(2,2), nf(1,3):nf(2,3)), &
       intent(inout) :: full_f
  real(wp), dimension(nf(1,1):nf(2,1), nf(1,2):nf(2,2), nf(1,3):nf(2,3)), &
       intent(inout) :: x_f1
  real(wp), dimension(nf(1,2):nf(2,2), nf(1,1):nf(2,1), nf(1,3):nf(2,3)), &
       intent(inout) :: x_f2
  real(wp), dimension(nf(1,3):nf(2,3), nf(1,1):nf(2,1), nf(1,2):nf(2,2)), &
       intent(inout) :: x_f3
  !local variables
  integer :: iseg,jj,i1,i2,i3,i0,i, n1, n12, ip

  n1 = nc(2,1) - nc(1,1) + 1
  n12 = n1 * (nc(2,2) - nc(1,2) + 1)
  !$omp parallel default(private) &
  !$omp shared(scal,full_c,full_f,x_f1,x_f2,x_f3) &
  !$omp shared(arr,wfd,n1,n12,nc)
  ! coarse part
  !$omp do
  do iseg = 1, wfd%nseg_c
     call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
     i2 = i2 + nc(1,2)
     i3 = i3 + nc(1,3)
     do i=i0,i1
        full_c(i+nc(1,1),i2,i3) = arr(i-i0+jj) * scal(0)
     enddo
  enddo
  !$omp enddo
  ! fine part
  !$omp do
  do iseg = wfd%nseg_c + 1, wfd%nseg_c + wfd%nseg_f
     call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
     ip = wfd%nvctr_c + 7 * (jj - i0 - 1)
     do i=i0,i1
        full_f(1,i,i2,i3) = arr(ip + 7*i + 1)*scal(1)
        x_f1(i,i2,i3) = full_f(1,i,i2,i3)

        full_f(2,i,i2,i3) = arr(ip + 7*i + 2)*scal(1)
        x_f2(i2,i,i3) = full_f(2,i,i2,i3)

        full_f(3,i,i2,i3) = arr(ip + 7*i + 3)*scal(2)
        full_f(4,i,i2,i3) = arr(ip + 7*i + 4)*scal(1)
        x_f3(i3,i,i2) = full_f(4,i,i2,i3)

        full_f(5,i,i2,i3) = arr(ip + 7*i + 5)*scal(2)
        full_f(6,i,i2,i3) = arr(ip + 7*i + 6)*scal(2)
        full_f(7,i,i2,i3) = arr(ip + 7*i + 7)*scal(3)
     enddo
  enddo
  !$omp enddo
  !$omp end parallel

END SUBROUTINE decompress_forstandard

!> Compresses a psig wavefunction into psi_c,psi_f form
subroutine compress_forstandard(wfd, nc, nf, arr, full_c, full_f, scal)
  use liborbs_precisions
  use compression
  implicit none
  type(wavefunctions_descriptors), intent(in) :: wfd
  integer, dimension(2, 3), intent(in) :: nc, nf
  real(wp), dimension(0:3), intent(in) :: scal
  real(wp), dimension(wfd%nvctr_c + 7 * wfd%nvctr_f), intent(out) :: arr
  real(wp), dimension(nc(1,1):nc(2,1), nc(1,2):nc(2,2), nc(1,3):nc(2,3)), &
       intent(in) :: full_c
  real(wp), dimension(7, nf(1,1):nf(2,1), nf(1,2):nf(2,2), nf(1,3):nf(2,3)), &
       intent(in) :: full_f
  !local variables
  integer :: iseg,jj,i1,i2,i3,i0,i,n1,n12,ip

  n1 = nc(2,1) - nc(1,1) + 1
  n12 = n1 * (nc(2,2) - nc(1,2) + 1)
  !$omp parallel default(private) &
  !$omp shared(scal,full_c,full_f) &
  !$omp shared(arr,wfd,n1,n12,nc)
  ! coarse part
  !$omp do
  do iseg = 1, wfd%nseg_c
     call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
     i2 = i2 + nc(1,2)
     i3 = i3 + nc(1,3)
     do i=i0,i1
        arr(i-i0+jj) = full_c(i+nc(1,1),i2,i3) * scal(0)
     enddo
  enddo
  !$omp enddo
  ! fine part
  !$omp do
  do iseg = wfd%nseg_c + 1, wfd%nseg_c + wfd%nseg_f
     call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
     ip = wfd%nvctr_c + 7 * (jj - i0 - 1)
     do i=i0,i1
        arr(ip + 7*i + 1) = full_f(1,i,i2,i3) * scal(1)
        arr(ip + 7*i + 2) = full_f(2,i,i2,i3) * scal(1)
        arr(ip + 7*i + 3) = full_f(3,i,i2,i3) * scal(2)
        arr(ip + 7*i + 4) = full_f(4,i,i2,i3) * scal(1)
        arr(ip + 7*i + 5) = full_f(5,i,i2,i3) * scal(2)
        arr(ip + 7*i + 6) = full_f(6,i,i2,i3) * scal(2)
        arr(ip + 7*i + 7) = full_f(7,i,i2,i3) * scal(3)
     enddo
  enddo
  !$omp enddo
  !$omp end parallel

END SUBROUTINE compress_forstandard

!> Compress the wavefunction psig and accumulate the result on the psi array
!! The wavefunction psig is distributed in the standard form (coarse and fine arrays)
subroutine compress_and_accumulate_standard(wfd, nc, nf, arr, full_c, full_f)
  use liborbs_precisions
  use compression
  implicit none
  type(wavefunctions_descriptors), intent(in) :: wfd
  integer, dimension(2,3), intent(in) :: nc, nf
  real(wp), dimension(wfd%nvctr_c + 7 * wfd%nvctr_f), intent(inout) :: arr
  real(wp), dimension(nc(1,1):nc(2,1), nc(1,2):nc(2,2), nc(1,3):nc(2,3)), &
       intent(in) :: full_c
  real(wp), dimension(7, nf(1,1):nf(2,1), nf(1,2):nf(2,2), nf(1,3):nf(2,3)), &
       intent(in) :: full_f
  !local variables
  integer :: iseg,jj,i1,i2,i3,i0,i,n1, n12, ip

  n1 = nc(2,1) - nc(1,1) + 1
  n12 = n1 * (nc(2,2) - nc(1,2) + 1)
  !$omp parallel default(shared) &
  !$omp private(iseg,jj,i1,i2,i3,i0,i,ip)

  ! coarse part
  !$omp do
  do iseg = 1, wfd%nseg_c
     call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
     i2 = i2 + nc(1,2)
     i3 = i3 + nc(1,3)
     do i=i0,i1
        arr(i-i0+jj) = arr(i-i0+jj) + full_c(i+nc(1,1),i2,i3)
     enddo
  enddo
  !$omp enddo
  ! fine part
  !$omp do
  do iseg=wfd%nseg_c + 1,wfd%nseg_c + wfd%nseg_f
     call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
     ip = wfd%nvctr_c + 7 * (jj - i0 - 1)
     do i=i0,i1
        arr(ip + 7*i + 1) = arr(ip + 7*i + 1) + full_f(1,i,i2,i3)
        arr(ip + 7*i + 2) = arr(ip + 7*i + 2) + full_f(2,i,i2,i3)
        arr(ip + 7*i + 3) = arr(ip + 7*i + 3) + full_f(3,i,i2,i3)
        arr(ip + 7*i + 4) = arr(ip + 7*i + 4) + full_f(4,i,i2,i3)
        arr(ip + 7*i + 5) = arr(ip + 7*i + 5) + full_f(5,i,i2,i3)
        arr(ip + 7*i + 6) = arr(ip + 7*i + 6) + full_f(6,i,i2,i3)
        arr(ip + 7*i + 7) = arr(ip + 7*i + 7) + full_f(7,i,i2,i3)
     enddo
  enddo
  !$omp enddo
  !$omp end parallel

end subroutine compress_and_accumulate_standard

!> Compress the wavefunction psig and accumulate the result on the psi array
!! The wavefunction psig is distributed in the mixed form (fisrt coarse then fine components in each direction)
subroutine compress_and_accumulate_mixed(wfd, nc, arr, full)
  use liborbs_precisions
  use compression
  implicit none
  integer, dimension(2,3), intent(in) :: nc
  type(wavefunctions_descriptors), intent(in) :: wfd
  real(wp), dimension(wfd%nvctr_c + 7 * wfd%nvctr_f), intent(inout) :: arr
  real(wp), dimension(nc(1,1):nc(2,1),2, nc(1,2):nc(2,2),2, nc(1,3):nc(2,3),2), &
       intent(in) :: full
  !local variables
  integer :: iseg,jj,i1,i2,i3,i0,i,n1, n12, ip

  n1 = nc(2,1) - nc(1,1) + 1
  n12 = n1 * (nc(2,2) - nc(1,2) + 1)
  !$omp parallel default(shared) &
  !$omp private(iseg,jj,i1,i2,i3,i0,i,ip)
  
  ! coarse part
  !$omp do
  do iseg=1,wfd%nseg_c
     call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
     i2 = i2 + nc(1,2)
     i3 = i3 + nc(1,3)
     do i=i0,i1
        arr(i-i0+jj) = arr(i-i0+jj) + full(i+nc(1,1),1,i2,1,i3,1)
     enddo
  enddo
  !$omp enddo
  ! fine part
  !$omp do
  do iseg=wfd%nseg_c + 1,wfd%nseg_c + wfd%nseg_f
     call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
     ip = wfd%nvctr_c + 7 * (jj - i0 - 1)
     do i=i0,i1
        arr(ip + 7*i + 1) = arr(ip + 7*i + 1) + full(i+nc(1,1),2,i2,1,i3,1)
        arr(ip + 7*i + 2) = arr(ip + 7*i + 2) + full(i+nc(1,1),1,i2,2,i3,1)
        arr(ip + 7*i + 3) = arr(ip + 7*i + 3) + full(i+nc(1,1),2,i2,2,i3,1)
        arr(ip + 7*i + 4) = arr(ip + 7*i + 4) + full(i+nc(1,1),1,i2,1,i3,2)
        arr(ip + 7*i + 5) = arr(ip + 7*i + 5) + full(i+nc(1,1),2,i2,1,i3,2)
        arr(ip + 7*i + 6) = arr(ip + 7*i + 6) + full(i+nc(1,1),1,i2,2,i3,2)
        arr(ip + 7*i + 7) = arr(ip + 7*i + 7) + full(i+nc(1,1),2,i2,2,i3,2)
     enddo
  enddo
  !$omp enddo
  !$omp end parallel
  
end subroutine compress_and_accumulate_mixed

!> Expands the compressed wavefunction in vector form (psi_c,psi_f) 
!! into fine scaling functions (psifscf)
subroutine decompress_sd_scal(wfd,n1,n2,n3,arr,full,scal)
  use liborbs_precisions
  use compression
  use f_utils, only: f_zero
  implicit none
  type(wavefunctions_descriptors), intent(in) :: wfd
  integer, intent(in) :: n1,n2,n3
  real(gp),intent(in)::scal(0:7)
  real(wp), dimension(wfd%nvctr_c + 7*wfd%nvctr_f), intent(in) :: arr
  real(wp), dimension(0:7,0:n1-1,0:n2-1,0:n3-1), intent(out) :: full
  !local variables
  integer :: iseg,jj,i1,i2,i3,i0,i,ip

  call f_zero(full)

  !$omp parallel default(private) &
  !$omp shared(full,arr,wfd,n1,n2,n3,scal)
  
  ! coarse part

  !$omp do
  do iseg=1,wfd%nseg_c
     call local_segment_to_grid(wfd, iseg, n1, n1*n2, i0, i1, i2, i3, jj)
     do i=i0,i1
        full(0,i,i2,i3)=arr(i-i0+jj)*scal(0)
     enddo
  enddo
  !$omp enddo

  ! fine part
  !$omp do
  do iseg=wfd%nseg_c+1,wfd%nseg_c+wfd%nseg_f
     call local_segment_to_grid(wfd, iseg, n1, n1*n2, i0, i1, i2, i3, jj)
     ip = wfd%nvctr_c + 7*(jj-i0-1)
     do i=i0,i1
        full(1,i,i2,i3)=arr(ip + 7*i + 1)*scal(1)
        full(2,i,i2,i3)=arr(ip + 7*i + 2)*scal(2)
        full(3,i,i2,i3)=arr(ip + 7*i + 3)*scal(3)
        full(4,i,i2,i3)=arr(ip + 7*i + 4)*scal(4)
        full(5,i,i2,i3)=arr(ip + 7*i + 5)*scal(5)
        full(6,i,i2,i3)=arr(ip + 7*i + 6)*scal(6)
        full(7,i,i2,i3)=arr(ip + 7*i + 7)*scal(7)
     enddo
  enddo

  !$omp enddo

  !$omp end parallel

END SUBROUTINE decompress_sd_scal


subroutine compress_sd_scal(wfd,n1,n2,n3,full,arr,scal)
  use liborbs_precisions
  use compression
  implicit none
  type(wavefunctions_descriptors), intent(in) :: wfd
  integer, intent(in) :: n1,n2,n3
  real(gp),intent(in)::scal(0:7)
  real(wp), dimension(wfd%nvctr_c + 7*wfd%nvctr_f), intent(out) :: arr
  real(wp), dimension(0:7,0:n1-1,0:n2-1,0:n3-1), intent(in) :: full
  !local variables
  integer :: iseg,jj,i1,i2,i3,i0,i,ip

  !$omp parallel default(private) &
  !$omp shared(full,arr,wfd,n1,n2,n3,scal)
  
  ! coarse part
  !$omp do
  do iseg=1,wfd%nseg_c
     call local_segment_to_grid(wfd, iseg, n1, n1*n2, i0, i1, i2, i3, jj)
     do i=i0,i1
        arr(i-i0+jj)=full(0,i,i2,i3)*scal(0)
     enddo
  enddo
  !$omp enddo

  ! fine part
  !$omp do
  do iseg=wfd%nseg_c+1,wfd%nseg_c+wfd%nseg_f
     call local_segment_to_grid(wfd, iseg, n1, n1*n2, i0, i1, i2, i3, jj)
     ip = wfd%nvctr_c + 7*(jj-i0-1)
     do i=i0,i1
        arr(ip + 7*i + 1)=full(1,i,i2,i3)*scal(1)
        arr(ip + 7*i + 2)=full(2,i,i2,i3)*scal(2)
        arr(ip + 7*i + 3)=full(3,i,i2,i3)*scal(3)
        arr(ip + 7*i + 4)=full(4,i,i2,i3)*scal(4)
        arr(ip + 7*i + 5)=full(5,i,i2,i3)*scal(5)
        arr(ip + 7*i + 6)=full(6,i,i2,i3)*scal(6)
        arr(ip + 7*i + 7)=full(7,i,i2,i3)*scal(7)
     enddo
  enddo
  !$omp enddo
  !$omp end parallel

END SUBROUTINE compress_sd_scal

!> Expands the compressed wavefunction in vector form (psi_c,psi_f) into the psig format
subroutine decompress_for_quartic_convolutions(wfd, nc, nf, &
     scal, arr, xx_c, xy_c, xz_c, xx_f, xy_f, xz_f, xx_f1, xy_f2, xz_f4)
  use liborbs_precisions
  use compression
  implicit none
  type(wavefunctions_descriptors), intent(in) :: wfd
  integer, dimension(2,3), intent(in) :: nc, nf
  real(wp), dimension(0:3), intent(in) :: scal
  real(wp), dimension(wfd%nvctr_c + 7*wfd%nvctr_f), intent(in) :: arr
  real(wp), dimension(nc(1,1):nc(2,1),nc(1,2):nc(2,2),nc(1,3):nc(2,3)), intent(inout) :: xx_c
  real(wp), dimension(nc(1,2):nc(2,2),nc(1,1):nc(2,1),nc(1,3):nc(2,3)), intent(inout) :: xy_c
  real(wp), dimension(nc(1,3):nc(2,3),nc(1,1):nc(2,1),nc(1,2):nc(2,2)), intent(inout) :: xz_c
  real(wp), dimension(7,nf(1,1):nf(2,1),nf(1,2):nf(2,2),nf(1,3):nf(2,3)), intent(inout) :: xx_f
  real(wp), dimension(7,nf(1,2):nf(2,2),nf(1,1):nf(2,1),nf(1,3):nf(2,3)), intent(inout) :: xy_f
  real(wp), dimension(7,nf(1,3):nf(2,3),nf(1,1):nf(2,1),nf(1,2):nf(2,2)), intent(inout) :: xz_f
  real(wp), dimension(nf(1,1):nf(2,1),nf(1,2):nf(2,2),nf(1,3):nf(2,3)), intent(inout) :: xx_f1
  real(wp), dimension(nf(1,2):nf(2,2),nf(1,1):nf(2,1),nf(1,3):nf(2,3)), intent(inout) :: xy_f2
  real(wp), dimension(nf(1,3):nf(2,3),nf(1,1):nf(2,1),nf(1,2):nf(2,2)), intent(inout) :: xz_f4
  !local variables
  integer :: iseg,jj,i1,i2,i3,i0,i,ip, n1, n12

  n1 = nc(2,1)-nc(1,1)+1
  n12 = n1 * (nc(2,2)-nc(1,2)+1)
  !$omp parallel default(private) &
  !$omp shared(scal) &
  !$omp shared(arr,wfd,n1,n12,nc,xx_c, xy_c, xz_c, xx_f, xy_f, xz_f, xx_f1, xy_f2, xz_f4)
  !!! coarse part
  !$omp do
  do iseg=1,wfd%nseg_c
     call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
     i2 = i2 + nc(1, 2)
     i3 = i3 + nc(1, 3)
     do i=i0 + nc(1,1),i1+nc(1,1)
        xx_c(i,i2,i3)=arr(i-i0-nc(1,1)+jj)*scal(0)
        xy_c(i2,i,i3)=arr(i-i0-nc(1,1)+jj)*scal(0)
        xz_c(i3,i,i2)=arr(i-i0-nc(1,1)+jj)*scal(0)
     enddo
  enddo
  !$omp enddo
  !!! fine part
  !$omp do
  do iseg=wfd%nseg_c+1,wfd%nseg_c+wfd%nseg_f
     call local_segment_to_grid(wfd, iseg, n1, n12, i0, i1, i2, i3, jj)
     ip = wfd%nvctr_c + 7*(jj-i0-1)
     do i=i0,i1
        xx_f1(i,i2,i3)=arr(ip + 7*i + 1)*scal(1)
        xx_f(1,i,i2,i3)=arr(ip + 7*i + 1)*scal(1)
        xy_f(1,i2,i,i3)=arr(ip + 7*i + 1)*scal(1)
        xz_f(1,i3,i,i2)=arr(ip + 7*i + 1)*scal(1)

        xy_f2(i2,i,i3)=arr(ip + 7*i + 2)*scal(1)
        xx_f(2,i,i2,i3)=arr(ip + 7*i + 2)*scal(1)
        xy_f(2,i2,i,i3)=arr(ip + 7*i + 2)*scal(1)
        xz_f(2,i3,i,i2)=arr(ip + 7*i + 2)*scal(1)

        xx_f(3,i,i2,i3)=arr(ip + 7*i + 3)*scal(2)
        xy_f(3,i2,i,i3)=arr(ip + 7*i + 3)*scal(2)
        xz_f(3,i3,i,i2)=arr(ip + 7*i + 3)*scal(2)

        xz_f4(i3,i,i2)=arr(ip + 7*i + 4)*scal(1)
        xx_f(4,i,i2,i3)=arr(ip + 7*i + 4)*scal(1)
        xy_f(4,i2,i,i3)=arr(ip + 7*i + 4)*scal(1)
        xz_f(4,i3,i,i2)=arr(ip + 7*i + 4)*scal(1)

        xx_f(5,i,i2,i3)=arr(ip + 7*i + 5)*scal(2)
        xy_f(5,i2,i,i3)=arr(ip + 7*i + 5)*scal(2)
        xz_f(5,i3,i,i2)=arr(ip + 7*i + 5)*scal(2)

        xx_f(6,i,i2,i3)=arr(ip + 7*i + 6)*scal(2)
        xy_f(6,i2,i,i3)=arr(ip + 7*i + 6)*scal(2)
        xz_f(6,i3,i,i2)=arr(ip + 7*i + 6)*scal(2)

        xx_f(7,i,i2,i3)=arr(ip + 7*i + 7)*scal(3)
        xy_f(7,i2,i,i3)=arr(ip + 7*i + 7)*scal(3)
        xz_f(7,i3,i,i2)=arr(ip + 7*i + 7)*scal(3)
     enddo
  enddo
 !$omp enddo
 !$omp end parallel

END SUBROUTINE decompress_for_quartic_convolutions
