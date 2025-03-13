module liborbs_manager
  use f_precisions, only: f_long, f_address
  use liborbs_precisions
  use liborbs_workarrays, only: workarr_sumrho, workarr_locham, workarr_precond, &
       workarr_quartic_convolutions, workarr_tensor_prod
  implicit none
  private
  
  type wvf_mem_buffer
     real(wp), dimension(:,:), pointer :: mem => null()
     integer(f_address), dimension(:,:), pointer :: gpu => null()
  end type wvf_mem_buffer

  type wvf_mem_cache
     integer :: i_buffer = 0
     type(wvf_mem_buffer) :: w_1
     type(wvf_mem_buffer) :: w_2
     type(wvf_mem_buffer) :: w_3
     type(wvf_mem_buffer) :: w_4
     type(wvf_mem_buffer) :: w_5
  end type wvf_mem_cache

  type wvf_manager
     integer :: nspinor = 1

     !> Non zero in case of multiple lr
     integer(f_long) :: max_daub = 0
     integer(f_long) :: max_mesh = 0

     type(workarr_sumrho), pointer :: w_sumrho => null()
     type(workarr_locham), pointer :: w_locham => null()
     type(workarr_precond), pointer :: w_precond => null()
     type(workarr_quartic_convolutions), pointer :: w_quartic => null()
     type(workarr_tensor_prod), pointer :: w_tensp => null()
     integer :: w_tensp_iterm = 0

     type(wvf_mem_cache) :: w_mesh
     type(wvf_mem_cache) :: w_daub

     integer(f_address) :: gpu_context = 0_f_address, gpu_queue = 0_f_address
  end type wvf_manager

  interface wvf_manager_new
     module procedure wvf_manager_new, wvf_manager_llr, wvf_manager_nlr
  end interface wvf_manager_new

  interface wvf_manager_release
     module procedure release_all, release_buffer
  end interface wvf_manager_release

  ! Public API
  public :: wvf_manager
  public :: wvf_manager_new, wvf_deallocate_manager
  public :: wvf_manager_attach_gpu
  public :: wvf_manager_release

  ! Used inside liborbs
  public :: wvf_mem_buffer, mem_buffer_pin
  public :: work_array_daub, work_array_mesh
  public :: work_array_precond
  public :: work_array_quartic
  public :: work_array_locham
  public :: work_array_sumrho
  public :: work_array_tensor_prod
  public :: next_work_array_tensor_prod

contains
  
  subroutine mem_buffer_free(buf)
    use dynamic_memory
    implicit none
    type(wvf_mem_buffer), intent(inout) :: buf

    integer :: ispinor

    if (associated(buf%mem)) call f_free_ptr(buf%mem)
    if (associated(buf%gpu)) then
       do ispinor = 1, size(buf%gpu, 2)
          if (buf%gpu(1, ispinor) /= 0_f_address) call ocl_release_mem_object(buf%gpu(1, ispinor))
          if (buf%gpu(2, ispinor) /= 0_f_address) call ocl_release_mem_object(buf%gpu(2, ispinor))
       end do
       call f_free_ptr(buf%gpu)
    end if
  end subroutine mem_buffer_free
  
  subroutine mem_buffer_pin(buf, context, queue, lr)
    use locregs
    use liborbs_errors
    use dynamic_memory
    implicit none
    type(wvf_mem_buffer), intent(inout) :: buf
    integer(f_address), intent(in) :: context, queue
    type(locreg_descriptors), intent(in) :: lr

    integer :: ispinor

    if (f_err_raise(context == 0_f_address .or. &
         queue == 0_f_address, "no GPU context", &
         err_id = LIBORBS_OPERATION_ERROR())) return

    buf%gpu = f_malloc_ptr((/ 2, size(buf%mem, 2) /), id = "buf%gpu")
    do ispinor = 1, size(buf%mem, 2)
       call ocl_pin_read_buffer(context, queue, lr%wfd%nvctr_c*8, &
            buf%mem(1, ispinor), buf%gpu(1, ispinor))
       if (lr%wfd%nvctr_f > 0) &
            call ocl_pin_read_buffer(context, queue, 7*lr%wfd%nvctr_f*8, &
            buf%mem(1 + lr%wfd%nvctr_c, ispinor), buf%gpu(2, ispinor))
    end do
  end subroutine mem_buffer_pin

  function wvf_manager_new(nspinor) result(manager)
    implicit none
    integer, intent(in), optional :: nspinor

    type(wvf_manager) :: manager

    if (present(nspinor)) manager%nspinor = nspinor
  end function wvf_manager_new

  function wvf_manager_llr(llr, nspinor, ncplx) result(manager)
    use locregs
    use liborbs_workarrays
    use at_domain
    implicit none
    type(locreg_descriptors), dimension(:), intent(in) :: llr
    integer, intent(in) :: nspinor
    integer, intent(in), optional :: ncplx

    type(wvf_manager) :: manager
    integer :: ilr, ncplx_
    logical :: identical

    manager%nspinor = nspinor
    ncplx_ = 1
    if (present(ncplx)) ncplx_ = ncplx
    identical = .true.
    do ilr = 1, size(llr)
       manager%max_daub = max(manager%max_daub, array_dim(llr(ilr)))
       manager%max_mesh = max(manager%max_mesh, llr(ilr)%mesh%ndim)
       if (any(domain_periodic_dims(llr(ilr)%mesh%dom) .neqv. &
            domain_periodic_dims(llr(1)%mesh%dom))) identical = .false.
    end do
    if (identical) then
       allocate(manager%w_locham)
       call initialize_work_arrays_locham(size(llr), llr, manager%w_locham)
       allocate(manager%w_sumrho)
       call initialize_work_arrays_sumrho(size(llr), llr, manager%w_sumrho)
       allocate(manager%w_precond)
       call initialize_work_arrays_precond(llr, ncplx_, manager%w_precond)
       allocate(manager%w_quartic)
       call initialize_work_arrays_quartic(llr, manager%w_quartic)
    end if
    allocate(manager%w_tensp)
    call initialize_work_arrays_tensor_prod(llr, manager%w_tensp)
  end function wvf_manager_llr

  function wvf_manager_nlr(nlr, llr, nspinor, ncplx) result(manager)
    use locregs
    use liborbs_workarrays
    implicit none
    integer, intent(in) :: nlr
    type(locreg_descriptors), dimension(1:nlr), intent(in) :: llr
    integer, intent(in) :: nspinor
    integer, intent(in), optional :: ncplx

    type(wvf_manager) :: manager

    manager = wvf_manager_llr(llr, nspinor, ncplx)
  end function wvf_manager_nlr

  subroutine wvf_manager_attach_gpu(manager, context, queue)
    implicit none
    type(wvf_manager), intent(inout) :: manager
    integer(f_address), intent(in) :: context
    integer(f_address), intent(in), optional :: queue

    manager%gpu_context = context
    if (present(queue)) manager%gpu_queue = queue
  end subroutine wvf_manager_attach_gpu

  subroutine deallocate_cache(cache)
    use dynamic_memory
    implicit none
    type(wvf_mem_cache), intent(inout) :: cache
    
    call mem_buffer_free(cache%w_1)
    call mem_buffer_free(cache%w_2)
    call mem_buffer_free(cache%w_3)
    call mem_buffer_free(cache%w_4)
    call mem_buffer_free(cache%w_5)
    cache%i_buffer = 0
  end subroutine deallocate_cache

  subroutine wvf_deallocate_manager(manager)
    use liborbs_workarrays
    implicit none
    type(wvf_manager), intent(inout) :: manager

    if (associated(manager%w_sumrho)) then
       call deallocate_work_arrays_sumrho(manager%w_sumrho)
       deallocate(manager%w_sumrho)
       nullify(manager%w_sumrho)
    end if
    if (associated(manager%w_locham)) then
       call deallocate_work_arrays_locham(manager%w_locham)
       deallocate(manager%w_locham)
       nullify(manager%w_locham)
    end if
    if (associated(manager%w_precond)) then
       call deallocate_work_arrays_precond(manager%w_precond)
       deallocate(manager%w_precond)
       nullify(manager%w_precond)
    end if
    if (associated(manager%w_quartic)) then
       call deallocate_work_arrays_quartic(manager%w_quartic)
       deallocate(manager%w_quartic)
       nullify(manager%w_quartic)
    end if
    if (associated(manager%w_tensp)) then
       call deallocate_work_arrays_tensor_prod(manager%w_tensp)
       deallocate(manager%w_tensp)
       nullify(manager%w_tensp)
    end if
    call deallocate_cache(manager%w_mesh)
    call deallocate_cache(manager%w_daub)
  end subroutine wvf_deallocate_manager

  subroutine release_all(manager)
    implicit none
    type(wvf_manager), intent(inout) :: manager

    manager%w_mesh%i_buffer = 0
    manager%w_daub%i_buffer = 0
  end subroutine release_all

  subroutine release_buffer(cache, buffer)
    use liborbs_errors
    implicit none
    type(wvf_mem_cache), intent(inout) :: cache
    type(wvf_mem_buffer), intent(inout) :: buffer

    logical :: ok
    
    ok = .false.
    select case (cache%i_buffer)
    case (0)
       ok = .false.
    case (1)
       ok = associated(buffer%mem, target = cache%w_1%mem)
    case (2)
       ok = associated(buffer%mem, target = cache%w_2%mem)
    case (3)
       ok = associated(buffer%mem, target = cache%w_3%mem)
    case (4)
       ok = associated(buffer%mem, target = cache%w_4%mem)
    case (5)
       ok = associated(buffer%mem, target = cache%w_5%mem)
    end select

    if (f_err_raise(.not. ok, "cache not associated", &
         err_id = LIBORBS_LOCREG_ERROR())) return

    buffer = wvf_mem_buffer()
    cache%i_buffer = cache%i_buffer - 1
  end subroutine release_buffer

  function work_array_locham(manager, lr) result(w)
    use locregs
    use liborbs_workarrays
    implicit none
    type(wvf_manager), intent(inout) :: manager
    type(locreg_descriptors), intent(in) :: lr

    type(workarr_locham), pointer :: w

    if (.not. associated(manager%w_locham)) then
       allocate(manager%w_locham)
       call initialize_work_arrays_locham(lr, manager%nspinor, manager%w_locham)
    else
       call reset_work_arrays_locham(manager%w_locham, lr, manager%nspinor)
    end if
    w => manager%w_locham
  end function work_array_locham

  function work_array_sumrho(manager, lr) result(w)
    use locregs
    use liborbs_workarrays
    implicit none
    type(wvf_manager), intent(inout) :: manager
    type(locreg_descriptors), intent(in) :: lr

    type(workarr_sumrho), pointer :: w

    if (.not. associated(manager%w_sumrho)) then
       allocate(manager%w_sumrho)
       call initialize_work_arrays_sumrho(lr, manager%w_sumrho)
    else
       call reset_work_arrays_sumrho(manager%w_sumrho, lr)
    end if
    w => manager%w_sumrho
  end function work_array_sumrho

  function work_array_precond(manager, lr, ncplx) result(w)
    use locregs
    use liborbs_workarrays
    implicit none
    type(wvf_manager), intent(inout) :: manager
    type(locreg_descriptors), intent(in) :: lr
    integer, intent(in) :: ncplx

    type(workarr_precond), pointer :: w

    if (.not. associated(manager%w_precond)) then
       allocate(manager%w_precond)
       call initialize_work_arrays_precond(lr, ncplx, manager%w_precond)
    else
       call reset_work_arrays_precond(manager%w_precond, lr, ncplx)
    end if
    w => manager%w_precond
  end function work_array_precond

  function work_array_quartic(manager, lr, with_confpot) result(w)
    use locregs
    use liborbs_workarrays
    implicit none
    type(wvf_manager), intent(inout) :: manager
    type(locreg_descriptors), intent(in) :: lr
    logical, intent(in) :: with_confpot

    type(workarr_quartic_convolutions), pointer :: w

    if (.not. associated(manager%w_quartic)) then
       allocate(manager%w_quartic)
       call initialize_work_arrays_quartic(lr, with_confpot, manager%w_quartic)
    else
       call reset_work_arrays_quartic(manager%w_quartic, lr, with_confpot)
    end if
    w => manager%w_quartic
  end function work_array_quartic

  function work_array_tensor_prod(manager, lr, ncplx, maxkbsize, nterms) result(w)
    use locregs
    use liborbs_workarrays
    implicit none
    type(wvf_manager), intent(inout) :: manager
    type(locreg_descriptors), intent(in) :: lr
    integer, intent(in) :: ncplx
    integer, intent(in), optional :: maxkbsize, nterms

    type(workarr_tensor_prod), pointer :: w

    if (manager%w_tensp_iterm > 0) then
       w => manager%w_tensp
       return
    end if

    if (.not. associated(manager%w_tensp)) then
       allocate(manager%w_tensp)
       call initialize_work_arrays_tensor_prod(lr, manager%nspinor, ncplx, manager%w_tensp, &
            maxkbsize, nterms)
    else
       call reset_work_arrays_tensor_prod(manager%w_tensp, lr, manager%nspinor, ncplx, &
            maxkbsize, nterms)
    end if
    w => manager%w_tensp
  end function work_array_tensor_prod

  subroutine next_work_array_tensor_prod(manager, isfull)
    implicit none
    type(wvf_manager), intent(inout) :: manager
    logical, intent(out) :: isfull

    manager%w_tensp_iterm = manager%w_tensp_iterm + 1
    isfull = manager%w_tensp_iterm > manager%w_tensp%nterms
    if (isfull) manager%w_tensp_iterm = 1
  end subroutine next_work_array_tensor_prod

  function cache_add(cache, dims) result(w)
    use dynamic_memory
    use liborbs_errors
    implicit none
    type(wvf_mem_cache), intent(inout) :: cache
    integer(f_long), dimension(2), intent(in) :: dims
    real(wp), dimension(:,:), pointer :: w

    cache%i_buffer = cache%i_buffer + 1
    if (f_err_raise(cache%i_buffer > 5, "too many cache work arrays", &
         err_id = LIBORBS_OPERATION_ERROR())) return

    select case(cache%i_buffer)
    case (1)
       if (.not. associated(cache%w_1%mem)) &
            cache%w_1%mem = f_malloc_ptr(dims, id = "cache%w_1")
       w => cache%w_1%mem
    case (2)
       if (.not. associated(cache%w_2%mem)) &
            cache%w_2%mem = f_malloc_ptr(dims, id = "cache%w_2")
       w => cache%w_2%mem
    case (3)
       if (.not. associated(cache%w_3%mem)) &
            cache%w_3%mem = f_malloc_ptr(dims, id = "cache%w_3")
       w => cache%w_3%mem
    case (4)
       if (.not. associated(cache%w_4%mem)) &
            cache%w_4%mem = f_malloc_ptr(dims, id = "cache%w_4")
       w => cache%w_4%mem
    case (5)
       if (.not. associated(cache%w_5%mem)) &
            cache%w_5%mem = f_malloc_ptr(dims, id = "cache%w_5")
       w => cache%w_5%mem
    end select
  end function cache_add

  function work_array_mesh(manager, lr) result(w)
    use locregs
    use liborbs_errors
    implicit none
    type(wvf_manager), intent(inout) :: manager
    type(locreg_descriptors), intent(in) :: lr

    real(wp), dimension(:,:), pointer :: w
    integer(f_long), dimension(2) :: dims

    nullify(w)

    if (manager%max_mesh > 0) then
       if (f_err_raise(lr%mesh%ndim > manager%max_mesh, "too small mesh for lr", &
            err_id = LIBORBS_LOCREG_ERROR())) return
    else if (associated(manager%w_mesh%w_1%mem)) then
       if (size(manager%w_mesh%w_1%mem, 1) < lr%mesh%ndim) &
            call deallocate_cache(manager%w_mesh)
    end if

    dims = (/ max(manager%max_mesh, lr%mesh%ndim), int(manager%nspinor, f_long) /)
    w => cache_add(manager%w_mesh, dims)
  end function work_array_mesh

  function work_array_daub(manager, lr) result(w)
    use liborbs_errors
    use locregs
    implicit none
    type(wvf_manager), intent(inout) :: manager
    type(locreg_descriptors), intent(in) :: lr

    real(wp), dimension(:,:), pointer :: w
    integer(f_long), dimension(2) :: dims

    nullify(w)

    if (manager%max_daub > 0) then
       if (f_err_raise(array_dim(lr) > manager%max_daub, "too small daub for lr", &
            err_id = LIBORBS_LOCREG_ERROR())) return
    else if (associated(manager%w_daub%w_1%mem)) then
       if (size(manager%w_daub%w_1%mem, 1) < array_dim(lr)) &
            call deallocate_cache(manager%w_daub)
    end if

    dims = (/ max(manager%max_daub, array_dim(lr)), int(manager%nspinor, f_long) /)
    w => cache_add(manager%w_daub, dims)
  end function work_array_daub

end module liborbs_manager
