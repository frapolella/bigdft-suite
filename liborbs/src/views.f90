module liborbs_views
  use liborbs_precisions
  use f_precisions, only: f_double
  use f_arrays, only: f_scalar
  use locregs, only: locreg_descriptors
  use liborbs_manager
  implicit none
  private

  type wvf_daub_view
     type(wvf_manager), pointer :: manager => null()

     type(f_scalar) :: factor = f_scalar(1._f_double, 0._f_double)
     type(locreg_descriptors), pointer :: lr => null()
     type(wvf_mem_buffer) :: c
  end type wvf_daub_view

  type wvf_mesh_view
     type(wvf_manager), pointer :: manager => null()
     
     type(f_scalar) :: factor = f_scalar(1._f_double, 0._f_double)
     type(locreg_descriptors), pointer :: lr => null()
     type(wvf_mem_buffer) :: c
  end type wvf_mesh_view

  interface wvf_view_on_daub_glr
     module procedure view_on_daub_glr, view_on_daub_glr_add
  end interface wvf_view_on_daub_glr

  interface wvf_view_on_daub_llr
     module procedure view_on_daub_llr, view_on_daub_llr_add
  end interface wvf_view_on_daub_llr

  interface wvf_view_to_mesh
     module procedure to_mesh, from_mesh, to_mesh_1d, to_mesh_add
  end interface wvf_view_to_mesh

  interface wvf_view_release
     module procedure release_daub, release_mesh
  end interface wvf_view_release

  interface assignment(=)
     module procedure ass_to_mesh, ass_to_daub
  end interface assignment(=)

  ! Public API
  public :: wvf_daub_view, wvf_mesh_view
  public :: wvf_daub_view_new
  public :: wvf_view_on_daub, wvf_view_on_mesh
  public :: wvf_view_on_daub_glr, wvf_view_on_daub_llr
  public :: wvf_view_to_daub, wvf_view_to_mesh
  public :: wvf_view_release
  public :: assignment(=)

contains

  pure function wvf_daub_view_new() result(view)
    implicit none
    type(wvf_daub_view) :: view
    call nullify_wvf_daub_view(view)
  end function wvf_daub_view_new

  pure subroutine nullify_wvf_daub_view(view)
    implicit none
    type(wvf_daub_view), intent(out) :: view
  end subroutine nullify_wvf_daub_view

  function view_on_daub_glr(manager, glr, lr, psi, gpsi) result(view)
    use locregs
    use locreg_operations
    use f_utils
    implicit none
    type(wvf_manager), intent(inout), target :: manager
    type(locreg_descriptors), intent(in), target :: glr
    type(locreg_descriptors), intent(in) :: lr
    real(wp), dimension(array_dim(lr), manager%nspinor), intent(in) :: psi
    real(wp), dimension(array_dim(glr), manager%nspinor), intent(in), target, optional :: gpsi

    type(wvf_daub_view) :: view

    view = wvf_view_on_daub(manager, glr, gpsi)
    call f_zero(view%c%mem)
    call Lpsi_to_global2(array_dim(lr) * manager%nspinor, &
         array_dim(glr) * manager%nspinor, 1, 1, glr, lr, psi, view%c%mem)
  end function view_on_daub_glr

  function view_on_daub_glr_add(manager, glr, lr, psiadd, gpsiadd) result(view)
    use dynamic_memory
    use locregs
    implicit none
    type(wvf_manager), intent(inout), target :: manager
    type(locreg_descriptors), intent(in), target :: glr
    type(locreg_descriptors), intent(in) :: lr
    real(wp), intent(in) :: psiadd
    real(wp), intent(in), optional :: gpsiadd

    type(wvf_daub_view) :: view
    real(wp), dimension(:), pointer :: psi, gpsi

    psi => f_subptr(psiadd, size = array_dim(lr) * manager%nspinor)
    if (present(gpsiadd)) then
       gpsi => f_subptr(gpsiadd, size = array_dim(glr) * manager%nspinor)
       view = view_on_daub_glr(manager, glr, lr, psi, gpsi)
    else
       view = view_on_daub_glr(manager, glr, lr, psi)
    end if
  end function view_on_daub_glr_add

  function view_on_daub_llr(manager, glr, lr, gpsi, psi) result(view)
    use locregs
    use locreg_operations
    implicit none
    type(wvf_manager), intent(inout), target :: manager
    type(locreg_descriptors), intent(in), target :: lr
    type(locreg_descriptors), intent(in) :: glr
    real(wp), dimension(array_dim(glr), manager%nspinor), intent(in) :: gpsi
    real(wp), dimension(array_dim(lr), manager%nspinor), intent(in), target, optional :: psi

    type(wvf_daub_view) :: view

    view = wvf_view_on_daub(manager, lr, psi)
    call psi_to_locreg2(array_dim(lr) * manager%nspinor, &
         array_dim(glr) * manager%nspinor, lr, glr, gpsi, view%c%mem)
  end function view_on_daub_llr

  function view_on_daub_llr_add(manager, glr, lr, gpsiadd, psiadd) result(view)
    use dynamic_memory
    use locregs
    implicit none
    type(wvf_manager), intent(inout), target :: manager
    type(locreg_descriptors), intent(in), target :: lr
    type(locreg_descriptors), intent(in) :: glr
    real(wp), intent(in) :: gpsiadd
    real(wp), intent(in), optional :: psiadd

    type(wvf_daub_view) :: view
    real(wp), dimension(:), pointer :: psi, gpsi

    gpsi => f_subptr(gpsiadd, size = array_dim(glr) * manager%nspinor)
    if (present(psiadd)) then
       psi => f_subptr(psiadd, size = array_dim(lr) * manager%nspinor)
       view = view_on_daub_llr(manager, glr, lr, gpsi, psi)
    else
       view = view_on_daub_llr(manager, glr, lr, gpsi)
    end if
  end function view_on_daub_llr_add

  function wvf_view_on_daub(manager, lr, psi, psisrc, pin) result(view)
    use locregs
    use dynamic_memory
    implicit none
    type(wvf_manager), intent(inout), target :: manager
    type(locreg_descriptors), intent(in), target :: lr
    real(wp), dimension(array_dim(lr), manager%nspinor), intent(in), target, optional :: psi
    real(wp), dimension(array_dim(lr), manager%nspinor), intent(in), optional :: psisrc
    logical, intent(in), optional :: pin

    type(wvf_daub_view) :: view

    view%manager => manager
    view%lr => lr
    if (present(psi)) then
       view%c%mem => psi
    else
       view%c%mem => work_array_daub(manager, lr)
       if (present(pin)) then
          if (pin) call mem_buffer_pin(view%c, manager%gpu_context, manager%gpu_queue, lr)
       end if
    end if
    if (present(psisrc)) call f_memcpy(src = psisrc, dest = view%c%mem)
  end function wvf_view_on_daub

  function wvf_view_to_daub(view, psi) result(out)
    use locregs
    use f_utils
    use liborbs_workarrays
    implicit none
    type(wvf_mesh_view), intent(inout) :: view
    real(wp), dimension(array_dim(view%lr), view%manager%nspinor), intent(inout), optional :: psi

    type(wvf_daub_view) :: out
    integer :: ispinor

    out = wvf_view_on_daub(view%manager, view%lr, psi)
    if (.not. present(psi)) call f_zero(out%c%mem)
    call ensure_locreg_bounds(view%lr)
    do ispinor = 1, view%manager%nspinor
       call isf_to_daub(view%lr, work_array_sumrho(view%manager, view%lr), &
            view%c%mem(1, ispinor), out%c%mem(1, ispinor))
    end do
  end function wvf_view_to_daub

  function wvf_view_on_mesh(manager, lr, psir) result(view)
    implicit none
    type(wvf_manager), intent(inout), target :: manager
    type(locreg_descriptors), intent(in), target :: lr
    real(wp), dimension(lr%mesh%ndim, manager%nspinor), intent(in), target, optional :: psir

    type(wvf_mesh_view) :: view

    view%manager => manager
    view%lr => lr
    if (present(psir)) then
       view%c%mem => psir
    else
       view%c%mem => work_array_mesh(manager, lr)
    end if
  end function wvf_view_on_mesh

  function to_mesh(view, psir, store) result(out)
    use locregs
    use locreg_operations
    use f_utils
    use at_domain
    use liborbs_workarrays
    implicit none
    type(wvf_daub_view), intent(in) :: view
    real(wp), dimension(view%lr%mesh%ndim, view%manager%nspinor), intent(out), optional :: psir
    logical, intent(in), optional :: store

    type(wvf_mesh_view) :: out
    logical :: store_
    integer :: ispinor
    type(workarr_locham), pointer :: w_locham

    store_ = .false.
    if (present(store)) store_ = store

    out = wvf_view_on_mesh(view%manager, view%lr, psir)
    out%factor = view%factor

    if (.not. present(psir) .and. .not. store_ .and. &
         domain_geocode(view%lr%mesh%dom) == 'F') call f_zero(out%c%mem)

    call ensure_locreg_bounds(view%lr)
    if (store_) then
       w_locham => work_array_locham(view%manager, view%lr)
       call daub_to_isf_locham(view%manager%nspinor, view%lr, &
            w_locham, view%c%mem, out%c%mem)
    else
       do ispinor = 1, view%manager%nspinor
          call daub_to_isf(view%lr, work_array_sumrho(view%manager, view%lr), &
               view%c%mem(1, ispinor), out%c%mem(1, ispinor))
       end do
    end if
  end function to_mesh

  function to_mesh_1d(view, psir, store) result(out)
    use liborbs_errors
    implicit none
    type(wvf_daub_view), intent(in) :: view
    real(wp), dimension(view%lr%mesh%ndim), intent(out) :: psir
    logical, intent(in), optional :: store

    type(wvf_mesh_view) :: out

    if (f_err_raise(view%manager%nspinor /= 1, &
         "nspinor is greater than 1", err_id = LIBORBS_OPERATION_ERROR())) return
    out = to_mesh(view, psir, store)
  end function to_mesh_1d

  function to_mesh_add(view, psiradd, store) result(out)
    use dynamic_memory
    implicit none
    type(wvf_daub_view), intent(in) :: view
    real(wp), intent(inout) :: psiradd
    logical, intent(in), optional :: store

    type(wvf_mesh_view) :: out
    real(wp), dimension(:), pointer :: psir

    psir => f_subptr(psiradd, size = view%lr%mesh%ndim * view%manager%nspinor)
    out = to_mesh(view, psir, store)
  end function to_mesh_add

  function from_mesh(view, psir) result(out)
    use dynamic_memory
    use locreg_operations
    implicit none
    type(wvf_mesh_view), intent(in) :: view
    real(wp), dimension(view%lr%mesh%ndim, view%manager%nspinor), intent(out), optional :: psir

    type(wvf_mesh_view) :: out

    out = wvf_view_on_mesh(view%manager, view%lr, psir)
    out%factor = view%factor

    call f_memcpy(src = view%c%mem, dest = out%c%mem)
  end function from_mesh

  subroutine ass_to_mesh(mesh, daub)
    implicit none
    type(wvf_mesh_view), intent(out) :: mesh
    type(wvf_daub_view), intent(in) :: daub

    mesh = wvf_view_to_mesh(daub)
  end subroutine ass_to_mesh

  subroutine ass_to_daub(daub, mesh)
    implicit none
    type(wvf_daub_view), intent(out) :: daub
    type(wvf_mesh_view), intent(in) :: mesh


    type(wvf_mesh_view) :: tmp

    tmp = wvf_view_to_mesh(mesh)
    daub = wvf_view_to_daub(tmp)
  end subroutine ass_to_daub

  subroutine release_daub(view)
    implicit none
    type(wvf_daub_view), intent(inout) :: view

    call wvf_manager_release(view%manager%w_daub, view%c)
  end subroutine release_daub

  subroutine release_mesh(view)
    implicit none
    type(wvf_mesh_view), intent(inout) :: view

    call wvf_manager_release(view%manager%w_mesh, view%c)
  end subroutine release_mesh

end module liborbs_views
