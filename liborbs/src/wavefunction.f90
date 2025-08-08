module liborbs_functions
  use liborbs_precisions
  use liborbs_manager
  use liborbs_views
  use liborbs_operators
  implicit none
  private

  ! Inherited from manager
  public :: wvf_mem_buffer
  public :: wvf_manager
  public :: wvf_manager_new, wvf_deallocate_manager
  public :: wvf_manager_attach_gpu
  public :: wvf_manager_release

  ! Inherited from views
  public :: wvf_daub_view, wvf_mesh_view
  public :: wvf_daub_view_new
  public :: assignment(=)
  public :: wvf_view_on_daub, wvf_view_on_mesh
  public :: wvf_view_on_daub_glr, wvf_view_on_daub_llr
  public :: wvf_view_to_daub, wvf_view_to_mesh
  public :: wvf_view_release

  ! Inherited from operators
  public :: wvf_potential_operator, wvf_potential_inplace
  public :: wvf_kinetic_operator, wvf_kinetic_operator_dir
  public :: confpot_data
  public :: wvf_scal_proj
  public :: wvf_non_local_inplace

  interface wvf_accumulate_gaussian
     module procedure daub_accumulate_gaussian, mesh_accumulate_gaussian
  end interface wvf_accumulate_gaussian

  interface wvf_add
     module procedure mesh_add, daub_add
  end interface wvf_add

  interface wvf_nrm
     module procedure daub_nrm, mesh_nrm
  end interface wvf_nrm

  interface wvf_normalize
     module procedure daub_normalize, mesh_normalize
  end interface wvf_normalize

  public :: wvf_precondition, wvf_precondition_ocl
  public :: wvf_add_noise
  public :: wvf_nrm, wvf_normalize
  public :: wvf_add
  public :: wvf_accumulate_gaussian, wvf_finish_accumulate_gaussians
  public :: operator(*), operator(-), operator(.dot.)

  interface operator(*)
     module procedure alpha_mesh, alpha_daub, scalar_mesh, scalar_daub
  end interface operator(*)

  interface operator(-)
     module procedure minus_mesh, minus_daub
  end interface operator(-)

  interface operator(.dot.)
     module procedure dot_daub
  end interface operator(.dot.)

contains

  subroutine lr_accumulate_(lr,ncplx,nterm,wx,wy,wz,ncplx_psi,psi)
    use liborbs_precisions
    use locregs
    implicit none
    integer, intent(in) :: ncplx,nterm,ncplx_psi
    type(locreg_descriptors), intent(in) :: lr
    real(wp), dimension(ncplx,lr%mesh_coarse%ndims(1),2,nterm), intent(in) :: wx
    real(wp), dimension(ncplx,lr%mesh_coarse%ndims(2),2,nterm), intent(in) :: wy
    real(wp), dimension(ncplx,lr%mesh_coarse%ndims(3),2,nterm), intent(in) :: wz
    real(wp), dimension(array_dim(lr)*ncplx_psi), intent(inout) :: psi

    call lr_accumulate(lr, ncplx, nterm, wx, wy, wz, ncplx_psi, psi)
  end subroutine lr_accumulate_

  subroutine release_work_array_tensor_prod(manager, view)
    use liborbs_workarrays
    use liborbs_precisions
    use dynamic_memory
    use locregs
    implicit none
    type(wvf_manager), intent(inout) :: manager
    type(wvf_daub_view), intent(inout) :: view

    integer :: ispinor, ncplx_k, nterm
    real(wp), dimension(:), pointer :: fullpsi, projx

    if (manager%w_tensp_iterm > 1) then
       nterm = manager%w_tensp_iterm - 1
    else
       nterm = manager%w_tensp%nterms
    end if

    ncplx_k = min(2, manager%nspinor)
    do ispinor = 1, manager%nspinor, ncplx_k
       fullpsi => f_subptr(view%c%mem(1, ispinor), &
            size = ncplx_k * array_dim(view%lr))
       projx => f_subptr(manager%w_tensp%wprojx(1, (ispinor - 1) / ncplx_k + 1), &
            size = 2 * manager%w_tensp%ncplx * view%lr%mesh_coarse%ndims(1) * nterm)
       call lr_accumulate_(view%lr, manager%w_tensp%ncplx, nterm, &
            projx, manager%w_tensp%wprojy, manager%w_tensp%wprojz, ncplx_k, fullpsi)
    end do

    manager%w_tensp_iterm = 0
  end subroutine release_work_array_tensor_prod

  subroutine mesh_add(mesh, right, ncplx)
    use f_precisions, only: f_double
    use wrapper_linalg, only: axpy
    use liborbs_errors
    use f_arrays
    use f_precisions, only: f_long
    implicit none
    type(wvf_mesh_view), intent(inout) :: mesh
    type(wvf_mesh_view), intent(in) :: right
    integer, intent(in), optional :: ncplx

    integer :: ncplx_, i
    type(f_scalar) :: a

    ncplx_ = 1
    if (present(ncplx)) ncplx_ = ncplx

    if (f_err_raise(mesh%lr%mesh%ndim /= right%lr%mesh%ndim, &
         "incompatible lr in addition", err_id = LIBORBS_LOCREG_ERROR())) return
    if (f_err_raise(mesh%lr%mesh%ndim > 2_f_long ** 31, &
         "AXPY overflow", err_id = LIBORBS_OPERATION_ERROR())) return
    if (f_err_raise(ncplx_ > mesh%manager%nspinor, &
         "complex functions with incompatible nspinor", err_id = LIBORBS_OPERATION_ERROR())) return
    if (f_err_raise(ncplx_ == 1 .and. imag(right%factor) /= 0._f_double, &
         "real functions with complex factor", err_id = LIBORBS_OPERATION_ERROR())) return

    if (ncplx_ == 1) then
       call axpy(int(mesh%lr%mesh%ndim * mesh%manager%nspinor), &
            real(right%factor) / real(mesh%factor), &
            right%c%mem(1,1), 1, mesh%c%mem(1,1), 1)
    else
       a = right%factor / mesh%factor
       do i = 1, mesh%manager%nspinor, ncplx_
          call axpy(int(mesh%lr%mesh%ndim), real(a), &
               right%c%mem(1,i), 1, mesh%c%mem(1,i), 1)
          call axpy(int(mesh%lr%mesh%ndim), -imag(a), &
               right%c%mem(1,i+1), 1, mesh%c%mem(1,i), 1)

          call axpy(int(mesh%lr%mesh%ndim), real(a), &
               right%c%mem(1,i+1), 1, mesh%c%mem(1,i+1), 1)
          call axpy(int(mesh%lr%mesh%ndim), imag(a), &
               right%c%mem(1,i), 1, mesh%c%mem(1,i+1), 1)
       end do
    end if
  end subroutine mesh_add

  subroutine daub_add(daub, right, ncplx)
    use f_precisions, only: f_double
    use wrapper_linalg, only: axpy
    use liborbs_errors
    use locregs
    use f_arrays
    use f_precisions, only: f_long
    implicit none
    type(wvf_daub_view), intent(inout) :: daub
    type(wvf_daub_view), intent(in) :: right
    integer, intent(in), optional :: ncplx

    integer :: ncplx_, i
    type(f_scalar) :: a

    ncplx_ = 1
    if (present(ncplx)) ncplx_ = ncplx

    if (f_err_raise(array_dim(daub%lr) /= array_dim(right%lr), &
         "incompatible lr in addition", err_id = LIBORBS_LOCREG_ERROR())) return
    if (f_err_raise(array_dim(daub%lr) > 2_f_long ** 31, &
         "AXPY overflow", err_id = LIBORBS_OPERATION_ERROR())) return

    if (f_err_raise(ncplx_ > daub%manager%nspinor, &
         "complex functions with incompatible nspinor", err_id = LIBORBS_OPERATION_ERROR())) return
    if (f_err_raise(ncplx_ == 1 .and. imag(right%factor) /= 0._f_double, &
         "real functions with complex factor", err_id = LIBORBS_OPERATION_ERROR())) return

    if (ncplx_ == 1) then
       call axpy(int(array_dim(daub%lr) * daub%manager%nspinor), &
            real(right%factor) / real(daub%factor), &
            right%c%mem(1,1), 1, daub%c%mem(1,1), 1)
    else
       a = right%factor / daub%factor
       do i = 1, daub%manager%nspinor, ncplx_
          call axpy(int(array_dim(daub%lr)), real(a), &
               right%c%mem(1,i), 1, daub%c%mem(1,i), 1)
          call axpy(int(array_dim(daub%lr)), -imag(a), &
               right%c%mem(1,i+1), 1, daub%c%mem(1,i), 1)

          call axpy(int(array_dim(daub%lr)), real(a), &
               right%c%mem(1,i+1), 1, daub%c%mem(1,i+1), 1)
          call axpy(int(array_dim(daub%lr)), imag(a), &
               right%c%mem(1,i), 1, daub%c%mem(1,i+1), 1)
       end do
    end if
  end subroutine daub_add

  function alpha_mesh(alpha, mesh) result(out)
    use f_arrays
    implicit none
    type(wvf_mesh_view), intent(in) :: mesh
    real(wp), intent(in) :: alpha

    type(wvf_mesh_view) :: out

    out = mesh
    out%factor = out%factor * alpha
  end function alpha_mesh

  function scalar_mesh(alpha, mesh) result(out)
    use f_arrays
    implicit none
    type(wvf_mesh_view), intent(in) :: mesh
    type(f_scalar), intent(in) :: alpha

    type(wvf_mesh_view) :: out

    out = mesh
    out%factor = out%factor * alpha
  end function scalar_mesh

  function alpha_daub(alpha, daub) result(out)
    use f_arrays
    implicit none
    type(wvf_daub_view), intent(in) :: daub
    real(wp), intent(in) :: alpha

    type(wvf_daub_view) :: out

    out = daub
    out%factor = out%factor * alpha
  end function alpha_daub

  function scalar_daub(alpha, daub) result(out)
    use f_arrays
    implicit none
    type(wvf_daub_view), intent(in) :: daub
    type(f_scalar), intent(in) :: alpha

    type(wvf_daub_view) :: out

    out = daub
    out%factor = out%factor * alpha
  end function scalar_daub

  function minus_mesh(mesh) result(out)
    use f_arrays
    implicit none
    type(wvf_mesh_view), intent(in) :: mesh

    type(wvf_mesh_view) :: out

    out = mesh
    out%factor = -out%factor
  end function minus_mesh

  function minus_daub(daub) result(out)
    use f_arrays
    implicit none
    type(wvf_daub_view), intent(in) :: daub

    type(wvf_daub_view) :: out

    out = daub
    out%factor = -out%factor
  end function minus_daub

  subroutine wvf_precondition(view, ncong, eval, eval_zero, scpr2, kpt, ncplx, confdata)
    use liborbs_precisions
    use liborbs_potentials
    use at_domain, only: domain_geocode
    use locregs
    use dynamic_memory
    use liborbs_workarrays
    implicit none
    type(wvf_daub_view), intent(inout) :: view
    integer, intent(in) :: ncong
    real(gp), intent(in) :: eval, eval_zero
    real(wp), intent(out) :: scpr2
    real(gp), dimension(3), intent(in), optional :: kpt
    integer, intent(in), optional :: ncplx
    type(confpot_data), intent(in), optional :: confdata

    type(confpot_data) :: confdata_
    real(gp), dimension(3) :: kpt_
    integer :: ncplx_, inds
    real(wp) :: scpr
    type(workarr_precond), pointer :: w
    type(workarr_quartic_convolutions), pointer :: q
    type(workarr_quartic_convolutions), target :: q_fake
    real(wp), dimension(:), pointer :: sub_psi

    if (present(confdata)) then
       confdata_ = confdata
    else
       call nullify_confpot_data(confdata_)
    end if

    if (present(kpt)) then
       kpt_ = kpt
    else
       kpt_ = 0._gp
    end if

    if (present(ncplx)) then
       ncplx_ = ncplx
    else
       ncplx_ = 1
    end if

    w => work_array_precond(view%manager, view%lr, ncplx_)
    q => q_fake
    if (present(confdata)) then
       if (confdata%prefac > 0.0_gp .or. confdata%potorder > 0) &
            q => work_array_quartic(view%manager, view%lr, .true.)
    end if

    if (domain_geocode(view%lr%mesh%dom) == 'F') call ensure_locreg_bounds(view%lr)

    scpr2 = 0._wp
    do inds = 1, view%manager%nspinor, ncplx_
       sub_psi => f_subptr(view%c%mem(1,inds), size = ncplx_ * array_dim(view%lr))
       call precondition_ket(ncong, confdata_, ncplx_, kpt_, &
            view%lr, eval, eval_zero, sub_psi, scpr, w, q)
       scpr2 = scpr2 + scpr ** 2
    end do
  end subroutine wvf_precondition

  subroutine wvf_precondition_ocl(view, ncong, eval, eval_zero, scpr2, &
       ekin, b, ocl_sumrho, ocl_precond, p_addr, h_addr, offset, kpt, ncplx)
    use liborbs_precisions
    use locregs
    use locreg_operations
    use dynamic_memory
    use wrapper_linalg
    use liborbs_workarrays
    implicit none
    type(wvf_daub_view), intent(inout) :: view
    integer, intent(in) :: ncong, offset
    real(gp), intent(in) :: eval, eval_zero
    real(wp), intent(out) :: scpr2
    real(gp), dimension(view%manager%nspinor), intent(out) :: ekin
    type(wvf_daub_view), intent(inout) :: b
    type(workarrays_ocl_sumrho), dimension(2), intent(inout) :: ocl_sumrho
    type(workarrays_ocl_precond), dimension(2), intent(inout) :: ocl_precond
    integer(f_address), intent(in) :: h_addr
    integer(f_address), dimension(2, view%manager%nspinor), intent(in) :: p_addr
    real(gp), dimension(3), intent(in), optional :: kpt
    integer, intent(in), optional :: ncplx

    real(gp), dimension(3) :: kpt_
    integer :: ncplx_, inds
    real(gp) :: cprecr
    type(workarr_precond), pointer :: w
    real(wp), dimension(:), pointer :: sub_psi

    if (present(kpt)) then
       kpt_ = kpt
    else
       kpt_ = 0._gp
    end if

    if (present(ncplx)) then
       ncplx_ = ncplx
    else
       ncplx_ = 1
    end if

    w => work_array_precond(view%manager, view%lr, ncplx_)

    scpr2 = 0._wp
    do inds = 1, view%manager%nspinor, ncplx_
       sub_psi => f_subptr(view%c%mem(1,inds), size = ncplx_ * array_dim(view%lr))

       scpr2 = scpr2 + nrm2(ncplx_ * array_dim(view%lr), sub_psi(1), 1) ** 2

       call cprecr_from_eval(view%lr%mesh_coarse, eval_zero, eval, cprecr)
       call precondition_residue_ocl(view%lr, view%manager%gpu_queue, kpt_, &
            sub_psi, ncplx_, ncong, cprecr, ekin(inds), w, b%c%mem, &
            ocl_sumrho, ocl_precond, p_addr, h_addr, offset)
    end do
  end subroutine wvf_precondition_ocl

  subroutine wvf_add_noise(view, factor, id)
    use liborbs_precisions
    use numerics, only: twopi
    use locregs
    use dynamic_memory
    implicit none
    type(wvf_daub_view), intent(inout) :: view
    real(wp), intent(in), optional :: factor
    integer, intent(in), optional :: id
    !local variables
    real(wp), dimension(:,:,:,:), allocatable :: ww
    integer :: i,j
    real(wp) :: rfreq,scal,scal2
    real(wp), dimension(:), pointer :: sub_psi

    j = 1
    if (present(id)) j = id

    !pseudo-random frequency (from 0 to 10*2pi)
    rfreq = 10.0_wp*twopi
    if (present(factor)) rfreq = rfreq * factor
    scal = 0.5_wp ** (1._wp / 3._wp)
    scal2 = 0.15_wp ** (1._wp / 3._wp)
    ww = f_malloc((/ 1, maxval(view%lr%mesh_coarse%ndims), 2, 1 /), id = 'ww')
    do i = 1, size(ww, 2), 1
       ww(1,i,1,1) = scal * sin(rfreq*(i+real(j,wp)))
       ww(1,i,2,1) = scal2 * sin(rfreq*(i+real(j,wp)))
    end do
    do i = 1, view%manager%nspinor
       sub_psi => f_subptr(view%c%mem(1, i), size = array_dim(view%lr))
       call lr_accumulate(view%lr, 1, 1, ww, ww, ww, 1, sub_psi)
    end do
    call f_free(ww)
  end subroutine wvf_add_noise

  function daub_nrm(view) result(wnrm)
    use liborbs_precisions
    use locregs
    use wrapper_linalg
    use f_arrays
    implicit none
    type(wvf_daub_view), intent(in) :: view
    real(wp) :: wnrm

    wnrm = abs(view%factor) * nrm2(array_dim(view%lr) * view%manager%nspinor, view%c%mem(1,1), 1)
  end function daub_nrm

  function mesh_nrm(view) result(wnrm)
    use liborbs_precisions
    use locregs
    use liborbs_errors
    use wrapper_linalg
    use f_arrays
    implicit none
    type(wvf_mesh_view), intent(in) :: view
    real(wp) :: wnrm

    wnrm = 0._wp
    if (f_err_raise(view%lr%mesh%ndim > 2_f_long ** 31, &
         "NRM2 overflow", err_id = LIBORBS_OPERATION_ERROR())) return
    wnrm = abs(view%factor) * nrm2(int(view%lr%mesh%ndim) * view%manager%nspinor, view%c%mem(1,1), 1)
  end function mesh_nrm

  subroutine daub_normalize(view, oldnrm)
    use liborbs_precisions
    use locregs
    use wrapper_linalg
    implicit none
    type(wvf_daub_view), intent(inout) :: view
    real(wp), intent(out), optional :: oldnrm

    real(wp) :: nrm

    nrm = daub_nrm(view)
    call vscal(array_dim(view%lr) * view%manager%nspinor, 1.0_wp / nrm, view%c%mem(1,1), 1)
    if (present(oldnrm)) oldnrm = nrm
  end subroutine daub_normalize

  subroutine mesh_normalize(view, oldnrm)
    use liborbs_precisions
    use liborbs_errors
    use locregs
    use wrapper_linalg
    implicit none
    type(wvf_mesh_view), intent(inout) :: view
    real(wp), intent(out), optional :: oldnrm

    real(wp) :: nrm

    nrm = mesh_nrm(view)
    if (f_err_raise(view%lr%mesh%ndim > 2_f_long ** 31, &
         "VSCAL overflow", err_id = LIBORBS_OPERATION_ERROR())) return
    call vscal(int(view%lr%mesh%ndim * view%manager%nspinor), 1.0_wp / nrm, view%c%mem(1,1), 1)
    if (present(oldnrm)) oldnrm = nrm
  end subroutine mesh_normalize

  subroutine daub_accumulate_gaussian(view, sigma, rxyz, &
       factors, lxyz, kpt, gau_cut)
    use liborbs_precisions
    use liborbs_errors
    use liborbs_workarrays
    use locregs
    use f_arrays
    use at_domain, only: domain_periodic_dims
    use dynamic_memory
    use wrapper_linalg
    implicit none
    type(wvf_daub_view), intent(inout) :: view
    type(f_scalar), intent(in) :: sigma
    real(gp), dimension(3), intent(in) :: rxyz
    type(f_scalar), dimension(view%manager%nspinor / min(2, view%manager%nspinor)), intent(in), target, optional :: factors
    integer, dimension(3), intent(in), target, optional :: lxyz
    real(gp), dimension(3), intent(in), optional :: kpt
    real(gp), intent(in), optional :: gau_cut

    real(gp) :: kx, ky, kz, cut
    integer :: ncplx_g, ncplx_k, ispinor
    type(f_scalar), dimension(1), target :: one
    type(f_scalar), dimension(:), pointer :: factors_
    integer, dimension(3), target :: zeros
    integer, dimension(:), pointer :: lxyz_
    logical, dimension(3) :: peri
    logical :: isfull
    integer :: ml1,ml2,ml3,mu1,mu2,mu3
    integer, dimension(3) :: sh
    type(workarr_tensor_prod), pointer :: wpr

    kx = 0._gp
    if (present(kpt)) kx = kpt(1)
    ky = 0._gp
    if (present(kpt)) ky = kpt(2)
    kz = 0._gp
    if (present(kpt)) kz = kpt(3)

    cut = 10._gp
    if (present(gau_cut)) cut = gau_cut

    one = 1._f_double
    if (present(factors)) then
       factors_ => factors
    else
       factors_ => one
    end if
    if (present(lxyz)) then
       lxyz_ => lxyz
    else
       zeros = 0
       lxyz_ => zeros
    end if

    ncplx_k = min(2, view%manager%nspinor)
    if (kx /= 0._gp .or. ky /= 0._gp .or. kz /= 0._gp) then
       if (f_err_raise(ncplx_k < 2, "wrong spinor size for complex k point.", &
            err_id = LIBORBS_OPERATION_ERROR())) return
    end if

    ncplx_g = max(ncplx_k, 1)
    if (imag(sigma) /= 0._f_double) ncplx_g = 2

    peri = domain_periodic_dims(view%lr%mesh%dom)

    wpr => work_array_tensor_prod(view%manager, view%lr, ncplx_g, maxkbsize = 2048)
    if (view%manager%w_tensp_iterm == 0) view%manager%w_tensp_iterm = 1

    sh = ncplx_g * view%lr%mesh_coarse%ndims * 2
    sh = sh * (view%manager%w_tensp_iterm - 1) + 1

    do ispinor = 1, view%manager%nspinor / ncplx_k
       call gauss_to_daub_k(view%lr%mesh_coarse%hgrids(1), &
            kx*view%lr%mesh_coarse%hgrids(1), &
            ncplx_g, ncplx_k, factors_(min(ispinor, size(factors_))), rxyz(1), sigma, &
            lxyz_(1), view%lr%nboxc(1,1), view%lr%mesh_coarse%ndims(1)-1, &
            ml1, mu1, wpr%wprojx(sh(1), ispinor), &
            wpr%work, size(wpr%work, 1)-1, peri(1), cut)
    end do
    call gauss_to_daub_k(view%lr%mesh_coarse%hgrids(2), &
         ky*view%lr%mesh_coarse%hgrids(2), &
         ncplx_g, ncplx_k, one, rxyz(2), sigma, &
         lxyz_(2), view%lr%nboxc(1,2), view%lr%mesh_coarse%ndims(2)-1, &
         ml2, mu2, wpr%wprojy(sh(2)), &
         wpr%work, size(wpr%work, 1)-1, peri(2), cut)
    call gauss_to_daub_k(view%lr%mesh_coarse%hgrids(3), &
         kz*view%lr%mesh_coarse%hgrids(3), &
         ncplx_g, ncplx_k, one, rxyz(3), sigma, &
         lxyz_(3), view%lr%nboxc(1,3), view%lr%mesh_coarse%ndims(3)-1, &
         ml3, mu3, wpr%wprojz(sh(3)), &
         wpr%work, size(wpr%work, 1)-1, peri(3), cut)

    call next_work_array_tensor_prod(view%manager, isfull)
    if (isfull) then
       call release_work_array_tensor_prod(view%manager, view)
    end if
  end subroutine daub_accumulate_gaussian

  subroutine wvf_finish_accumulate_gaussians(view)
    use dynamic_memory
    use locregs
    implicit none
    type(wvf_daub_view), intent(inout) :: view

    call release_work_array_tensor_prod(view%manager, view)
  end subroutine wvf_finish_accumulate_gaussians

  subroutine mesh_accumulate_gaussian(view, sigma, rxyz, &
       nterms, factors, lxyz, gau_cut, mp_isf_order)
    use liborbs_precisions
    use liborbs_errors
    use numerics
    use box
    use locregs
    use f_arrays
    use multipole_preserving
    implicit none
    type(wvf_mesh_view), intent(inout) :: view
    type(f_scalar), intent(in) :: sigma
    integer, intent(in) :: nterms
    real(gp), dimension(3), intent(in) :: rxyz
    type(f_scalar), dimension(nterms, view%manager%nspinor / min(2, view%manager%nspinor)), intent(in) :: factors
    integer, dimension(3, nterms), intent(in) :: lxyz
    real(gp), intent(in), optional :: gau_cut
    integer, intent(in), optional :: mp_isf_order

    real(gp) :: cut
    integer :: mp_isf, ispinor, icomp
    integer :: ithread, nthread
    integer, dimension(2,3) :: nbox
    type(f_scalar) :: expo
    type(box_iterator) :: boxit
    real(gp) :: gaussian_radial_value, prefactor
    !$ integer, external :: omp_get_thread_num,omp_get_num_threads

    cut = 10._gp * abs(sigma)
    if (present(gau_cut)) cut = gau_cut

    mp_isf = 0
    if (present(mp_isf_order)) mp_isf = mp_isf_order

    expo = 0.5_gp / sigma / sigma
    prefactor = sqrt(view%lr%mesh%volume_element)

    !first calculate the box that the gaussian would have without MP treatment
    nbox = box_nbox_from_cutoff(view%lr%mesh, rxyz + view%lr%bit%oxyz, cut)
    !then further enlarge such box in each dimension in the case of separable MP treatment
    if (mp_initialized()) then
       nbox(1,:) = nbox(1,:) - mp_isf
       nbox(2,:) = nbox(2,:) + mp_isf
    end if
    !we might increase the box in each direction for multipole preserving and pass such box to the set_nbox routine
    call box_iter_set_nbox(view%lr%bit, nbox = nbox)
    if (mp_isf > 0) then
       call mp_gaussian_workarrays(nterms, nbox, abs(expo), lxyz, &
            rxyz, view%lr%mesh%hgrids)
    end if

    do icomp = 1, view%manager%nspinor / min(2, view%manager%nspinor)
       ithread=0
       nthread=1
       boxit = view%lr%bit
       !$omp parallel default(shared) &
       !$omp private(ithread) &
       !$omp firstprivate(boxit)
       !$ ithread=omp_get_thread_num()
       !$ nthread=omp_get_num_threads()
       call box_iter_split(boxit, nthread, ithread)
       do while(box_next_point(boxit))
          ispinor = icomp * min(2, view%manager%nspinor)
          view%c%mem(boxit%ind, ispinor) = &
               view%c%mem(boxit%ind, ispinor) + &
               prefactor * gaussian_radial_value(expo, rxyz, &
               nterms, factors(1, icomp), lxyz, boxit, mp_isf)
       end do
       call box_iter_merge(boxit)
       !$omp end parallel
    end do

    call box_iter_expand_nbox(view%lr%bit)
  end subroutine mesh_accumulate_gaussian

  function dot_daub(daub1, daub2) result(val)
    use liborbs_errors
    use wrapper_linalg
    use locregs
    use f_arrays
    implicit none
    type(wvf_daub_view), intent(in) :: daub1, daub2
    real(wp), dimension(daub1%manager%nspinor) :: val

    type(f_scalar) :: F, D, P

    val = 0._wp
    if (f_err_raise(daub1%manager%nspinor /= daub2%manager%nspinor, &
         "incompatible nspinor value in dot product", &
         err_id = LIBORBS_OPERATION_ERROR())) return
    if (f_err_raise(.not. associated(daub1%lr, target = daub2%lr), &
         "incompatible locreg in dot product", &
         err_id = LIBORBS_OPERATION_ERROR())) return

    F = daub1%factor * daub2%factor
    if (daub1%manager%nspinor == 1) then
       val(1) = real(F) * dot(array_dim(daub1%lr), daub1%c%mem(1,1), 1, daub2%c%mem(1,1), 1)
    else if (daub1%manager%nspinor == 2) then
       D = f_scalar( &
            dot(array_dim(daub1%lr), daub1%c%mem(1,1), 1, daub2%c%mem(1,1), 1) - &
            dot(array_dim(daub1%lr), daub1%c%mem(1,2), 1, daub2%c%mem(1,2), 1), &
            dot(array_dim(daub1%lr), daub1%c%mem(1,1), 1, daub2%c%mem(1,2), 1) + &
            dot(array_dim(daub1%lr), daub1%c%mem(1,2), 1, daub2%c%mem(1,1), 1))
       P = F * D
       val(1) = real(P)
       val(2) = imag(P)
    else if (daub1%manager%nspinor == 4) then
       D = f_scalar( &
            dot(array_dim(daub1%lr), daub1%c%mem(1,1), 1, daub2%c%mem(1,1), 1) - &
            dot(array_dim(daub1%lr), daub1%c%mem(1,2), 1, daub2%c%mem(1,2), 1), &
            dot(array_dim(daub1%lr), daub1%c%mem(1,1), 1, daub2%c%mem(1,2), 1) + &
            dot(array_dim(daub1%lr), daub1%c%mem(1,2), 1, daub2%c%mem(1,1), 1))
       P = F * D
       val(1) = real(P)
       val(2) = imag(P)
       D = f_scalar( &
            dot(array_dim(daub1%lr), daub1%c%mem(1,3), 1, daub2%c%mem(1,3), 1) - &
            dot(array_dim(daub1%lr), daub1%c%mem(1,4), 1, daub2%c%mem(1,4), 1), &
            dot(array_dim(daub1%lr), daub1%c%mem(1,3), 1, daub2%c%mem(1,4), 1) + &
            dot(array_dim(daub1%lr), daub1%c%mem(1,4), 1, daub2%c%mem(1,3), 1))
       P = F * D
       val(3) = real(P)
       val(4) = imag(P)
    else
       call f_err_throw("unknown spinor value.", &
            err_id = LIBORBS_OPERATION_ERROR())
    end if
  end function dot_daub

end module liborbs_functions
