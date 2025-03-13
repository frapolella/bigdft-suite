module liborbs_operators
  use liborbs_precisions
  use liborbs_potentials, only: confpot_data
  implicit none
  private

  interface wvf_kinetic_operator
     module procedure mesh_kinetic_operator, mesh1d_kinetic_operator, meshadd_kinetic_operator
     module procedure daub_kinetic_operator, daub1d_kinetic_operator
  end interface wvf_kinetic_operator

  public :: wvf_kinetic_operator, wvf_kinetic_operator_dir
  public :: wvf_potential_operator, wvf_potential_inplace
  public :: confpot_data
  public :: wvf_scal_proj
  public :: wvf_non_local_inplace

contains

  function mesh_kinetic_operator(view, tpsi, kpt, ekin, stress) result(out)
    use liborbs_views
    use locregs
    use locreg_operations
    use liborbs_errors
    use f_utils
    implicit none
    type(wvf_mesh_view), intent(in) :: view
    real(wp), dimension(array_dim(view%lr), view%manager%nspinor), intent(out), optional :: tpsi
    real(gp), intent(out), optional :: ekin
    real(gp), dimension(6), intent(out), optional :: stress
    real(gp), dimension(3), intent(in), optional :: kpt

    type(wvf_daub_view) :: out
    real(gp), dimension(3) :: kpt_
    real(gp) :: ekin_
    real(wp), dimension(6) :: stress_

    if (f_err_raise(.not. associated(view%manager%w_locham), &
         "mesh view not created with store = .true.", &
         err_id = LIBORBS_OPERATION_ERROR())) return

    kpt_ = 0._gp
    if (present(kpt)) kpt_ = kpt
    out = wvf_view_on_daub(view%manager, view%lr, tpsi)
    if (.not. present(tpsi)) call f_zero(out%c%mem)
    call ensure_locreg_bounds(view%lr)
    call isf_to_daub_kinetic(view%lr, kpt_(1), kpt_(2), kpt_(3), &
         view%manager%nspinor, view%manager%w_locham, view%c%mem, out%c%mem, ekin_, stress_)
    if (present(ekin)) ekin = ekin_
    if (present(stress)) stress = stress_
  end function mesh_kinetic_operator

  function mesh1d_kinetic_operator(view, tpsi, kpt, ekin, stress) result(out)
    use liborbs_views
    use locregs
    use locreg_operations
    implicit none
    type(wvf_mesh_view), intent(in) :: view
    real(wp), dimension(array_dim(view%lr) * view%manager%nspinor), intent(out) :: tpsi
    real(gp), intent(out), optional :: ekin
    real(gp), dimension(6), intent(out), optional :: stress
    real(gp), dimension(3), intent(in), optional :: kpt

    type(wvf_daub_view) :: out

    out = mesh_kinetic_operator(view, tpsi, kpt, ekin, stress)
  end function mesh1d_kinetic_operator

  function meshadd_kinetic_operator(view, tpsiadd, kpt, ekin, stress) result(out)
    use liborbs_views
    use locregs
    use locreg_operations
    use dynamic_memory
    implicit none
    type(wvf_mesh_view), intent(in) :: view
    real(wp), intent(in) :: tpsiadd
    real(gp), intent(out), optional :: ekin
    real(gp), dimension(6), intent(out), optional :: stress
    real(gp), dimension(3), intent(in), optional :: kpt

    type(wvf_daub_view) :: out
    real(wp), dimension(:), pointer :: tpsi

    tpsi => f_subptr(tpsiadd, size = array_dim(view%lr) * view%manager%nspinor)
    out = mesh_kinetic_operator(view, tpsi, kpt, ekin, stress)
  end function meshadd_kinetic_operator

  function daub_kinetic_operator(view, tpsi, kpt, ekin, stress) result(out)
    use liborbs_views
    use liborbs_manager
    use locregs
    use locreg_operations
    use f_utils
    use liborbs_workarrays
    implicit none
    type(wvf_daub_view), intent(in) :: view
    real(wp), dimension(array_dim(view%lr), view%manager%nspinor), intent(out), optional :: tpsi
    real(gp), intent(out), optional :: ekin
    real(gp), dimension(6), intent(out), optional :: stress
    real(gp), dimension(3), intent(in), optional :: kpt

    type(workarr_locham), pointer :: w_locham
    type(wvf_daub_view) :: out
    real(gp), dimension(3) :: kpt_
    real(gp) :: ekin_
    real(wp), dimension(6) :: stress_

    kpt_ = 0._gp
    if (present(kpt)) kpt_ = kpt
    out = wvf_view_on_daub(view%manager, view%lr, tpsi)
    if (.not. present(tpsi)) call f_zero(out%c%mem)
    w_locham => work_array_locham(view%manager, view%lr)
    call psi_to_tpsi(kpt_, view%manager%nspinor, &
         view%lr, view%c%mem, w_locham, out%c%mem, ekin_, stress_)
    if (present(ekin)) ekin = ekin_
    if (present(stress)) stress = stress_
  end function daub_kinetic_operator
  
  function daub1d_kinetic_operator(view, tpsi, kpt, ekin, stress) result(out)
    use liborbs_views
    use locregs
    use locreg_operations
    implicit none
    type(wvf_daub_view), intent(in) :: view
    real(wp), dimension(array_dim(view%lr) * view%manager%nspinor), intent(out) :: tpsi
    real(gp), intent(out), optional :: ekin
    real(gp), dimension(6), intent(out), optional :: stress
    real(gp), dimension(3), intent(in), optional :: kpt

    type(wvf_daub_view) :: out

    out = daub_kinetic_operator(view, tpsi, kpt, ekin, stress)
  end function daub1d_kinetic_operator

  function wvf_kinetic_operator_dir(view, tpsix, tpsiy, tpsiz) result(out)
    use liborbs_views
    use liborbs_manager
    use locregs
    use liborbs_errors
    use at_domain, only: domain_geocode
    use f_utils
    use liborbs_workarrays
    implicit none
    type(wvf_daub_view), intent(in) :: view
    real(wp), dimension(array_dim(view%lr) * view%manager%nspinor), intent(out), target, optional :: tpsix, tpsiy, tpsiz

    type(wvf_daub_view), dimension(3) :: out
    type(workarr_locham), pointer :: w_locham
    real(wp), dimension(0:3), parameter :: scal = (/ 1._wp, 1._wp, 1._wp, 1._wp /)
    integer :: ispinor, idir
    real(gp) :: ekino

    if (f_err_raise(domain_geocode(view%lr%mesh%dom) /= "F", &
         "wvf_kinetic_operator_dir() only implemented for free BC", err_id = LIBORBS_LOCREG_ERROR())) return

    out(1) = wvf_view_on_daub(view%manager, view%lr, tpsix)
    out(2) = wvf_view_on_daub(view%manager, view%lr, tpsiy)
    out(3) = wvf_view_on_daub(view%manager, view%lr, tpsiz)
    w_locham => work_array_locham(view%manager, view%lr)

    call ensure_locreg_bounds(view%lr)

    do ispinor = 1, view%manager%nspinor
       call decompress_forstandard(view%lr%wfd, view%lr%nboxc, view%lr%nboxf, &
            w_locham%x_c(1, ispinor), w_locham%x_f(1, ispinor), view%c%mem(1, ispinor), scal, &
            w_locham%x_f1(1, ispinor), w_locham%x_f2(1, ispinor), w_locham%x_f3(1, ispinor))

       do idir = 1, 3
          call f_zero(w_locham%y_c(1, ispinor), size = size(w_locham%y_c, 1))
          call f_zero(w_locham%y_f(1, ispinor), size = size(w_locham%y_f, 1))
          call ConvolkineticT(view%lr%mesh_coarse%ndims(1)-1, &
               view%lr%mesh_coarse%ndims(2)-1, view%lr%mesh_coarse%ndims(3)-1, &
               view%lr%nboxf(1,1), view%lr%nboxf(2,1), &
               view%lr%nboxf(1,2), view%lr%nboxf(2,2), &
               view%lr%nboxf(1,3), view%lr%nboxf(2,3), &
               view%lr%mesh_coarse%hgrids(1), view%lr%mesh_coarse%hgrids(2), view%lr%mesh_coarse%hgrids(3), &
               view%lr%bounds%kb%ibyz_c, view%lr%bounds%kb%ibxz_c, view%lr%bounds%kb%ibxy_c, &
               view%lr%bounds%kb%ibyz_f, view%lr%bounds%kb%ibxz_f, view%lr%bounds%kb%ibxy_f, &
               w_locham%x_c(1, ispinor), w_locham%x_f(1, ispinor), &
               w_locham%y_c(1, ispinor), w_locham%y_f(1, ispinor), ekino, &
               w_locham%x_f1(1, ispinor), w_locham%x_f2(1, ispinor), w_locham%x_f3(1, ispinor), 10**(3-idir))

          call compress_forstandard(view%lr%wfd, view%lr%nboxc, view%lr%nboxf, out(idir)%c%mem(1, ispinor), &
               w_locham%y_c(1, ispinor), w_locham%y_f(1, ispinor), scal)
       end do
    end do
  end function wvf_kinetic_operator_dir

  function wvf_potential_operator(view, pot, npot, epot, vpsi) result(out)
    use liborbs_views
    use liborbs_potentials
    use locregs
    use at_domain, only: domain_geocode
    implicit none
    type(wvf_mesh_view), intent(in) :: view
    integer, intent(in) :: npot
    real(wp), dimension(view%lr%mesh%ndim, npot), intent(in) :: pot
    real(gp), intent(out) :: epot
    real(wp), dimension(view%lr%mesh%ndim, view%manager%nspinor), intent(out), optional :: vpsi

    type(wvf_mesh_view) :: out

    out = wvf_view_to_mesh(view, vpsi)
    if (domain_geocode(view%lr%mesh%dom) == 'F') call ensure_locreg_bounds(view%lr)
    call psir_to_vpsi(npot, view%manager%nspinor, view%lr, pot, out%c%mem, epot)
  end function wvf_potential_operator
  
  subroutine wvf_potential_inplace(view, pot, npot, epot, confdata, noconf, enoconf)
    use liborbs_views
    use liborbs_potentials
    use locregs
    use at_domain, only: domain_geocode
    implicit none
    type(wvf_mesh_view), intent(inout) :: view
    integer, intent(in) :: npot
    real(wp), dimension(view%lr%mesh%ndim, npot), intent(in) :: pot
    real(gp), intent(out) :: epot
    type(confpot_data), intent(in), optional :: confdata
    type(wvf_mesh_view), intent(out), optional :: noconf
    real(gp), intent(out), optional :: enoconf

    if (domain_geocode(view%lr%mesh%dom) == 'F') call ensure_locreg_bounds(view%lr)
    if (present(noconf) .and. present(confdata)) then
       noconf = wvf_view_to_mesh(view)
       call psir_to_vpsi(npot, view%manager%nspinor, view%lr, &
            pot, view%c%mem, epot, confdata = confdata, vpsir_noconf = noconf%c%mem, econf = enoconf)
    else
       call psir_to_vpsi(npot, view%manager%nspinor, view%lr, &
            pot, view%c%mem, epot, confdata = confdata)
    end if
  end subroutine wvf_potential_inplace

  function wvf_scal_proj(view, n_p, lr_p, pr, tolr, w_manager) result(scpr)
    use liborbs_views
    use liborbs_manager
    use locregs
    use compression
    use f_utils
    implicit none
    type(wvf_daub_view), intent(in) :: view
    integer, intent(in) :: n_p !< number of elements of the projector
    type(locreg_descriptors), intent(in) :: lr_p !< descriptors of projectors
    !> components of the projectors, real and imaginary parts
    real(wp), dimension(array_dim(lr_p), n_p), intent(in) :: pr
    type(wfd_to_wfd), intent(in) :: tolr
    type(wvf_manager), intent(inout) :: w_manager
    !> array of the scalar product between the projectors and the wavefunctions
    real(wp), dimension(view%manager%nspinor, n_p) :: scpr

    !> workspaces for the packing array
    type(wvf_daub_view) :: wpack

    wpack = wvf_view_on_daub(w_manager, lr_p)
    call f_zero(wpack%c%mem)
    !here also the strategy can be considered
    call proj_dot_psi(n_p, lr_p%wfd, pr, &
         view%manager%nspinor, view%lr%wfd, view%c%mem, &
         tolr, wpack%c%mem, scpr)
    call wvf_view_release(wpack)
  end function wvf_scal_proj

  subroutine wvf_non_local_inplace(view, scpr, n_p, lr_p, pr, &
       tolr, w_manager)
    use liborbs_views
    use liborbs_manager
    use locregs
    use compression
    implicit none
    type(wvf_daub_view), intent(inout) :: view
    integer, intent(in) :: n_p
    real(wp), dimension(view%manager%nspinor, n_p), intent(in) :: scpr
    type(locreg_descriptors), intent(in) :: lr_p
    real(wp), dimension(array_dim(lr_p), n_p), intent(in) :: pr
    type(wfd_to_wfd), intent(in) :: tolr
    type(wvf_manager), intent(inout) :: w_manager

    ! Work arrays
    type(wvf_daub_view) :: wpack

    wpack = wvf_view_on_daub(w_manager, lr_p)
    call scpr_proj_p_hpsi(n_p, lr_p%wfd, pr, view%manager%nspinor, &
         view%lr%wfd, tolr, wpack%c%mem, scpr, view%c%mem)
    call wvf_view_release(wpack)
  end subroutine wvf_non_local_inplace

end module liborbs_operators
