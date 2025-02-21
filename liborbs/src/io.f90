module liborbs_io
  use dictionaries, only: dictionary
  use locregs, only: locreg_descriptors
  use f_enums, only: f_enumerator
  implicit none

  private

  !> Public routines
  type io_descriptor
     character(256) :: path
     type(locreg_descriptors) :: glr
     type(dictionary), pointer :: funcs => null()
  end type io_descriptor

  public :: io_descriptor
  public :: io_descriptor_from_dict, io_descriptor_new, io_deallocate_descriptor
  public :: io_descr_files_exist, io_descr_is_valid, io_descr_invalidate
  public :: io_descr_locrad, io_descr_onwhichatom
  public :: io_descr_phi, io_descr_phig, io_descr_read_phi

  public :: io_descr_funcs_to_dict
  public :: io_descr_add_func

  interface io_descr_phi
     module procedure phi_iorbp, phi_indices
  end interface io_descr_phi

  interface io_descr_phig
     module procedure phig_iorbp
  end interface io_descr_phig

  interface io_descr_read_phi
     module procedure inplace_iorbp_glr
  end interface io_descr_read_phi

  character(len = *), parameter :: LOCREG = "locreg"
  character(len = *), parameter :: KEYS = "keys"
  character(len = *), parameter :: BINKEYS = "keys (binary)"
  character(len = *), parameter :: KPT = "kpt"
  character(len = *), parameter :: SPIN = "spin"
  character(len = *), parameter :: EIGEN = "eigenvalue"
  character(len = *), parameter :: IND = "index"
  character(len = *), parameter :: FUNC = "function"
  character(len = *), parameter :: BINFUNC = "function (binary)"
  character(len = *), parameter :: CUBEFUNC = "function (cube)"
  character(len = *), parameter :: GLRCUBEFUNC = "function (global cube)"
  character(len = *), parameter :: ON_WHICH_ATOM = "onwhichatom"
  character(len = *), parameter :: WITH_HEADER = "legacy (header)"
  character(len = *), parameter :: WITHOUT_KEYS = "legacy (nvctr_[c,f])"

  type(f_enumerator), public :: KIND_UNKNOWN  = f_enumerator('UNKNOWN',  0, null())
  type(f_enumerator), public :: FUNC_DAUB_TXT = f_enumerator('DAUB_TXT', 1, null())
  type(f_enumerator), public :: FUNC_DAUB_BIN = f_enumerator('DAUB_BIN', 2, null())
  type(f_enumerator), public :: FUNC_ISF_CUBE = f_enumerator('ISF_CUBE', 3, null())
  type(f_enumerator), public :: FUNC_GBL_CUBE = f_enumerator('GBL_CUBE', 4, null())

contains

  function io_descriptor_new(glr, path) result(descr)
    use dictionaries
    use locregs
    implicit none
    type(locreg_descriptors), intent(in), optional :: glr
    character(len = *), intent(in), optional :: path
    type(io_descriptor) :: descr

    descr%path = "./"
    if (present(path)) then
       descr%path = path
    end if

    nullify(descr%funcs)

    descr%glr = locreg_null()
    if (present(glr)) then
       call copy_locreg_descriptors(glr, descr%glr)
    end if
  end function io_descriptor_new

  function io_descriptor_from_dict(allwaves, glr, path) result(descr)
    use dictionaries
    use locregs
    implicit none
    type(dictionary), pointer :: allwaves
    type(dictionary), pointer, optional :: glr
    character(len = *), intent(in), optional :: path
    type(io_descriptor) :: descr

    descr = io_descriptor_new(path = path)

    if (associated(allwaves)) then
       if (dict_islist(allwaves)) then
          call dict_copy(descr%funcs, allwaves)
       end if
    end if

    if (present(glr)) then
       if (associated(glr)) then
          call lr_set_from_dict(descr%glr, glr, path = trim(descr%path))
       end if
    end if
  end function io_descriptor_from_dict

  subroutine io_deallocate_descriptor(descr)
    use dictionaries
    use locregs
    implicit none
    type(io_descriptor), intent(inout) :: descr

    call dict_free(descr%funcs)
    call deallocate_locreg_descriptors(descr%glr)
  end subroutine io_deallocate_descriptor

  function io_descr_is_valid(descr) result(valid)
    implicit none
    type(io_descriptor), intent(in) :: descr
    logical :: valid

    valid = associated(descr%funcs)
  end function io_descr_is_valid

  subroutine io_descr_invalidate(descr)
    use dictionaries
    implicit none
    type(io_descriptor), intent(inout) :: descr

    call dict_free(descr%funcs)
  end subroutine io_descr_invalidate

  function io_descr_get_filenames(descr, iorb, filenames, nspinor, kind) result(orb)
    use dictionaries
    use liborbs_errors
    implicit none
    type(io_descriptor), intent(in) :: descr
    integer, intent(in) :: iorb
    character(len = max_field_length), dimension(4), intent(out) :: filenames
    integer, intent(out) :: nspinor
    type(f_enumerator), intent(out) :: kind
    type(dictionary), pointer :: orb

    type(dictionary), pointer :: onewave
    integer :: i

    orb => io_descr_get_orb(descr, iorb)
    if (.not. associated(orb)) return

    kind = KIND_UNKNOWN
    if (FUNC .in. orb) then
       onewave => orb // FUNC
       kind = FUNC_DAUB_TXT
    else if (BINFUNC .in. orb) then
       onewave => orb // BINFUNC
       kind = FUNC_DAUB_BIN
    else if (CUBEFUNC .in. orb) then
       onewave => orb // CUBEFUNC
       kind = FUNC_ISF_CUBE
    else if (GLRCUBEFUNC .in. orb) then
       onewave => orb // GLRCUBEFUNC
       if (LOCREG .in. orb) then
          kind = FUNC_GBL_CUBE ! Requires a conversion from glr
       else
          kind = FUNC_ISF_CUBE ! Don't require a converstion, already glr
       end if
    else
       call f_err_throw("no known function key not in description for iorbp = " // yaml_toa(iorb), &
            err_id = LIBORBS_IO_FORMAT_ERROR())
       nullify(orb)
       return
    end if

    if (.not. dict_islist(onewave)) then
       nspinor = 1
       filenames(1) = onewave
    else
       nspinor = dict_len(onewave)
       do i = 1, nspinor
          filenames(i) = onewave // (i - 1)
       end do
    end if
  end function io_descr_get_filenames

  function io_descr_files_exist(descr) result(ok)
    use dictionaries
    use f_utils
    implicit none
    type(io_descriptor), intent(in) :: descr
    logical :: ok

    type(dictionary), pointer :: onewave
    integer :: iorb, nspinor, i
    character(len = max_field_length), dimension(4) :: fwaves
    type(f_enumerator) :: kind

    ok = .false.
    iorb = 1
    onewave => io_descr_get_filenames(descr, iorb, fwaves, nspinor, kind)
    loop_wave: do while (associated(onewave))
       do i = 1, nspinor
          call f_file_exists(trim(descr%path) // fwaves(i), exists = ok)
          if (.not. ok) exit loop_wave
       end do
       iorb = iorb + 1
       onewave => io_descr_get_filenames(descr, iorb, fwaves, nspinor, kind)
    end do loop_wave
  end function io_descr_files_exist

  function io_descr_get_orb(descr, iorbp) result(orb)
    use liborbs_precisions
    use dictionaries
    implicit none
    type(io_descriptor), intent(in) :: descr
    integer, intent(in) :: iorbp
    type(dictionary), pointer :: orb

    nullify(orb)
    if (.not. associated(descr%funcs)) return
    if (iorbp < 1 .or. iorbp > dict_len(descr%funcs)) return
    orb => descr%funcs // (iorbp - 1)
  end function io_descr_get_orb

  function io_descr_locrad(descr, iorbp) result(locrad)
    use f_precisions, only: UNINITIALIZED
    use liborbs_precisions
    use dictionaries
    use locregs
    implicit none
    type(io_descriptor), intent(in) :: descr
    integer, intent(in) :: iorbp
    real(gp) :: locrad
    type(dictionary), pointer :: orb
    type(locreg_descriptors) :: lr

    locrad = UNINITIALIZED(locrad)
    orb => io_descr_get_orb(descr, iorbp)
    if (.not. associated(orb)) return
    locrad = 1d99
    if (LOCREG .notin. orb) return
    call lr_set_from_dict(lr, orb // LOCREG)
    locrad = lr%locrad
    call deallocate_locreg_descriptors(lr)
  end function io_descr_locrad

  function io_descr_onwhichatom(descr, iorbp) result(onwhichatom)
    use f_precisions, only: UNINITIALIZED
    use liborbs_precisions
    use dictionaries
    implicit none
    type(io_descriptor), intent(in) :: descr
    integer, intent(in) :: iorbp
    integer :: onwhichatom
    type(dictionary), pointer :: orb

    onwhichatom = UNINITIALIZED(onwhichatom)
    orb => io_descr_get_orb(descr, iorbp)
    if (.not. associated(orb)) return
    if (ON_WHICH_ATOM .notin. orb) return
    onwhichatom = orb // ON_WHICH_ATOM
  end function io_descr_onwhichatom

  subroutine skip_old_header(unitwf, formatted)
    use liborbs_precisions
    use f_precisions, only: UNINITIALIZED
    implicit none

    integer, intent(in) :: unitwf
    logical, intent(in) :: formatted

    integer :: i, iat, i_stat, nat, n1, n2, n3, ival, ns1, ns2, ns3
    real(wp) :: wval
    real(gp) :: rxyz_(3), hgrids(3), centre(3), rad, fac
    character(len = 256) :: line
    logical :: legacy

    if (formatted) then
       read(unitwf,*,iostat=i_stat) ival, wval
       read(unitwf,*,iostat=i_stat) hgrids(1),hgrids(2),hgrids(3)
       read(unitwf,*,iostat=i_stat) n1, n2, n3
       read(unitwf, "(A)",iostat=i_stat) line
       read(line,*,iostat=i_stat) ns1,ns2,ns3
       legacy = (i_stat /= 0)
       if (.not. legacy) then
          read(unitwf,*,iostat=i_stat) (centre(i),i=1,3),iat,rad,ival,fac
          read(unitwf,*,iostat=i_stat) nat
       else
          ! Legacy format used by the cubic code
          ns1 = 0
          ns2 = 0
          ns3 = 0
          centre = UNINITIALIZED(1._gp)
          rad = UNINITIALIZED(rad)
          iat = UNINITIALIZED(iat)
          ival = UNINITIALIZED(ival)
          fac = UNINITIALIZED(fac)
          read(line,*,iostat=i_stat) nat
       end if
       do iat=1,nat
          read(unitwf,*,iostat=i_stat)
       enddo
       if (legacy) read(unitwf,*,iostat=i_stat) n1, n2
    else
       read(unitwf,iostat=i_stat) ival, wval
       read(unitwf,iostat=i_stat) hgrids(1),hgrids(2),hgrids(3)
       read(unitwf,iostat=i_stat) n1, n2, n3
       read(unitwf,iostat=i_stat) ns1,ns2,ns3
       read(unitwf,iostat=i_stat) (centre(i),i=1,3),iat,rad,ival,fac
       read(unitwf,iostat=i_stat) nat
       do iat=1,nat
          read(unitwf,iostat=i_stat) rxyz_
          if (i_stat /= 0) return
       enddo
    end if
  end subroutine skip_old_header

  function io_descr_locreg(descr, iorbp) result(lr)
    use f_precisions, only: UNINITIALIZED
    use liborbs_precisions
    use liborbs_errors
    use dictionaries
    use locregs
    use at_domain
    use f_utils
    use f_enums
    implicit none
    type(io_descriptor), intent(in) :: descr
    integer, intent(in) :: iorbp
    type(locreg_descriptors) :: lr

    type(dictionary), pointer :: orb, funcs
    integer, dimension(2) :: nvctr
    integer :: unitwf, nspinor
    type(f_enumerator) :: kind
    logical :: lbin
    character(len = max_field_length), dimension(4) :: fwave

    lr = locreg_null()
    orb => io_descr_get_orb(descr, iorbp)
    if (.not. associated(orb)) return
    if (LOCREG .notin. orb) then
       call copy_locreg_descriptors(descr%glr, lr)
    else
       call lr_set_from_dict(lr, orb // LOCREG, path = trim(descr%path))

       if (WITHOUT_KEYS .in. orb) then
          nvctr = orb // WITHOUT_KEYS
          call init_sized(lr, nvctr(1), nvctr(2))
       else if (lr%wfd%nseg_c == 0) then
          if (KEYS .in. orb) then
             fwave(1) = orb // KEYS
             lbin = .false.
          else
             funcs => io_descr_get_filenames(descr, iorbp, fwave, nspinor, kind)
             if (f_err_raise(.not. associated(funcs), "orbital not found, iorb = " // yaml_toa(iorbp), &
                  err_id = LIBORBS_IO_FORMAT_ERROR())) return
             if (f_err_raise(kind /= FUNC_DAUB_BIN .and. kind /= FUNC_DAUB_TXT, &
                  "no locreg definition in format = " // trim(toa(kind)), &
                  err_id = LIBORBS_IO_FORMAT_ERROR())) return
             lbin = (kind == FUNC_DAUB_BIN)
          end if

          unitwf = 98
          call f_open_file(unitwf, file = trim(descr%path)//trim(fwave(1)), &
               binary = lbin, action = "read")
          if (WITH_HEADER .in. orb) then
             call skip_old_header(unitwf, .not. lbin)
          end if
          if (lbin) then
             call read_lr_bin(unitwf, lr)
          else
             call read_lr_txt(unitwf, lr)
          end if
          call f_close(unitwf)
       end if
    end if
  end function io_descr_locreg

  subroutine read_compressed(kind, filename, glr, lr, phi, has_lr_keys, has_old_header)
    use liborbs_precisions
    use liborbs_errors
    use liborbs_functions
    use locregs
    use IObox
    use at_domain
    use f_utils
    use f_enums
    implicit none
    type(f_enumerator), intent(in) :: kind
    character(len = *), intent(in) :: filename
    logical, intent(in) :: has_lr_keys, has_old_header
    type(locreg_descriptors), intent(in) :: lr
    type(locreg_descriptors), intent(in) :: glr
    real(wp), dimension(array_dim(lr)), intent(out) :: phi

    integer :: unitwf, ndims(3), nspin
    logical :: lbin
    type(wvf_manager) :: manager
    type(wvf_mesh_view) :: mesh
    type(wvf_daub_view) :: daub, daubl
    real(gp), dimension(3) :: hgrids

    if (kind == FUNC_DAUB_BIN .or. kind == FUNC_DAUB_TXT) then
       unitwf = 99
       lbin = (kind == FUNC_DAUB_BIN)
       call f_open_file(unitwf, file = filename, binary = lbin, action = "read")
       if (has_old_header) call skip_old_header(unitwf, .not. lbin)
       if (lbin) then
          if (has_lr_keys) call read_lr_bin(unitwf)
          call read_array_bin(lr, unitwf, phi)
       else
          if (has_lr_keys) call read_lr_txt(unitwf)
          call read_array_txt(lr, unitwf, phi)
       end if
       call f_close(unitwf)
    else if (kind == FUNC_ISF_CUBE) then
       manager = wvf_manager_new()
       mesh = wvf_view_on_mesh(manager, lr)
       call read_field(filename, domain_geocode(lr%mesh%dom), ndims, hgrids, nspin, &
            int(lr%mesh%ndim), 1, mesh%c%mem)
       daub = wvf_view_to_daub(mesh, psi = phi)
       call wvf_deallocate_manager(manager)
    else if (kind == FUNC_GBL_CUBE) then
       manager = wvf_manager_new()
       mesh = wvf_view_on_mesh(manager, glr)
       call read_field(filename, domain_geocode(glr%mesh%dom), ndims, hgrids, nspin, &
            int(glr%mesh%ndim), 1, mesh%c%mem)
       daub = wvf_view_to_daub(mesh)
       daubl = wvf_view_on_daub_llr(manager, glr, lr, daub%c%mem(1,1), phi(1))
       call wvf_deallocate_manager(manager)
    else
       call f_err_throw("Unknown function format = " // toa(kind), &
            err_id = LIBORBS_IO_FORMAT_ERROR())
    end if
  end subroutine read_compressed

  subroutine read_grid(kind, filename, glr, lr, phi, has_lr_keys, has_old_header)
    use liborbs_precisions
    use liborbs_errors
    use liborbs_functions
    use compression, only: wfd_decompress
    use locregs
    use IObox
    use at_domain
    use f_utils
    use f_enums
    use dynamic_memory
    implicit none
    type(f_enumerator), intent(in) :: kind
    character(len = *), intent(in) :: filename
    logical, intent(in) :: has_lr_keys, has_old_header
    type(locreg_descriptors), intent(in) :: lr, glr
    real(wp), dimension(:,:,:,:,:,:), intent(out) :: phi

    integer :: unitwf, ndims(3), nspin
    logical :: lbin
    type(wvf_manager) :: manager
    type(wvf_mesh_view) :: mesh
    type(wvf_daub_view) :: daub, daubl
    real(gp), dimension(3) :: hgrids
    real(wp), dimension(:), pointer :: subdaub

    if (kind == FUNC_DAUB_BIN .or. kind == FUNC_DAUB_TXT) then
       unitwf = 99
       lbin = (kind == FUNC_DAUB_BIN)
       call f_open_file(unitwf, file = filename, binary = lbin, action = "read")
       if (has_old_header) call skip_old_header(unitwf, .not. lbin)
       if (lbin) then
          if (has_lr_keys) call read_lr_bin(unitwf)
          call read_array_bin(lr, unitwf, phi)
       else
          if (has_lr_keys) call read_lr_txt(unitwf)
          call read_array_txt(lr, unitwf, phi)
       end if
       call f_close(unitwf)
    else if (kind == FUNC_ISF_CUBE) then
       manager = wvf_manager_new()
       mesh = wvf_view_on_mesh(manager, lr)
       call read_field(filename, domain_geocode(lr%mesh%dom), ndims, hgrids, nspin, &
            int(lr%mesh%ndim), 1, mesh%c%mem)
       daub = wvf_view_to_daub(mesh)
       subdaub => f_subptr(daub%c%mem(1,1), size = array_dim(lr))
       call wfd_decompress(lr%wfd, lr%mesh_coarse%ndims(1), &
            lr%mesh_coarse%ndims(2), lr%mesh_coarse%ndims(3), phi, subdaub)
       call wvf_deallocate_manager(manager)
    else if (kind == FUNC_GBL_CUBE) then
       manager = wvf_manager_new()
       mesh = wvf_view_on_mesh(manager, glr)
       call read_field(filename, domain_geocode(glr%mesh%dom), ndims, hgrids, nspin, &
            int(glr%mesh%ndim), 1, mesh%c%mem)
       daub = wvf_view_to_daub(mesh)
       daubl = wvf_view_on_daub_llr(manager, glr, lr, daub%c%mem(1,1))
       subdaub => f_subptr(daubl%c%mem(1,1), size = array_dim(lr))
       call wfd_decompress(lr%wfd, lr%mesh_coarse%ndims(1), &
            lr%mesh_coarse%ndims(2), lr%mesh_coarse%ndims(3), phi, subdaub)
       call wvf_deallocate_manager(manager)
    else
       call f_err_throw("Unknown function format = " // toa(kind), &
            err_id = LIBORBS_IO_FORMAT_ERROR())
    end if
  end subroutine read_grid

  function phi_iorbp(descr, iorbp, lr, ispinor) result(phi)
    use liborbs_precisions
    use liborbs_errors
    use dictionaries
    use locregs
    use f_utils
    use dynamic_memory
    use yaml_strings
    use at_domain
    implicit none
    type(io_descriptor), intent(in) :: descr
    integer, intent(in) :: iorbp
    real(wp), dimension(:), pointer :: phi
    integer, intent(in), optional :: ispinor
    type(locreg_descriptors), intent(out), optional :: lr

    integer :: i, nspinor
    real(wp), dimension(:), pointer :: subphi
    character(len = max_field_length), dimension(4) :: fwave
    type(locreg_descriptors) :: lr_
    logical :: ok
    type(f_enumerator) :: kind
    type(dictionary), pointer :: orb

    nullify(phi)
    orb => io_descr_get_filenames(descr, iorbp, fwave, nspinor, kind)
    if (f_err_raise(.not. associated(orb), "orbital not found, iorb = " // yaml_toa(iorbp), &
         err_id = LIBORBS_IO_FORMAT_ERROR())) return

    if (present(ispinor)) then
       if (f_err_raise(ispinor < 1 .or. ispinor > nspinor, "inconsistent ispinor", &
            err_id = LIBORBS_IO_FORMAT_ERROR())) return
    end if

    if (present(ispinor)) then
       call f_file_exists(file = trim(descr%path)//trim(fwave(ispinor)), exists = ok)
       if (.not. ok) return
    else
       do i = 1, nspinor
          call f_file_exists(file = trim(descr%path)//trim(fwave(i)), exists = ok)
          if (.not. ok) return
       end do
    end if

    lr_ = io_descr_locreg(descr, iorbp)
    if (present(ispinor)) then
       phi = f_malloc_ptr(array_dim(lr_), id = "phi")
       call read_compressed(kind, trim(descr%path)//trim(fwave(ispinor)), &
            descr%glr, lr_, phi, WITHOUT_KEYS .notin. orb, WITH_HEADER .in. orb)
    else
       phi = f_malloc_ptr(array_dim(lr_) * nspinor, id = "phi")
       do i = 1, nspinor
          subphi => f_subptr(phi((i-1) * array_dim(lr_) + 1), size = array_dim(lr_))
          call read_compressed(kind, trim(descr%path)//trim(fwave(i)), &
               descr%glr, lr_, subphi, WITHOUT_KEYS .notin. orb, WITH_HEADER .in. orb)
       end do
    end if
    if (present(lr)) then
       lr = lr_
    else
       call deallocate_locreg_descriptors(lr_)
    end if
  end function phi_iorbp

  subroutine inplace_iorbp_glr(descr, phi, eigenvalue, iorbp, glr, lstat, displ, dxyz, psifscf)
    use liborbs_precisions
    use liborbs_errors
    use dictionaries
    use locregs
    use f_utils
    use dynamic_memory
    use yaml_strings
    use at_domain
    use f_precisions, only: UNINITIALIZED
    implicit none
    type(io_descriptor), intent(in) :: descr
    integer, intent(in) :: iorbp
    real(wp), dimension(:), intent(out) :: phi
    real(wp), intent(out) :: eigenvalue
    type(locreg_descriptors), intent(in) :: glr
    logical, intent(out) :: lstat
    real(gp), intent(in), optional :: displ
    real(gp), dimension(3), intent(in), optional :: dxyz
    real(wp), dimension(glr%mesh_fine%ndim), intent(out), optional :: psifscf

    integer :: i, nspinor
    real(wp), dimension(:), pointer :: subphi
    character(len = max_field_length), dimension(4) :: fwave
    type(locreg_descriptors) :: lr_
    logical :: ok
    type(f_enumerator) :: kind
    type(dictionary), pointer :: orb
    real(wp), dimension(:,:,:,:,:,:), allocatable :: psigold

    lstat = .false.

    eigenvalue = UNINITIALIZED(eigenvalue)
    orb => io_descr_get_filenames(descr, iorbp, fwave, nspinor, kind)
    if (f_err_raise(.not. associated(orb), "orbital not found, iorb = " // yaml_toa(iorbp), &
         err_id = LIBORBS_IO_FORMAT_ERROR())) return

    do i = 1, nspinor
       call f_file_exists(file = trim(descr%path)//trim(fwave(i)), exists = ok)
       if (.not. ok) return
    end do

    if (f_err_raise(array_dim(glr) * nspinor /= size(phi), &
         "wrong phi dimension, read nspinor = " // yaml_toa(nspinor), &
         err_id = LIBORBS_IO_FORMAT_ERROR())) return

    lr_ = io_descr_locreg(descr, iorbp)
    if (lr_do_reformat(lr_, glr, displ, iorbp == 1)) then
       psigold = f_malloc(grid_dim(lr_), id = 'psigold')
       do i = 1, nspinor
          call read_grid(kind, trim(descr%path)//trim(fwave(i)), &
               descr%glr, lr_, psigold, WITHOUT_KEYS .notin. orb, WITH_HEADER .in. orb)
          subphi => f_subptr(phi, from = (i - 1) * array_dim(glr) + 1, size = array_dim(glr))
          call lr_reformat(glr, lr_, psigold, subphi, shift = dxyz, &
               force = .true., w_psifscf = psifscf)
       end do
       call f_free(psigold)
    else
       do i = 1, nspinor
          subphi => f_subptr(phi, from = (i - 1) * array_dim(glr) + 1, size = array_dim(glr))
          call read_compressed(kind, trim(descr%path)//trim(fwave(i)), &
               descr%glr, lr_, subphi, WITHOUT_KEYS .notin. orb, WITH_HEADER .in. orb)
       end do
    end if
    call deallocate_locreg_descriptors(lr_)

    if (EIGEN .in. orb) eigenvalue = orb // EIGEN

    lstat = .true.
  end subroutine inplace_iorbp_glr

  function phi_indices(descr, lr, ikpt, iband, ispin, ispinor) result(phi)
    use liborbs_precisions
    use dictionaries
    use locregs
    implicit none
    type(io_descriptor), intent(in) :: descr
    real(wp), dimension(:), pointer :: phi
    integer, intent(in), optional :: ikpt, iband, ispin, ispinor
    type(locreg_descriptors), intent(out) :: lr

    type(dictionary), pointer :: onewave
    integer :: iorb, ikpt_, icur_kpt, icur_band, iband_, ispinor_
    character(4) :: ispin_
    character(max_field_length) :: icur_spin

    if (.not. associated(descr%funcs)) return

    ikpt_ = 1
    if (present(ikpt)) ikpt_ = ikpt
    ispin_ = "up"
    if (present(ispin)) then
       if (ispin == 2) ispin_ = "down"
    end if
    iband_ = 1
    if (present(iband)) iband_ = iband
    ispinor_ = 1
    if (present(ispinor)) ispinor_ = ispinor

    icur_band = 1
    iorb = 0
    onewave => dict_iter(descr%funcs)
    do while (associated(onewave))
       iorb = iorb + 1

       if (KPT .in. onewave) then
          icur_kpt = onewave // KPT // IND
       else
          icur_kpt = 1
       end if
       if (icur_kpt /= ikpt_) then
          onewave => dict_next(onewave)
          cycle
       end if

       if (SPIN .in. onewave) then
          icur_spin = onewave // SPIN
       else
          icur_spin = "up"
       end if
       if (trim(icur_spin) /= trim(ispin_)) then
          onewave => dict_next(onewave)
          cycle
       end if

       if (icur_band == iband_) then
          phi => phi_iorbp(descr, iorb, lr, ispinor_)
          return
       end if

       icur_band = icur_band + 1
       onewave => dict_next(onewave)
    end do
  end function phi_indices

  function phig_iorbp(descr, iorbp, ispinor, lr) result(phig)
    use liborbs_precisions
    use liborbs_errors
    use dictionaries
    use locregs
    use f_utils
    use dynamic_memory
    use yaml_strings
    use at_domain
    implicit none
    type(io_descriptor), intent(in) :: descr
    integer, intent(in) :: iorbp, ispinor
    real(wp), dimension(:,:,:,:,:,:), pointer :: phig
    type(locreg_descriptors), intent(out), optional :: lr

    integer :: nspinor
    character(len = max_field_length), dimension(4) :: fwave
    type(locreg_descriptors) :: lr_
    logical :: ok
    type(f_enumerator) :: kind
    type(dictionary), pointer :: orb

    nullify(phig)
    orb => io_descr_get_filenames(descr, iorbp, fwave, nspinor, kind)
    if (f_err_raise(.not. associated(orb), "orbital not found, iorb = " // yaml_toa(iorbp), &
         err_id = LIBORBS_IO_FORMAT_ERROR())) return

    if (f_err_raise(ispinor < 1 .or. ispinor > nspinor, "inconsistent ispinor", &
         err_id = LIBORBS_IO_FORMAT_ERROR())) return

    call f_file_exists(file = trim(descr%path)//trim(fwave(ispinor)), exists = ok)
    if (.not. ok) return

    lr_ = io_descr_locreg(descr, iorbp)

    phig = f_malloc_ptr(grid_dim(lr_), id = 'phig')
    call read_grid(kind, trim(descr%path)//trim(fwave(ispinor)), &
         descr%glr, lr_, phig, WITHOUT_KEYS .notin. orb, WITH_HEADER .in. orb)

    if (present(lr)) then
       lr = lr_
    else
       call deallocate_locreg_descriptors(lr_)
    end if
  end function phig_iorbp

  function io_descr_funcs_to_dict(descr) result(dict)
    use dictionaries
    implicit none
    type(io_descriptor), intent(in) :: descr
    type(dictionary), pointer :: dict

    call dict_init(dict)
    call dict_copy(dict, descr%funcs)
  end function io_descr_funcs_to_dict

  elemental pure function ensure_cube(filename) result(cube)
    use dictionaries
    implicit none
    character(len = max_field_length), intent(in) :: filename
    character(len = max_field_length) :: cube

    integer :: isuffix

    isuffix = index(filename, ".cube", back = .true.)
    if (isuffix <= 0) isuffix = index(filename, ".CUBE", back = .true.)
    if (isuffix > 0) then
       cube = filename
    else
       cube = trim(filename) // ".cube"
    end if
  end function ensure_cube

  subroutine io_descr_add_func(descr, filenames, kind, &
       ikpt, ispin, ilr, iat, phi, eigenvalue, lr, withLegacyHeader, &
       rxyz, iatype, nzatom, nelpsp)
    use liborbs_precisions
    use compression, only: dump_wfd_txt
    use locregs
    use dictionaries
    use f_utils
    use yaml_strings
    use dynamic_memory
    use f_precisions, only: UNINITIALIZED
    use f_enums
    use liborbs_functions
    use IObox
    implicit none
    type(io_descriptor), intent(inout) :: descr
    character(max_field_length), dimension(:), intent(in) :: filenames
    type(f_enumerator), intent(in) :: kind
    type(locreg_descriptors), intent(in), optional :: lr
    integer, intent(in), optional :: ikpt, ilr, ispin, iat
    real(wp), dimension(:), pointer, optional :: phi
    logical, intent(in), optional :: withLegacyHeader
    real(wp), intent(in), optional :: eigenvalue
    !> Used to export astruct when Cube format is used
    real(gp), dimension(:,:), intent(in), optional :: rxyz
    integer, dimension(:), intent(in), optional  :: iatype
    integer, dimension(:), intent(in), optional  :: nzatom !< of dimension ntypes
    integer, dimension(:), intent(in), optional  :: nelpsp !< of dimension ntypes

    type(dictionary), pointer :: onewave, onelr
    real(wp), dimension(:), pointer :: subphi
    integer :: i, unitwf
    type(wvf_manager) :: manager
    type(wvf_mesh_view) :: mesh

    call dict_init(onewave)
    if (size(filenames) == 1) then
       if (kind == FUNC_DAUB_BIN) then
          call set(onewave // BINFUNC, filenames(1))
       else if (kind == FUNC_DAUB_TXT) then
          call set(onewave // FUNC, filenames(1))
       end if
       if (kind == FUNC_ISF_CUBE .or. (kind .hasattr. FUNC_ISF_CUBE)) then
          call set(onewave // CUBEFUNC, ensure_cube(filenames(1)))
          call set(onewave // KEYS, "wfd_" // filenames(1))
       end if
       if (kind == FUNC_GBL_CUBE .or. (kind .hasattr. FUNC_GBL_CUBE)) then
          call set(onewave // GLRCUBEFUNC, ensure_cube(filenames(1)))
       end if
    else
       if (kind == FUNC_DAUB_BIN) then
          call set(onewave // BINFUNC, filenames)
       else if (kind == FUNC_DAUB_TXT) then
          call set(onewave // FUNC, filenames)
       end if
       if (kind == FUNC_ISF_CUBE .or. (kind .hasattr. FUNC_ISF_CUBE)) then
          call set(onewave // CUBEFUNC, ensure_cube(filenames))
          call set(onewave // KEYS, "wfd_" // filenames(1))
       end if
       if (kind == FUNC_GBL_CUBE .or. (kind .hasattr. FUNC_GBL_CUBE)) then
          call set(onewave // GLRCUBEFUNC, ensure_cube(filenames))
       end if
    end if
    if (present(withLegacyHeader)) call set(onewave // WITH_HEADER, withLegacyHeader)

    if (present(lr)) then
       call dict_init(onelr)
       call lr_merge_to_dict(onelr, lr)
       call set(onewave // LOCREG, onelr)
       if (present(phi)) then
          if (kind == FUNC_DAUB_BIN) then
             call set(onewave // LOCREG // BINKEYS, filenames(1))
          else if (kind == FUNC_DAUB_TXT) then
             call set(onewave // LOCREG // KEYS, filenames(1))
          else if (kind == FUNC_ISF_CUBE) then
             call set(onewave // LOCREG // KEYS, "wfd_" // filenames(1))
          end if
       end if
    end if

    if (present(ilr)) call set(onewave // LOCREG // IND, ilr)

    if (present(lr) .and. .not. present(phi)) then
       if (.not. associated(lr%wfd%keyglob)) then
          call set(onewave // WITHOUT_KEYS, (/ lr%wfd%nvctr_c, lr%wfd%nvctr_f /))
       end if
    end if

    if (present(iat)) call set(onewave // ON_WHICH_ATOM, iat)

    if (present(ikpt)) call set(onewave // KPT, "*KPT" // &
         adjustl(yaml_toa(ikpt, fmt = "(I3.3)")))

    if (present(ispin)) then
       if (ispin > 0) then
          call set(onewave // SPIN, "up")
       else if (ispin < 0) then
           call set(onewave // SPIN, "down")
       end if
    end if

    if (present(eigenvalue)) then
       if (eigenvalue /= UNINITIALIZED(eigenvalue)) call set(onewave // EIGEN, eigenvalue)
    end if

    if (.not. associated(descr%funcs)) call dict_init(descr%funcs)
    call add(descr%funcs, onewave)

    if (present(phi) .and. present(lr)) then
       if (associated(phi)) then
          manager = wvf_manager_new()
          unitwf = 99
          do i = 1, size(filenames)
             subphi => f_subptr(phi, from = (i - 1) * array_dim(lr) + 1, size = array_dim(lr))
             if (kind == FUNC_DAUB_BIN) then
                call f_open_file(unitwf, file = trim(descr%path) // filenames(i), binary = .true.)
                call dump_array_bin(lr, unitwf, subphi)
                call f_close(unitwf)
             else if (kind == FUNC_DAUB_TXT) then
                call f_open_file(unitwf, file = trim(descr%path) // filenames(i), binary = .false.)
                call dump_array_txt(lr, unitwf, subphi)
                call f_close(unitwf)
             end if
             if (kind == FUNC_ISF_CUBE .or. (kind .hasattr. FUNC_ISF_CUBE)) then
                mesh = wvf_view_on_daub(manager, lr, subphi)
                call dump_field(trim(descr%path) // trim(ensure_cube(filenames(i))), &
                     lr%mesh, 1, mesh%c%mem, &
                     rxyz, iatype, nzatom, nelpsp, with_avg = .false.)
                call wvf_manager_release(manager, mesh)
             else if (kind == FUNC_GBL_CUBE .or. (kind .hasattr. FUNC_GBL_CUBE)) then
                mesh = wvf_view_on_daub_glr(manager, descr%glr, lr, subphi(1))
                call dump_field(trim(descr%path) // trim(ensure_cube(filenames(i))), &
                     descr%glr%mesh, 1, mesh%c%mem, &
                     rxyz, iatype, nzatom, nelpsp, with_avg = .false.)
                call wvf_manager_release(manager, mesh)
             end if
          end do
          call wvf_deallocate_manager(manager)
          if (kind == FUNC_ISF_CUBE .or. (kind .hasattr. FUNC_ISF_CUBE)) then
             call f_open_file(unitwf, file = trim(descr%path) // "wfd_" // filenames(1), binary = .false.)
             call dump_wfd_txt(lr%wfd, unitwf)
             call f_close(unitwf)
          end if
       end if
    end if
  end subroutine io_descr_add_func

end module liborbs_io
