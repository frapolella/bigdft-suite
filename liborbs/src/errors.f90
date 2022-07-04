module liborbs_errors
  use dictionaries, only: f_err_raise, f_err_throw, f_err_check, f_err_pop, f_err_open_try, f_err_close_try
  use yaml_strings, only: yaml_toa, operator(//), operator(+)
  use f_utils, only: f_assert

  implicit none

  public

  integer, private, save :: COMPRESSION_ERROR = 0

  public :: LIBORBS_COMPRESSION_ERROR
  
contains

  function LIBORBS_COMPRESSION_ERROR()
    use dictionaries
    implicit none
    integer :: LIBORBS_COMPRESSION_ERROR

    if (COMPRESSION_ERROR == 0) then
       call f_err_define('LIBORBS_COMPRESSION_ERROR',&
            'data compression for real space grids',&
            COMPRESSION_ERROR)
    end if
    LIBORBS_COMPRESSION_ERROR = COMPRESSION_ERROR
  end function LIBORBS_COMPRESSION_ERROR

end module liborbs_errors
