module liborbs_profiling
  use time_profiling, only: f_timing, TIMING_UNINITIALIZED
  use dynamic_memory, only: f_routine, f_release_routine, f_malloc_dump_status
  implicit none

  public

  integer, private, save :: CONVOL_QUARTIC_ID = TIMING_UNINITIALIZED

contains

  function CONVOL_QUARTIC_CAT() result(cat_id)
    use time_profiling, only: f_timing_category
    implicit none
    integer :: cat_id

    if (CONVOL_QUARTIC_ID == TIMING_UNINITIALIZED) then
       call f_timing_category('convolQuartic','Convolutions' ,'No OpenCL', &
            CONVOL_QUARTIC_ID)
    end if
    cat_id = CONVOL_QUARTIC_ID
  end function CONVOL_QUARTIC_CAT

end module liborbs_profiling
