    if (size(val) /= size(expected)) then
       if (present(label)) then
          call f_err_throw(label // ": different size, expected " // &
               trim(yaml_toa(size(expected))) // ", got " // trim(yaml_toa(size(val))))
       else
          call f_err_throw("different size, expected " // &
               trim(yaml_toa(size(expected))) // ", got " // trim(yaml_toa(size(val))))
       end if
       return
    end if
