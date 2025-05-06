///@file
///    Simple scope guard
///@author
///    Copyright (C) 2025 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .

#ifndef SCOPE_GUARD_20250506_HPP
#define SCOPE_GUARD_20250506_HPP

#include <utility>

template <typename F> class scope_guard {
  public:
    [[nodiscard]] scope_guard(F &&cleanup) : cleanup_{std::move(cleanup)} {}
    ~scope_guard() noexcept { cleanup_(); }

    scope_guard(scope_guard const &other) = delete;
    scope_guard(scope_guard &&other) = delete;
    scope_guard &operator=(scope_guard const &other) = delete;
    scope_guard &operator=(scope_guard &&other) = delete;

  private:
    F cleanup_;
};

#endif // SCOPE_GUARD_20250506_HPP
