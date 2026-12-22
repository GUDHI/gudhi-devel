/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Hannah Schreiber
 *
 *    Copyright (C) 2024 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

/**
 * @file column_utilities.h
 * @author Hannah Schreiber
 * @brief Contains helper methods for column addition and column hasher.
 */

#ifndef PM_COLUMN_UTILITIES_H
#define PM_COLUMN_UTILITIES_H

#include <cstddef>
#include <stdexcept>

#ifdef PM_GMP_FOUND
#include <gmpxx.h>
#endif

#include <gudhi/Debug_utils.h>
#include <gudhi/persistence_matrix_options.h>

namespace Gudhi {
namespace persistence_matrix {
namespace detail {

template <class Entry, typename Entry_iterator>
inline Entry* _get_entry(const Entry_iterator& itTarget)
{
  if constexpr (Entry::Master::Option_list::column_type == Column_types::INTRUSIVE_LIST ||
                Entry::Master::Option_list::column_type == Column_types::INTRUSIVE_SET) {
    return &*itTarget;
  } else {
    return *itTarget;
  }
}

// works only for ordered columns
template <class Column, class Entry_iterator, typename F1, typename F2, typename F3, typename F4>
inline void _generic_merge_entry_to_column(Column& targetColumn,
                                           Entry_iterator& itSource,
                                           typename Column::Column_support::iterator& itTarget,
                                           F1&& process_target,
                                           F2&& process_source,
                                           [[maybe_unused]] F3&& update_target1,
                                           [[maybe_unused]] F4&& update_target2,
                                           bool& pivotIsZeroed)
{
  typename Column::Entry* targetEntry = _get_entry<typename Column::Entry>(itTarget);

  if (targetEntry->get_row_index() < itSource->get_row_index()) {
    std::forward<F1>(process_target)(itTarget);
  } else if (targetEntry->get_row_index() > itSource->get_row_index()) {
    std::forward<F2>(process_source)(itSource, itTarget);
    ++itSource;
  } else {
    if constexpr (Column::Master::Option_list::is_z2) {
      //_multiply_*_and_add never enters here so not treated
      if constexpr (Column::Master::isNonBasic && !Column::Master::Option_list::is_of_boundary_type) {
        if (targetEntry->get_row_index() == targetColumn.get_pivot()) pivotIsZeroed = true;
      }
      targetColumn._delete_entry(itTarget);
    } else {
      std::forward<F3>(update_target1)(targetEntry->get_element(), itSource);
      if (targetEntry->get_element() == Column::Field_operators::get_additive_identity()) {
        if constexpr (Column::Master::isNonBasic && !Column::Master::Option_list::is_of_boundary_type) {
          if (targetEntry->get_row_index() == targetColumn.get_pivot()) pivotIsZeroed = true;
        }
        targetColumn._delete_entry(itTarget);
      } else {
        std::forward<F4>(update_target2)(targetEntry);
        if constexpr (Column::Master::Option_list::has_row_access) targetColumn.update_entry(*targetEntry);
        ++itTarget;
      }
    }
    ++itSource;
  }
}

// works only for ordered columns
template <class Column, class Entry_range, typename F1, typename F2, typename F3, typename F4, typename F5>
inline bool _generic_add_to_column(const Entry_range& source,
                                   Column& targetColumn,
                                   F1&& process_target,
                                   F2&& process_source,
                                   F3&& update_target1,
                                   F4&& update_target2,
                                   F5&& finish_target)
{
  bool pivotIsZeroed = false;

  auto& target = targetColumn.column_;
  auto itTarget = target.begin();
  auto itSource = source.begin();
  while (itTarget != target.end() && itSource != source.end()) {
    GUDHI_CHECK(itSource->get_element() != Column::Field_operators::get_additive_identity(),
                std::invalid_argument("Source column should not have zero entries."));
    _generic_merge_entry_to_column(targetColumn,
                                   itSource,
                                   itTarget,
                                   std::forward<F1>(process_target),
                                   std::forward<F2>(process_source),
                                   std::forward<F3>(update_target1),
                                   std::forward<F4>(update_target2),
                                   pivotIsZeroed);
  }

  std::forward<F5>(finish_target)(itTarget);

  while (itSource != source.end()) {
    std::forward<F2>(process_source)(itSource, target.end());
    ++itSource;
  }

  return pivotIsZeroed;
}

template <class Column, class Entry_range>
inline bool _add_to_column(const Entry_range& source, Column& targetColumn)
{
  return _generic_add_to_column(
      source,
      targetColumn,
      [&](typename Column::Column_support::iterator& itTarget) { ++itTarget; },
      [&](typename Entry_range::const_iterator& itSource, const typename Column::Column_support::iterator& itTarget) {
        targetColumn._insert_entry(itTarget, itSource->get_row_index(), itSource->get_element());
      },
      [&](typename Column::Field_element& targetElement, typename Entry_range::const_iterator& itSource) {
        if constexpr (!Column::Master::Option_list::is_z2)
          targetColumn.operators_->add_inplace_reduced(targetElement, itSource->get_element());
      },
      [&]([[maybe_unused]] typename Column::Entry* entryTarget) {},
      [&]([[maybe_unused]] typename Column::Column_support::iterator& itTarget) {});
}

template <class Column, class Entry_range>
inline bool _multiply_target_and_add_to_column(const typename Column::Field_element& val,
                                               const Entry_range& source,
                                               Column& targetColumn)
{
  if (val == Column::Field_operators::get_additive_identity()) {
    if constexpr (Column::Master::isNonBasic && !Column::Master::Option_list::is_of_boundary_type) {
      // this would not only mess up the base, but also the pivots stored.
      throw std::invalid_argument("A chain column should not be multiplied by 0.");
    } else {
      targetColumn.clear();
      return _add_to_column(source, targetColumn);
    }
  }

  if (val == Column::Field_operators::get_multiplicative_identity()) {
    return _add_to_column(source, targetColumn);
  }

  if constexpr (!Column::Master::Option_list::is_z2) {
    auto& operators = *targetColumn.operators_;
    auto prep = Column::Master::prepare_multiplier(val, operators);
    auto remove_if_zero_and_advance = [&](typename Column::Column_support::iterator& itTarget) {
      typename Column::Entry* targetEntry = _get_entry<typename Column::Entry>(itTarget);
      targetEntry->get_element() = Column::Master::multiply_prepared(targetEntry->get_element(), prep, operators);
      if (targetEntry->get_element() == Column::Field_operators::get_additive_identity()) {
        if constexpr (Column::Master::isNonBasic && !Column::Master::Option_list::is_of_boundary_type) {
          throw std::invalid_argument("Invalid operation for Chain matrices.");
        } else {
          targetColumn._delete_entry(itTarget);
        }
      } else {
        // targetColumn.RA_opt::update_entry(*itTarget) produces an internal compiler error
        // even though it works in _generic_add_to_column... Probably because of the lambda.
        if constexpr (Column::Master::Option_list::has_row_access) targetColumn.update_entry(*targetEntry);
        ++itTarget;
      }
    };
    return _generic_add_to_column(
        source, targetColumn,
        remove_if_zero_and_advance,
        [&](typename Entry_range::const_iterator& itSource, const typename Column::Column_support::iterator& itTarget) {
          targetColumn._insert_entry(itTarget, itSource->get_row_index(), itSource->get_element());
        },
        [&](typename Column::Field_element& targetElement, typename Entry_range::const_iterator& itSource) {
          targetElement =
              Column::Master::multiply_and_add_prepared(targetElement, prep, itSource->get_element(), operators);
        },
        [&]([[maybe_unused]] typename Column::Entry* entryTarget) {},
        [&](typename Column::Column_support::iterator& itTarget) {
          while (itTarget != targetColumn.column_.end()) {
            remove_if_zero_and_advance(itTarget);
          }
        });
  } else {
    return false;  // we should never arrive here, just to suppress the warning
  }
}

template <class Column, class Entry_range>
inline bool _multiply_source_and_add_to_column(const typename Column::Field_element& val,
                                               const Entry_range& source,
                                               Column& targetColumn)
{
  if (val == Column::Field_operators::get_additive_identity()) {
    return false;
  }

  if (val == Column::Field_operators::get_multiplicative_identity()) {
    return _add_to_column(source, targetColumn);
  }

  if constexpr (!Column::Master::Option_list::is_z2) {
    auto& operators = *targetColumn.operators_;
    auto prep = Column::Master::prepare_multiplier(val, operators);
    return _generic_add_to_column(
        source,
        targetColumn,
        [](typename Column::Column_support::iterator& itTarget) { ++itTarget; },
        [&](typename Entry_range::const_iterator& itSource, const typename Column::Column_support::iterator& itTarget) {
          auto val = Column::Master::multiply_prepared(itSource->get_element(), prep, operators);
          if (val == Column::Field_operators::get_additive_identity()) {
            if constexpr (Column::Master::isNonBasic && !Column::Master::Option_list::is_of_boundary_type) {
              throw std::invalid_argument("Invalid operation for Chain matrices.");
            }
          } else {
            typename Column::Entry* entry = targetColumn._insert_entry(itTarget, itSource->get_row_index(), val);
            if constexpr (Column::Master::Option_list::has_row_access) targetColumn.update_entry(*entry);
          }
        },
        [&](typename Column::Field_element& targetElement, typename Entry_range::const_iterator& itSource) {
          targetElement =
              Column::Master::multiply_and_add_prepared(itSource->get_element(), prep, targetElement, operators);
        },
        [&]([[maybe_unused]] typename Column::Entry* entryTarget) {},
        []([[maybe_unused]] typename Column::Column_support::iterator& itTarget) {});
  } else {
    return false;  // we should never arrive here, just to suppress the warning
  }
}

template <class Column>
inline void _generic_multiply_column_with_scalar(Column& target, const typename Column::Field_element& val) {
  using Op = typename Column::Field_operators;
  using M = typename Column::Master;

  auto& operators = *target.operators_;
  typename Column::Field_element realVal = M::get_coefficient_value(val, &operators);

  if (realVal == Op::get_additive_identity()) {
    if constexpr (M::isNonBasic && !M::Option_list::is_of_boundary_type) {
      throw std::invalid_argument("A chain column should not be multiplied by 0.");
    } else {
      target.clear();
    }
    return;
  }

  if (realVal == Op::get_multiplicative_identity()) return;

  if constexpr (!M::Option_list::is_z2) {
    auto prep = M::prepare_multiplier(realVal, operators);
    auto it = target.column_.begin();
    while (it != target.column_.end()) {
      typename Column::Entry* entry = _get_entry<typename Column::Entry>(it);
      entry->get_element() = M::multiply_prepared(entry->get_element(), prep, operators);
      if (entry->get_element() == Op::get_additive_identity()) {
        if constexpr (M::isNonBasic && !M::Option_list::is_of_boundary_type) {
          throw std::invalid_argument("Invalid operation for Chain matrices.");
        } else {
          target._delete_entry(it);
        }
      } else {
        if constexpr (M::Option_list::has_row_access) target.update_entry(*entry);
        ++it;
      }
    }
  }
}

inline std::uint64_t _mix64(std::uint64_t x) {
  x ^= x >> 32;
  x *= 0xd6e8feb86659fd93ULL;
  x ^= x >> 32;
  return x;
}

// just casting to std::uint64_t: assuming an element will never be wider
template <class Element, class = std::enable_if_t<std::is_integral_v<Element> > >
inline std::uint64_t _hash_element(const Element& e) {
  return static_cast<std::uint64_t>(e);
}

#ifdef PM_GMP_FOUND
// Hash value of a GMP element: all the limbs are used.
inline std::uint64_t _hash_element(const mpz_class& e) {
  std::uint64_t h = 0;
  const std::size_t n = mpz_size(e.get_mpz_t());
  for (std::size_t i = 0; i < n; ++i)
    h = detail::mix64(h ^ static_cast<std::uint64_t>(mpz_getlimbn(e.get_mpz_t(), i))) + i;
  return h;
}
#endif

template <class Entry>
inline std::uint64_t _hash_entry(const Entry& entry) {
  return detail::_mix64((static_cast<std::uint64_t>(entry.get_row_index()) * 0x9e3779b97f4a7c15ULL) +
                        _hash_element(entry.get_element()));
}

// Hash value of a column whose entries are always enumerated in the same order (ie. not suited for unordered_map),
// and which contains the exact values (ie. not suited for vector and heap uncleared). The same entries in another
// order give another hash value.
template <class Entry_range>
inline std::size_t _hash_ordered_column(const Entry_range& entries) {
  std::uint64_t seed = 0;
  for (const auto& entry : entries) {
    seed ^= _hash_entry(entry) + 0x9e3779b97f4a7c15ULL + (seed << 6) + (seed >> 2);
  }
  return static_cast<std::size_t>(seed);
}

// Hash value of a column whose entries can be enumerated in any order.
template <class Entry_range>
inline std::size_t _hash_unordered_column(const Entry_range& entries) {
  std::uint64_t seed = 0;
  for (const auto& entry : entries) seed += _hash_entry(entry);
  return static_cast<std::size_t>(seed);
}

}  // namespace detail
}  // namespace persistence_matrix
}  // namespace Gudhi

#endif  // PM_COLUMN_UTILITIES_H
