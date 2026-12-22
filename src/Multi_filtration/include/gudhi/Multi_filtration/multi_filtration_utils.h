/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Hannah Schreiber
 *
 *    Copyright (C) 2025 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

/**
 * @private
 * @file multi_filtration_utils.h
 * @author Hannah Schreiber
 */

#ifndef GUDHI_MF_UTILS_H_
#define GUDHI_MF_UTILS_H_

#include <istream>
#include <stdexcept>
#include <type_traits>
#include <limits>
#include <cmath>

namespace Gudhi {

namespace multi_filtration {

namespace detail {

/**
 * @ingroup multi_filtration
 *
 * @private
 */
template <typename T>
class RangeTraits {
 private:
  static auto check_begin(...) -> std::false_type;
  template <typename U>
  static auto check_begin(U x) -> decltype(x.begin(), std::true_type{});

  static auto check_filtration(...) -> std::false_type;
  template <typename U>
  static auto check_filtration(U x) -> decltype(x.ensures_1_criticality(), std::true_type{});

  static auto check_storage_policy(...) -> std::false_type;
  template <typename U>
  static auto check_storage_policy(U) -> decltype(U::has_minimal_set_representation, std::true_type{});

 public:
  static constexpr bool has_begin = decltype(check_begin(std::declval<T>()))::value;
  static constexpr bool is_multi_filtration = decltype(check_filtration(std::declval<T>()))::value;
  static constexpr bool is_storage_policy = decltype(check_storage_policy(std::declval<T>()))::value;
};

/**
 * @ingroup multi_filtration
 *
 * @private
 */
template <typename T>
constexpr bool _is_nan(T val) {
  if constexpr (std::is_integral_v<T>) {
    // to avoid Windows issue which don't know how to cast integers for cmath methods
    return false;
  } else {
    return std::isnan(val);
  }
};

/**
 * @ingroup multi_filtration
 *
 * @private
 * @brief Infinity value of an entry of the filtration value.
 */
template <typename T>
constexpr const T MF_T_inf =
    std::numeric_limits<T>::has_infinity ? std::numeric_limits<T>::infinity() : std::numeric_limits<T>::max();

/**
 * @ingroup multi_filtration
 *
 * @private
 * @brief Minus infinity value of an entry of the filtration value.
 */
template <typename T>
constexpr const T MF_T_m_inf =
    std::numeric_limits<T>::has_infinity ? -std::numeric_limits<T>::infinity() : std::numeric_limits<T>::lowest();

/**
 * @ingroup multi_filtration
 *
 * @private
 * @brief Adds v1 and v2, stores the result in v1 and returns true if and only if v1 is now NaN.
 */
template <typename T>
constexpr bool _add(T &v1, T v2) {
  if (_is_nan(v1) || _is_nan(v2) || (v1 == MF_T_inf<T> && v2 == MF_T_m_inf<T>) ||
      (v1 == MF_T_m_inf<T> && v2 == MF_T_inf<T>)) {
    v1 = std::numeric_limits<T>::quiet_NaN();
    return false;
  }
  if (v1 == MF_T_inf<T> || v1 == MF_T_m_inf<T>) {
    return true;
  }
  if (v2 == MF_T_inf<T> || v2 == MF_T_m_inf<T>) {
    v1 = v2;
    return true;
  }

  v1 += v2;
  return true;
};

/**
 * @ingroup multi_filtration
 *
 * @private
 * @brief Subtracts v1 and v2, stores the result in v1 and returns true if and only if v1 is now NaN.
 */
template <typename T>
constexpr bool _subtract(T &v1, T v2) {
  return _add(v1, v2 == MF_T_inf<T> ? MF_T_m_inf<T> : (v2 == MF_T_m_inf<T> ? MF_T_inf<T> : -v2));
};

/**
 * @ingroup multi_filtration
 *
 * @private
 * @brief Multiplies v1 and v2, stores the result in v1 and returns true if and only if v1 is now NaN.
 */
template <typename T>
constexpr bool _multiply(T &v1, T v2) {
  bool v1_is_infinite = v1 == MF_T_inf<T> || v1 == MF_T_m_inf<T>;
  bool v2_is_infinite = v2 == MF_T_inf<T> || v2 == MF_T_m_inf<T>;

  if (_is_nan(v1) || _is_nan(v2) || (v1_is_infinite && v2 == 0) || (v1 == 0 && v2_is_infinite)) {
    v1 = std::numeric_limits<T>::quiet_NaN();
    return false;
  }

  if ((v1 == MF_T_inf<T> && v2 > 0) || (v1 == MF_T_m_inf<T> && v2 < 0) || (v1 < 0 && v2 == MF_T_m_inf<T>) ||
      (v1 > 0 && v2 == MF_T_inf<T>)) {
    v1 = MF_T_inf<T>;
    return true;
  }

  if ((v1 == MF_T_inf<T> && v2 < 0) || (v1 == MF_T_m_inf<T> && v2 > 0) || (v1 > 0 && v2 == MF_T_m_inf<T>) ||
      (v1 < 0 && v2 == MF_T_inf<T>)) {
    v1 = MF_T_m_inf<T>;
    return true;
  }

  v1 *= v2;
  return true;
};

/**
 * @ingroup multi_filtration
 *
 * @private
 * @brief Divides v1 and v2, stores the result in v1 and returns true if and only if v1 is now NaN.
 */
template <typename T>
constexpr bool _divide(T &v1, T v2) {
  bool v1_is_infinite = v1 == MF_T_inf<T> || v1 == MF_T_m_inf<T>;
  bool v2_is_infinite = v2 == MF_T_inf<T> || v2 == MF_T_m_inf<T>;

  if (_is_nan(v1) || _is_nan(v2) || v2 == 0 || (v1_is_infinite && v2_is_infinite)) {
    v1 = std::numeric_limits<T>::quiet_NaN();
    return false;
  }

  if (v1 == 0 || (v1_is_infinite && v2 > 0)) return true;

  if (v1_is_infinite && v2 < 0) {
    v1 = v1 == MF_T_inf<T> ? MF_T_m_inf<T> : (v1 == MF_T_m_inf<T> ? MF_T_inf<T> : -v1);
    return true;
  }

  if (v2_is_infinite) {
    v1 = 0;
    return true;
  }

  v1 /= v2;
  return true;
};

/**
 * @ingroup multi_filtration
 *
 * @private
 */
template <class T>
inline T _get_value(std::istream &stream) {
  if constexpr (std::numeric_limits<T>::has_infinity) {
    auto pos = stream.tellg();
    char first;
    stream >> first;
    if (first == 'i') {
      stream >> first;  // n
      stream >> first;  // f
      return std::numeric_limits<T>::infinity();
    }
    if (first == '-') {
      stream >> first;  // i
      if (first == 'i') {
        stream >> first;  // n
        stream >> first;  // f
        return -std::numeric_limits<T>::infinity();
      }  // else could be a negative number
    }
    if (first == 'n') {
      if constexpr (std::numeric_limits<T>::has_quiet_NaN) {
        stream >> first;  // a
        stream >> first;  // n
        return std::numeric_limits<T>::quiet_NaN();
      } else {
        throw std::invalid_argument("Wrong input stream format for value, no nan values allowed.");
      }
    }
    stream.seekg(pos, std::ios_base::beg);
  }

  T val;
  stream >> val;
  if (stream.fail()) throw std::invalid_argument("Wrong input stream format for value.");
  return val;
};

/**
 * @ingroup multi_filtration
 *
 * @private
 */
template <class StoragePolicy>
void _write_generators(std::ostream &stream, const StoragePolicy &f, typename StoragePolicy::size_type numGen,
                       typename StoragePolicy::size_type numParam) {
  using size_type = typename StoragePolicy::size_type;
  for (size_type g = 0; g < numGen; ++g) {
    stream << "[";
    for (size_type p = 0; p < numParam; ++p) {
      stream << f(g, p);
      if (p < numParam - 1) stream << ", ";
    }
    stream << "]";
    if (g < numGen - 1) stream << "; ";
  }
}

/**
 * @ingroup multi_filtration
 *
 * @private
 */
template <class StoragePolicy, class F>
std::ostream &_write_filtration_value(std::ostream &stream, const StoragePolicy &f, F&& write_generators) {
  using size_type = typename StoragePolicy::size_type;
  const size_type numGen = f.num_generators();
  const size_type numParam = f.num_parameters();

  stream << "( k = " << numGen << " ) ( p = " << numParam << " ) [ ";
  std::forward<F>(write_generators)(stream, f, numGen, numParam);
  stream << " ]";

  return stream;
}

/**
 * @ingroup multi_filtration
 *
 * @private
 */
template <class StoragePolicy>
void _read_generators(std::istream &stream, StoragePolicy &f, typename StoragePolicy::size_type numGen,
                               typename StoragePolicy::size_type numParam) {
  using size_type = typename StoragePolicy::size_type;
  using value_type = typename StoragePolicy::value_type;

  if (numGen == 0) return;
  char delimiter;
  for (size_type g = 0; g < numGen; ++g) {
    stream >> delimiter;  // [
    for (size_type p = 0; p < numParam; ++p) {
      f(g, p) = detail::_get_value<value_type>(stream);
      if (!stream.good())
        throw std::invalid_argument("Invalid incoming stream format for Multi_parameter_filtration_value.");
      if (p < numParam - 1) stream >> delimiter;  // ,
    }
    stream >> delimiter;  // ]
    if (g < numGen - 1) stream >> delimiter;  // ;
  }
}

/**
 * @ingroup multi_filtration
 *
 * @private
 */
template <class StoragePolicy, class F>
std::istream &_read_filtration_value(std::istream &stream, StoragePolicy &f, F &&read_generators) {
  using size_type = typename StoragePolicy::size_type;
  size_type numGen;
  size_type numParam;
  char delimiter;
  stream >> delimiter;  // (
  stream >> delimiter;  // k
  stream >> delimiter;  // =
  if (delimiter != '=')
    throw std::invalid_argument("Invalid incoming stream format for Multi_parameter_filtration_value.");
  stream >> numGen;
  if (!stream.good())
    throw std::invalid_argument("Invalid incoming stream format for Multi_parameter_filtration_value.");
  stream >> delimiter;  // )
  stream >> delimiter;  // (
  stream >> delimiter;  // p
  stream >> delimiter;  // =
  stream >> numParam;
  if (!stream.good())
    throw std::invalid_argument("Invalid incoming stream format for Multi_parameter_filtration_value.");
  f = StoragePolicy(numParam, 0);
  f.set_num_generators(numGen, 0);
  stream >> delimiter;  // )
  stream >> delimiter;  // [
  if (delimiter != '[')
    throw std::invalid_argument("Invalid incoming stream format for Multi_parameter_filtration_value.");
  std::forward<F>(read_generators)(stream, f, numGen, numParam);
  stream >> delimiter;  // ]
  if (delimiter != ']')
    throw std::invalid_argument("Invalid incoming stream format for Multi_parameter_filtration_value.");

  return stream;
}

}  // namespace detail

}  // namespace multi_filtration

}  // namespace Gudhi

#endif  // GUDHI_MF_UTILS_H_
