/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Hannah Schreiber
 *
 *    Copyright (C) 2022 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

/**
 * @file Zp_field_shared.h
 * @author Hannah Schreiber
 * @brief Contains the @ref Gudhi::persistence_fields::Shared_Zp_field_element class.
 */

#ifndef GUDHI_MATRIX_FIELD_ZP_VAR_H_
#define GUDHI_MATRIX_FIELD_ZP_VAR_H_

#include <utility>  // std::swap

#include <gudhi/Fields/Zp_field_operators.h>

namespace Gudhi {
namespace persistence_fields {

/**
 * @class Shared_Zp_field_element Zp_field_shared.h gudhi/Fields/Zp_field_shared.h
 * @ingroup persistence_fields
 *
 * @brief Class representing an element of the \f$ \mathbb{F}_p \f$ field for any prime number \f$ p \f$.
 * If each instantiation of the class can represent another element, they all share the same characteristics.
 * That is if the characteristics are set for one, they will be set for all the others. The characteristics can
 * be set before instantiating the elements with the static @ref Shared_Zp_field_element::initialize method.
 *
 * @note The operators of the class are held by a static data member, which is initialized dynamically, in an
 * unspecified order relative to the other objects with static storage duration. Therefore, the elements and the
 * `initialize` method must not be used before the beginning of `main`. The characteristics have to be set with
 * `initialize` before any other use of the elements. In debug mode, forgetting this throws an exception instead of
 * silently returning wrong values.
 *
 * @tparam Unsigned_integer_type A native unsigned integer type of at most 64 bits (`bool` excluded), for example
 * `std::uint8_t`, `std::uint32_t` or `std::uint64_t`. Will be used as the field element type. The characteristic has
 * to be strictly smaller than \f$ 2^{b-1} \f$ where \f$ b \f$ is the number of bits of the type.
 */
template <typename Unsigned_integer_type = unsigned int,
          class = std::enable_if_t<std::is_unsigned_v<Unsigned_integer_type> > >
class Shared_Zp_field_element {
 public:
  using Op = Zp_field_operators<Unsigned_integer_type>;
  using Element = typename Op::Element;               /**< Type for the elements in the field. */
  using Characteristic = typename Op::Characteristic; /**< Type for the field characteristic. */
  template <class T>
  using isInteger = std::enable_if_t<std::is_integral_v<T> >;

  /**
   * @brief Default constructor. Sets the element to 0.
   */
  Shared_Zp_field_element() : element_(0) {}

  /**
   * @brief Constructor setting the element to the given value.
   *
   * @tparam Integer_type A native integer type. Should be able to contain the characteristic if signed.
   * @param element Value of the element.
   */
  template <typename Integer_type, class = isInteger<Integer_type> >
  Shared_Zp_field_element(Integer_type element) : element_(op_.get_value(element)) {}

  /**
   * @brief Copy constructor.
   *
   * @param toCopy Element to copy.
   */
  Shared_Zp_field_element(const Shared_Zp_field_element& toCopy) = default;

  /**
   * @brief Move constructor.
   *
   * @param toMove Element to move.
   */
  Shared_Zp_field_element(Shared_Zp_field_element&& toMove) noexcept : element_(std::exchange(toMove.element_, 0)) {}

  ~Shared_Zp_field_element() = default;

  /**
   * @brief Initialize the field to the given characteristic.
   * Should be called first before constructing the field elements.
   *
   * @param characteristic Characteristic of the field. A positive prime number.
   */
  static void initialize(Characteristic characteristic) { op_.set_characteristic(characteristic); }

  /**
   * @brief operator+=
   */
  friend void operator+=(Shared_Zp_field_element& f1, Shared_Zp_field_element const& f2) {
    op_.add_inplace_reduced(f1.element_, f2.element_);
  }

  /**
   * @brief operator+
   */
  friend Shared_Zp_field_element operator+(Shared_Zp_field_element f1, Shared_Zp_field_element const& f2) {
    f1 += f2;
    return f1;
  }

  /**
   * @brief operator+=
   *
   * @tparam Integer_type A native integer type. Should be able to contain the characteristic if signed.
   */
  template <typename Integer_type, class = isInteger<Integer_type> >
  friend void operator+=(Shared_Zp_field_element& f, const Integer_type& v) {
    op_.add_inplace_reduced(f.element_, op_.get_value(v));
  }

  /**
   * @brief operator+
   *
   * @tparam Integer_type A native integer type. Should be able to contain the characteristic if signed.
   */
  template <typename Integer_type, class = isInteger<Integer_type> >
  friend Shared_Zp_field_element operator+(Shared_Zp_field_element f, const Integer_type& v) {
    f += v;
    return f;
  }

  /**
   * @brief operator+
   *
   * @tparam Integer_type A native integer type. Should be able to contain the characteristic if signed.
   */
  template <typename Integer_type, class = isInteger<Integer_type> >
  friend Integer_type operator+(const Integer_type& v, Shared_Zp_field_element f) {
    f += v;
    return f.element_;
  }

  /**
   * @brief operator-=
   */
  friend void operator-=(Shared_Zp_field_element& f1, Shared_Zp_field_element const& f2) {
    op_.subtract_inplace_front_reduced(f1.element_, f2.element_);
  }

  /**
   * @brief operator-
   */
  friend Shared_Zp_field_element operator-(Shared_Zp_field_element f1, Shared_Zp_field_element const& f2) {
    f1 -= f2;
    return f1;
  }

  /**
   * @brief operator-=
   *
   * @tparam Integer_type A native integer type. Should be able to contain the characteristic if signed.
   */
  template <typename Integer_type, class = isInteger<Integer_type> >
  friend void operator-=(Shared_Zp_field_element& f, const Integer_type& v) {
    op_.subtract_inplace_front_reduced(f.element_, op_.get_value(v));
  }

  /**
   * @brief operator-
   *
   * @tparam Integer_type A native integer type. Should be able to contain the characteristic if signed.
   */
  template <typename Integer_type, class = isInteger<Integer_type> >
  friend Shared_Zp_field_element operator-(Shared_Zp_field_element f, const Integer_type& v) {
    f -= v;
    return f;
  }

  /**
   * @brief operator-
   *
   * @tparam Integer_type A native integer type. Should be able to contain the characteristic if signed.
   */
  template <typename Integer_type, class = isInteger<Integer_type> >
  friend Integer_type operator-(const Integer_type& v, const Shared_Zp_field_element& f) {
    return op_.subtract_reduced(op_.get_value(v), f.element_);
  }

  /**
   * @brief operator*=
   */
  friend void operator*=(Shared_Zp_field_element& f1, Shared_Zp_field_element const& f2) {
    op_.multiply_inplace_reduced(f1.element_, f2.element_);
  }

  /**
   * @brief operator*
   */
  friend Shared_Zp_field_element operator*(Shared_Zp_field_element f1, Shared_Zp_field_element const& f2) {
    f1 *= f2;
    return f1;
  }

  /**
   * @brief operator*=
   *
   * @tparam Integer_type A native integer type. Should be able to contain the characteristic if signed.
   */
  template <typename Integer_type, class = isInteger<Integer_type> >
  friend void operator*=(Shared_Zp_field_element& f, const Integer_type& v) {
    op_.multiply_inplace_reduced(f.element_, op_.get_value(v));
  }

  /**
   * @brief operator*
   *
   * @tparam Integer_type A native integer type. Should be able to contain the characteristic if signed.
   */
  template <typename Integer_type, class = isInteger<Integer_type> >
  friend Shared_Zp_field_element operator*(Shared_Zp_field_element f, const Integer_type& v) {
    f *= v;
    return f;
  }

  /**
   * @brief operator*
   *
   * @tparam Integer_type A native integer type. Should be able to contain the characteristic if signed.
   */
  template <typename Integer_type, class = isInteger<Integer_type> >
  friend Integer_type operator*(const Integer_type& v, Shared_Zp_field_element f) {
    f *= v;
    return f.element_;
  }

  /**
   * @brief operator==
   */
  friend bool operator==(const Shared_Zp_field_element& f1, const Shared_Zp_field_element& f2) {
    return f1.element_ == f2.element_;
  }

  /**
   * @brief operator==
   *
   * @tparam Integer_type A native integer type. Should be able to contain the characteristic if signed.
   */
  template <typename Integer_type, class = isInteger<Integer_type> >
  friend bool operator==(const Integer_type v, const Shared_Zp_field_element& f) {
    return op_.get_value(v) == f.element_;
  }

  /**
   * @brief operator==
   *
   * @tparam Integer_type A native integer type. Should be able to contain the characteristic if signed.
   */
  template <typename Integer_type, class = isInteger<Integer_type> >
  friend bool operator==(const Shared_Zp_field_element& f, const Integer_type v) {
    return op_.get_value(v) == f.element_;
  }

  /**
   * @brief operator!=
   */
  friend bool operator!=(const Shared_Zp_field_element& f1, const Shared_Zp_field_element& f2) { return !(f1 == f2); }

  /**
   * @brief operator!=
   *
   * @tparam Integer_type A native integer type. Should be able to contain the characteristic if signed.
   */
  template <typename Integer_type, class = isInteger<Integer_type> >
  friend bool operator!=(const Integer_type v, const Shared_Zp_field_element& f) {
    return !(v == f);
  }

  /**
   * @brief operator!=
   *
   * @tparam Integer_type A native integer type. Should be able to contain the characteristic if signed.
   */
  template <typename Integer_type, class = isInteger<Integer_type> >
  friend bool operator!=(const Shared_Zp_field_element& f, const Integer_type v) {
    return !(v == f);
  }

  /**
   * @brief Copy assign operator.
   */
  Shared_Zp_field_element& operator=(const Shared_Zp_field_element& other) = default;

  /**
   * @brief Move assign operator.
   */
  Shared_Zp_field_element& operator=(Shared_Zp_field_element&& other) noexcept {
    if (this == &other) return *this;

    element_ = std::exchange(other.element_, 0);
    return *this;
  }

  /**
   * @brief Assign operator.
   *
   * @tparam Integer_type A native integer type. Should be able to contain the characteristic if signed.
   */
  template <typename Integer_type, class = isInteger<Integer_type> >
  Shared_Zp_field_element& operator=(const Integer_type& value) {
    element_ = op_.get_value(value);
    return *this;
  }

  /**
   * @brief Swap operator.
   */
  friend void swap(Shared_Zp_field_element& f1, Shared_Zp_field_element& f2) noexcept {
    std::swap(f1.element_, f2.element_);
  }

  /**
   * @brief Casts the element into its own unsigned integer type (without loss, whatever the size of the type is).
   */
  operator Unsigned_integer_type() const { return element_; }

  /**
   * @brief Returns the opposite of the element.
   */
  [[nodiscard]] Shared_Zp_field_element get_opposite() const { return op_.get_opposite_reduced(element_); }

  /**
   * @brief Returns the inverse of the element.
   */
  [[nodiscard]] Shared_Zp_field_element get_inverse() const { return op_.get_inverse_reduced(element_); }

  /**
   * @brief For interface purposes with multi-fields. Returns the inverse together with the second argument.
   *
   * @param productOfCharacteristics Some value.
   * @return Pair whose first element is the inverse and the second element is @p productOfCharacteristics.
   */
  [[nodiscard]] std::pair<Shared_Zp_field_element, Characteristic> get_partial_inverse(
      Characteristic productOfCharacteristics) const {
    return op_.get_partial_inverse_reduced(element_, productOfCharacteristics);
  }

  /**
   * @brief Returns the additive identity of the field.
   *
   * @return 0.
   */
  static Shared_Zp_field_element get_additive_identity() { return {Op::get_additive_identity()}; }

  /**
   * @brief Returns the multiplicative identity of the field.
   *
   * @return 1.
   */
  static Shared_Zp_field_element get_multiplicative_identity() { return {Op::get_multiplicative_identity()}; }

  /**
   * @brief For interface purposes with multi-fields. Returns the multiplicative identity of the field.
   *
   * @param productOfCharacteristics Some value.
   * @return 1.
   */
  static Shared_Zp_field_element get_partial_multiplicative_identity(Characteristic productOfCharacteristics) {
    return Op::get_partial_multiplicative_identity(productOfCharacteristics);
  }

  /**
   * @brief Returns the current characteristic.
   *
   * @return The value of the current characteristic.
   */
  static Characteristic get_characteristic() { return op_.get_characteristic(); }

  /**
   * @brief Returns the value of the element.
   *
   * @return Value of the element.
   */
  Element get_value() const { return element_; }

 private:
  Element element_; /**< Field element. */
  static inline Op op_;
};

}  // namespace persistence_fields
}  // namespace Gudhi

#endif  // GUDHI_MATRIX_FIELD_ZP_VAR_H_