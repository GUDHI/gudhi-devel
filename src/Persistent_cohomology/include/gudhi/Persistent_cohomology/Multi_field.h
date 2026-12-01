/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Clément Maria
 *
 *    Copyright (C) 2014 Inria
 *
 *    Modification(s):
 *      - 2026/11 Hannah Schreiber: Factorization with Multi_field_operators
 *      - YYYY/MM Author: Description of the modification
 */

#ifndef PERSISTENT_COHOMOLOGY_MULTI_FIELD_H_
#define PERSISTENT_COHOMOLOGY_MULTI_FIELD_H_

#include <utility>

#include <gudhi/Fields/Multi_field_operators.h>

namespace Gudhi {

namespace persistent_cohomology {

/** \brief Structure representing coefficients in a set of finite fields simultaneously
 * using the chinese remainder theorem.
 *
 * \implements CoefficientField
 * \ingroup persistent_cohomology

 * Details on the algorithms may be found in \cite boissonnat:hal-00922572
 */
class Multi_field {
 public:
  using Operator = persistence_fields::Multi_field_operators;
  using Element = Operator::Element;

  Multi_field() = default;

  /**
   * @brief Initializes the multi-field with all prime numbers in the given interval. The generation of prime numbers
   * might fail with a very small probability.
   *
   * @param min_prime Lower bound of the interval of primes.
   * @param max_prime Upper bound of the interval of primes (included).
   * @throw std::invalid_argument If the interval is not valid or contains no prime number.
   */
  void init(int min_prime, int max_prime) { op_.set_characteristic(min_prime, max_prime); }

  /** @brief Returns the additive identity \f$0_{\Bbbk}\f$ of the field.*/
  static const Element& additive_identity() { return Operator::get_additive_identity(); }

  // 1 everywhere
  /** @brief Returns the multiplicative identity \f$1_{\Bbbk}\f$ of the field.*/
  static const Element& multiplicative_identity() { return Operator::get_multiplicative_identity(); }

  /**
   * @brief Returns the element which is 1 modulo the characteristics dividing the given product and 0 modulo the
   * others, that is `R * (R^{-1} mod Q)` with `R = q / Q`.
   */
  Element multiplicative_identity(const Element& Q) { return op_.get_partial_multiplicative_identity(Q); }

  /** @brief Returns `(y * w) % characteristic`, such that the result is positive. */
  Element times(const Element& y, const Element& w) { return op_.multiply(y, w); }

  /** @brief Returns `(x + y) % characteristic`, such that the result is positive. */
  Element plus_equal(const Element& x, const Element& y) { return op_.add(x, y); }

  /** @brief Returns the characteristic of the field.*/
  [[nodiscard]] const Element& characteristic() const { return op_.get_characteristic(); }

  /**
   * @brief Returns the inverse of @p x in the multi-field, restricted to the characteristics dividing @p QS, together
   * with the product of the characteristics for which @p x is invertible. The argument @p QS is the product of the
   * characteristics which are still of interest, it is not modified. If @p x is invertible for none of them, the
   * returned inverse is 0 (the additive identity) and the returned product is 1.
   */
  std::pair<Element, Element> inverse(const Element& x, const Element& QS) { return op_.get_partial_inverse(x, QS); }

  /** @brief Returns -x * y.*/
  Element times_minus(const Element& x, const Element& y) { return op_.multiply(op_.get_opposite(x), y); }

  /** @brief Returns x + w * y*/
  Element plus_times_equal(const Element& x, const Element& y, const Element& w) {
    return op_.multiply_and_add(w, y, x);
  }

 private:
  Operator op_;
};

}  // namespace persistent_cohomology

}  // namespace Gudhi

#endif  // PERSISTENT_COHOMOLOGY_MULTI_FIELD_H_