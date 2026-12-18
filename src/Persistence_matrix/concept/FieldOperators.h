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
 * @file FieldOperators.h
 * @author Hannah Schreiber
 * @brief Contains the concept for the matrix field operators.
 */

namespace Gudhi {
namespace persistence_matrix {

/**
 * @ingroup persistence_matrix
 *
 * @brief Concept of the field operator classes needed for the class @ref Gudhi::persistence_matrix::Matrix "Matrix".
 *
 * Implementations of this concept are @ref Gudhi::persistence_fields::Zp_field_operators,
 * @ref Gudhi::persistence_fields::Z2_field_operators,
 * @ref Gudhi::persistence_fields::Multi_field_operators and
 * @ref Gudhi::persistence_fields::Multi_field_operators_with_small_characteristics.
 */
class FieldOperators {
 public:
  /**
   * @brief Type for the elements in the field. If column compression is used, should not be wider than
   * std::uint64_t as the assumption is used in the hashing method.
   */
  using Element = unspecified;
  using Characteristic = unspecified;      /**< Type for the field characteristic. */
  using Prepared_multiplier = unspecified; /**< For multiplication optimization, see @ref prepare_multiplier. */

  /**
   * @brief Indicates the value of the characteristic when not initialized.
   */
  inline static const Characteristic nullCharacteristic;

  /**
   * @brief Default constructor setting the characteristic to 0.
   * The characteristic should later be properly initialized with @ref set_characteristic.
   * Are also necessary: copy and move constructor, as well as copy and move assignment.
   */
  FieldOperators();
  /**
   * @brief Only necessary for non-multi-fields. If a characteristic different from @ref nullCharacteristic is given,
   * initializes the field with it. The characteristic can later be changed again or initialized with
   * @ref set_characteristic.
   *
   * @param characteristic Prime number corresponding to the desired characteristic of the field.
   */
  FieldOperators(Characteristic characteristic);

  /**
   * @brief Sets the characteristic of the field. Can eventually be omitted if the characteristic of the class
   * is fixed.
   *
   * @param characteristic Prime number corresponding to the desired characteristic of the field.
   */
  void set_characteristic(const Characteristic& characteristic);
  /**
   * @brief Only for multi-fields. Initializes the field operator to to all prime numbers in the given interval.
   * 
   * @param min Begining value (included) of the interval to search the primes in. Has to be smaller the `max`.
   * @param max End value (included) of the interval to search the primes in. Has to be greater than `min`.
   * @exception std::invalid_argument Throws if no positive prime could be found in the given interval.
   */
  void set_characteristic(int min, int max);

  /**
   * @brief Returns the current characteristic.
   */
  const Characteristic& get_characteristic() const;

  /**
   * @brief Returns the value of an integer in the field.
   * That is the positive value of the integer modulo the current characteristic.
   *
   * @tparam Integer_type A native integer type: int, unsigned int, long int, bool, etc.
   * @param e Integer to return the value from.
   * @return @p e modulo the current characteristic, such that the result is positive.
   */
  template <typename Integer_type>
  Element get_value(Integer_type e) const;

  /**
   * @brief Stores in the first element the sum of two given elements in the field, that is
   * `(e1 + e2) % characteristic`, such that the result is positive.
   * Can assume that \f$ 0 \leq e_1, e_2 < charac \f$.
   *
   * @param e1 First element.
   * @param e2 Second element.
   */
  void add_inplace_reduced(Element& e1, const Element& e2) const;

  /**
   * @brief Stores in the first element the multiplication of two given elements in the field,
   * that is `(e1 * e2) % characteristic`, such that the result is positive.
   * Can assume that \f$ 0 \leq e_1, e_2 < charac \f$.
   */
  void multiply_inplace_reduced(Element& e1, const Element& e2) const;

  // Note: as we already ask for multiply_inplace_reduced, we could remove this one and make the copy ourself
  /**
   * @brief Returns the multiplication of two given elements in the field,
   * that is `(e1 * e2) % characteristic`, such that the result is positive.
   * Can assume that \f$ 0 \leq e_1, e_2 < charac \f$.
   */
  Element multiply_reduced(const Element& e1, const Element& e2) const;

  /**
   * @brief Stores in the first element the substraction of two given elements in the field,
   * that is `(e1 - e2) % characteristic`, such that the result is positive.
   * Can assume that \f$ 0 \leq e_1, e_2 < charac \f$.
   */
  void subtract_inplace_front_reduced(Element& e1, const Element& e2) const;

  /**
   * @brief Optional for fields with at least 64 bits element types and
   * with @ref Gudhi::persistence_matrix::Matrix "Matrix"'s `is_z2` option at false.
   * Returns an object containing some preprocessing for a sequence of multiplications of several elements by a same
   * value to simplify the operation. Usually used when a whole column has to be multiplied by a scalar.
   * If this method exists, then complementary methods @ref multiply_prepared and @ref multiply_and_add_prepared
   * also have to exist.
   *
   * @param w Common value to multiply.
   */
  Prepared_multiplier prepare_multiplier(const Element& w) const;

  /**
   * @brief Optional for fields with at least 64 bits element types and
   * with @ref Gudhi::persistence_matrix::Matrix "Matrix"'s `is_z2` option at false.
   * Multiplies the element @p x with the argument @p w of @ref prepare_multiplier.
   */
  Element multiply_prepared(const Element& x, const Prepared_multiplier& prep) const;

  /**
   * @brief Optional for fields with at least 64 bits element types and
   * with @ref Gudhi::persistence_matrix::Matrix "Matrix"'s `is_z2` option at false.
   * Multiplies the element @p x with the argument @p w of @ref prepare_multiplier and then adds @p a.
   */
  Element multiply_and_add_prepared(Element x, const Prepared_multiplier& prep, Element a) const;

  /**
   * @brief Returns the inverse of the given element in the field. Can assume that \f$ 0 \leq e < charac \f$.
   */
  Element get_inverse_reduced(const Element& e) const;

  /**
   * @brief Returns the opposite of the given element in the field. Can assume that \f$ 0 \leq e < charac \f$.
   */
  Element get_opposite_reduced(Element e) const;

  /**
   * @brief Returns the additive identity of the field.
   */
  static const Element& get_additive_identity();
  /**
   * @brief Returns the multiplicative identity of the field.
   */
  static const Element& get_multiplicative_identity();

  /**
   * @brief Swap operator.
   */
  friend void swap(FieldOperators& f1, FieldOperators& f2);
};

}  // namespace persistence_matrix
}  // namespace Gudhi
