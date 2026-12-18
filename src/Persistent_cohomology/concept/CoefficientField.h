/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Clément Maria
 *
 *    Copyright (C) 2014 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

/** \brief Concept describing the requirements for a class to represent
 * a field of coefficients to compute persistent homology.
 */
struct CoefficientField {
  /** \brief Type of element of the field. Must be signed. Must support `operator/=`, `operator!=`, `operator<` and
   * `operator<<`. Must be Assignable. */
  typedef unspecified Element;

  /** Default constructible. */
  CoefficientField();

  void init(Element charac);
  void init(Element charac_min, Element charac_max);

  /** Return the characteristic of the field. */
  Element characteristic();
  /** Return the element 1 of the field. */
  Element multiplicative_identity();
  /** Returns the element which is 1 modulo the characteristics dividing the given product and 0 modulo the other. */
  Element multiplicative_identity(Element P);
  /** Return the element 0 of the field. */
  Element additive_identity();

  /** x + y */
  Element plus_equal(Element x, Element y);
  /** x + w * y */
  Element plus_times_equal(Element x, Element y, Element w);
  /** x * y */
  Element times(Element x, Element y);
  /** -x * y */
  Element times_minus(Element x, Element y);
  /** inverse of @p x, restricted to the characteristics dividing @p QS, together
   * with the product of the characteristics for which @p x is invertible */
  std::pair<Element,Element> inverse(Element x, Element QS);

  /** */
  //... inverse()
};