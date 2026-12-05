/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Hannah Schreiber
 *
 *    Copyright (C) 2022 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE "persistence_matrix"
#include <boost/test/unit_test.hpp>

#include "gudhi/Fields/Z2_field_element.h"
#include "gudhi/Fields/Zp_field_element.h"
#include "gudhi/Fields/Zp_field_shared.h"
#include "gudhi/Fields/Multi_field_element_small.h"
#include "gudhi/Fields/Multi_field_small_shared.h"
#ifdef PM_GMP_FOUND
#include "gudhi/Fields/Multi_field_element.h"
#include "gudhi/Fields/Multi_field_shared.h"

using Gudhi::persistence_fields::Multi_field_element;
using Gudhi::persistence_fields::Shared_multi_field_element;
#endif
using Gudhi::persistence_fields::Multi_field_element_with_small_characteristics;
using Gudhi::persistence_fields::Shared_multi_field_element_with_small_characteristics;
using Gudhi::persistence_fields::Shared_Zp_field_element;
using Gudhi::persistence_fields::Z2_field_element;
using Gudhi::persistence_fields::Zp_field_element;

template <unsigned int characteristic>
using Zp_field = Zp_field_element<unsigned int, characteristic>;

template <class Z2>
void test_z2_standard_field_constructors() {
  // default constructor
  Z2 z2_d;
  BOOST_CHECK_EQUAL(z2_d, 0);

  // value constructor
  Z2 z2_v(5);
  BOOST_CHECK_EQUAL(z2_v, 1);
  z2_d = 5;
  BOOST_CHECK_EQUAL(z2_d, 1);

  // copy constructor
  Z2 z2_c1(z2_d);
  BOOST_CHECK_EQUAL(z2_c1, 1);
  Z2 z2_c2 = z2_c1;
  BOOST_CHECK_EQUAL(z2_c2, 1);

  // move constructor
  Z2 z2_m1(5);
  Z2 z2_m2(std::move(z2_m1));
  BOOST_CHECK_EQUAL(z2_m2, 1);
  BOOST_CHECK_EQUAL(z2_m1, 0);

  // swap
  Z2 z2_s1(5);
  Z2 z2_s2(8);
  swap(z2_s1, z2_s2);
  BOOST_CHECK_EQUAL(z2_s2, 1);
  BOOST_CHECK_EQUAL(z2_s1, 0);
}

template <class Z5>
void test_z5_standard_field_constructors() {
  // default constructor
  Z5 z5_d;
  BOOST_CHECK_EQUAL(z5_d, 0);

  // value constructor
  Z5 z5_v(7);
  BOOST_CHECK_EQUAL(z5_v, 2);
  z5_d = 7;
  BOOST_CHECK_EQUAL(z5_d, 2);

  // copy constructor
  Z5 z5_c1(7);
  Z5 z5_c2 = z5_c1;
  BOOST_CHECK_EQUAL(z5_c2, 2);
  Z5 z5_c3(z5_c2);
  BOOST_CHECK_EQUAL(z5_c3, 2);

  // move constructor
  Z5 z5_m1(7);
  Z5 z5_m2(std::move(z5_m1));
  BOOST_CHECK_EQUAL(z5_m2, 2);
  BOOST_CHECK_EQUAL(z5_m1, 0);

  // swap
  Z5 z5_s1(4);
  Z5 z5_s2(8);
  swap(z5_s1, z5_s2);
  BOOST_CHECK_EQUAL(z5_s2, 4);
  BOOST_CHECK_EQUAL(z5_s1, 3);
}

template <class Z13>
void test_z13_standard_field_constructors() {
  // default constructor
  Z13 z13_d;
  BOOST_CHECK_EQUAL(z13_d, 0);

  // value constructor
  Z13 z13_v(5);
  BOOST_CHECK_EQUAL(z13_v, 5);
  z13_d = 5;
  BOOST_CHECK_EQUAL(z13_d, 5);

  // copy constructor
  Z13 z13_c1(5);
  Z13 z13_c2 = z13_c1;
  BOOST_CHECK_EQUAL(z13_c2, 5);
  Z13 z13_c3(z13_c2);
  BOOST_CHECK_EQUAL(z13_c3, 5);

  // move constructor
  Z13 z13_m1(5);
  Z13 z13_m2(std::move(z13_m1));
  BOOST_CHECK_EQUAL(z13_m2, 5);
  BOOST_CHECK_EQUAL(z13_m1, 0);

  // swap
  Z13 z13_s1(4);
  Z13 z13_s2(22);
  swap(z13_s1, z13_s2);
  BOOST_CHECK_EQUAL(z13_s2, 4);
  BOOST_CHECK_EQUAL(z13_s1, 9);
}

template <class Z2>
void test_z2_standard_field_operators() {
  Z2 z21(7);
  Z2 z22(2);

  //+
  BOOST_CHECK_EQUAL(z21 + z22, 1);
  BOOST_CHECK_EQUAL(z21 + 3, 0);
  BOOST_CHECK_EQUAL(z22 + 3, 1);
  BOOST_CHECK_EQUAL(6 + z21, 1);
  BOOST_CHECK_EQUAL(6 + z22, 0);
  z21 += 3;
  BOOST_CHECK_EQUAL(z21, 0);
  z21 += z22;
  BOOST_CHECK_EQUAL(z21, 0);

  //-
  BOOST_CHECK_EQUAL(z21 - z22, 0);
  BOOST_CHECK_EQUAL(z21 - 3, 1);
  BOOST_CHECK_EQUAL(z22 - 3, 1);
  BOOST_CHECK_EQUAL(6 - z21, 0);
  BOOST_CHECK_EQUAL(6 - z22, 0);
  z21 -= 3;
  BOOST_CHECK_EQUAL(z21, 1);
  z21 -= z22;
  BOOST_CHECK_EQUAL(z21, 1);

  //*
  BOOST_CHECK_EQUAL(z21 * z22, 0);
  BOOST_CHECK_EQUAL(z21 * 3, 1);
  BOOST_CHECK_EQUAL(z22 * 3, 0);
  BOOST_CHECK_EQUAL(6 * z21, 0);
  BOOST_CHECK_EQUAL(6 * z22, 0);
  z21 *= 3;
  BOOST_CHECK_EQUAL(z21, 1);
  z21 *= z22;
  BOOST_CHECK_EQUAL(z21, 0);

  //==
  BOOST_CHECK(z21 == z22);
  BOOST_CHECK(z21 == 0);
  BOOST_CHECK(0 == z21);
  BOOST_CHECK(z22 == 0);
  BOOST_CHECK(0 == z22);
  BOOST_CHECK(z21 != 1);
  BOOST_CHECK(3 != z21);
  BOOST_CHECK(z22 != 1);
  BOOST_CHECK(3 != z22);
}

template <class Z5>
void test_z5_standard_field_operators() {
  Z5 z51(7);
  Z5 z52(3);

  //+
  BOOST_CHECK_EQUAL(z51 + z52, 0);
  BOOST_CHECK_EQUAL(z51 + 3, 0);
  BOOST_CHECK_EQUAL(z52 + 3, 1);
  BOOST_CHECK_EQUAL(7 + z51, 4);
  BOOST_CHECK_EQUAL(7 + z52, 0);
  z51 += 3;
  BOOST_CHECK_EQUAL(z51, 0);
  z51 += z52;
  BOOST_CHECK_EQUAL(z51, 3);

  //-
  BOOST_CHECK_EQUAL(z51 - z52, 0);
  BOOST_CHECK_EQUAL(z51 - 3, 0);
  BOOST_CHECK_EQUAL(z52 - 3, 0);
  BOOST_CHECK_EQUAL(7 - z51, 4);
  BOOST_CHECK_EQUAL(7 - z52, 4);
  z51 -= 3;
  BOOST_CHECK_EQUAL(z51, 0);
  z51 -= z52;
  BOOST_CHECK_EQUAL(z51, 2);

  //*
  BOOST_CHECK_EQUAL(z51 * z52, 1);
  BOOST_CHECK_EQUAL(z51 * 3, 1);
  BOOST_CHECK_EQUAL(z52 * 3, 4);
  BOOST_CHECK_EQUAL(7 * z51, 4);
  BOOST_CHECK_EQUAL(7 * z52, 1);
  z51 *= 3;
  BOOST_CHECK_EQUAL(z51, 1);
  z51 *= z52;
  BOOST_CHECK_EQUAL(z51, 3);

  //==
  BOOST_CHECK(z51 == z52);
  BOOST_CHECK(z51 == 3);
  BOOST_CHECK(3 == z51);
  BOOST_CHECK(z52 == 3);
  BOOST_CHECK(3 == z52);
  BOOST_CHECK(z51 != 1);
  BOOST_CHECK(7 != z51);
  BOOST_CHECK(z52 != 7);
  BOOST_CHECK(1 != z52);
}

template <class Z2>
void test_z2_standard_field_properties() {
  Z2 z21(7);
  Z2 z22(2);

  BOOST_CHECK_EQUAL(z21.get_inverse(), 1);
  BOOST_CHECK_EQUAL(z22.get_inverse(), 0);
  BOOST_CHECK(z21.get_partial_inverse(35) == std::make_pair(Z2(1), 35u));
  BOOST_CHECK(z22.get_partial_inverse(35) == std::make_pair(Z2(0), 35u));

  BOOST_CHECK_EQUAL(z21.get_additive_identity(), 0);
  BOOST_CHECK_EQUAL(z22.get_additive_identity(), 0);

  BOOST_CHECK_EQUAL(z21.get_multiplicative_identity(), 1);
  BOOST_CHECK_EQUAL(z22.get_multiplicative_identity(), 1);
  BOOST_CHECK_EQUAL(z21.get_partial_multiplicative_identity(7), 1);
  BOOST_CHECK_EQUAL(z22.get_partial_multiplicative_identity(7), 1);

  BOOST_CHECK_EQUAL(z21.get_characteristic(), 2);
  BOOST_CHECK_EQUAL(z22.get_characteristic(), 2);

  BOOST_CHECK_EQUAL(z21.get_value(), 1);
  BOOST_CHECK_EQUAL(z22.get_value(), 0);
}

template <class Z5>
void test_z5_standard_field_properties() {
  Z5 z51(7);
  Z5 z52(3);

  BOOST_CHECK_EQUAL(z51.get_inverse(), 3);
  BOOST_CHECK_EQUAL(z52.get_inverse(), 2);
  BOOST_CHECK(z51.get_partial_inverse(35) == std::make_pair(Z5(3), 35u));
  BOOST_CHECK(z52.get_partial_inverse(35) == std::make_pair(Z5(2), 35u));

  BOOST_CHECK_EQUAL(z51.get_additive_identity(), 0);
  BOOST_CHECK_EQUAL(z52.get_additive_identity(), 0);

  BOOST_CHECK_EQUAL(z51.get_multiplicative_identity(), 1);
  BOOST_CHECK_EQUAL(z52.get_multiplicative_identity(), 1);
  BOOST_CHECK_EQUAL(z51.get_partial_multiplicative_identity(7), 1);
  BOOST_CHECK_EQUAL(z52.get_partial_multiplicative_identity(7), 1);

  BOOST_CHECK_EQUAL(z51.get_characteristic(), 5);
  BOOST_CHECK_EQUAL(z52.get_characteristic(), 5);

  BOOST_CHECK_EQUAL(z51.get_value(), 2);
  BOOST_CHECK_EQUAL(z52.get_value(), 3);
}

template <class Z7>
void test_z7_standard_field_properties() {
  Z7 z71(8);
  Z7 z72(3);

  BOOST_CHECK_EQUAL(z71.get_inverse(), 1);
  BOOST_CHECK_EQUAL(z72.get_inverse(), 5);
  BOOST_CHECK(z71.get_partial_inverse(35) == std::make_pair(Z7(1), 35u));
  BOOST_CHECK(z72.get_partial_inverse(35) == std::make_pair(Z7(5), 35u));

  BOOST_CHECK_EQUAL(z71.get_additive_identity(), 0);
  BOOST_CHECK_EQUAL(z72.get_additive_identity(), 0);

  BOOST_CHECK_EQUAL(z71.get_multiplicative_identity(), 1);
  BOOST_CHECK_EQUAL(z72.get_multiplicative_identity(), 1);
  BOOST_CHECK_EQUAL(z71.get_partial_multiplicative_identity(7), 1);
  BOOST_CHECK_EQUAL(z72.get_partial_multiplicative_identity(7), 1);

  BOOST_CHECK_EQUAL(z71.get_characteristic(), 7);
  BOOST_CHECK_EQUAL(z72.get_characteristic(), 7);

  BOOST_CHECK_EQUAL(z71.get_value(), 1);
  BOOST_CHECK_EQUAL(z72.get_value(), 3);
}

BOOST_AUTO_TEST_CASE(Field_constructors) {
  test_z2_standard_field_constructors<Z2_field_element>();
  test_z2_standard_field_constructors<Zp_field<2> >();
  test_z5_standard_field_constructors<Zp_field<5> >();
  test_z13_standard_field_constructors<Zp_field<13> >();
}

BOOST_AUTO_TEST_CASE(Field_operators) {
  test_z2_standard_field_operators<Z2_field_element>();
  test_z2_standard_field_operators<Zp_field<2> >();
  test_z5_standard_field_operators<Zp_field<5> >();
}

BOOST_AUTO_TEST_CASE(Field_properties) {
  test_z2_standard_field_properties<Z2_field_element>();
  test_z2_standard_field_properties<Zp_field<2> >();
  test_z5_standard_field_properties<Zp_field<5> >();
  test_z7_standard_field_properties<Zp_field<7> >();
}

BOOST_AUTO_TEST_CASE(Shared_Field_constructors) {
  Shared_Zp_field_element<>::initialize(2);
  test_z2_standard_field_constructors<Shared_Zp_field_element<> >();

  Shared_Zp_field_element<>::initialize(5);
  test_z5_standard_field_constructors<Shared_Zp_field_element<> >();

  Shared_Zp_field_element<>::initialize(13);
  test_z13_standard_field_constructors<Shared_Zp_field_element<> >();
}

BOOST_AUTO_TEST_CASE(Shared_Field_operators) {
  Shared_Zp_field_element<>::initialize(2);
  test_z2_standard_field_operators<Shared_Zp_field_element<> >();

  Shared_Zp_field_element<>::initialize(5);
  test_z5_standard_field_operators<Shared_Zp_field_element<> >();
}

BOOST_AUTO_TEST_CASE(Shared_Field_properties) {
  Shared_Zp_field_element<>::initialize(2);
  test_z2_standard_field_properties<Shared_Zp_field_element<> >();

  Shared_Zp_field_element<>::initialize(5);
  test_z5_standard_field_properties<Shared_Zp_field_element<> >();

  Shared_Zp_field_element<>::initialize(7);
  test_z7_standard_field_properties<Shared_Zp_field_element<> >();
}

template <class MF>
void test_multi_field_constructors() {
  using T = typename MF::Element;

  // default constructor
  MF m_d;
  BOOST_CHECK_EQUAL(m_d, T(0));

  // value constructor
  MF m_v(5006);
  BOOST_CHECK_EQUAL(m_v, T(1));

  // copy constructor
  MF m_c1(5006);
  MF m_c2 = m_c1;
  BOOST_CHECK_EQUAL(m_c2, T(1));
  MF m_c3(m_c2);
  BOOST_CHECK_EQUAL(m_c3, T(1));
  MF m_c4 = T(5006);
  BOOST_CHECK_EQUAL(m_c4, T(1));

  // move constructor
  MF m_m1(5006);
  MF m_m2(std::move(m_m1));
  BOOST_CHECK_EQUAL(m_m2, T(1));
  // BOOST_CHECK_EQUAL(m_m1, T(0));   //does not work on windows

  // swap
  MF m_s1(5006);
  MF m_s2(5005);
  swap(m_s1, m_s2);
  BOOST_CHECK_EQUAL(m_s2, T(1));
  BOOST_CHECK_EQUAL(m_s1, T(0));
}

template <class MF>
void test_multi_field_operators() {
  using T = typename MF::Element;

  MF m1(5005);
  MF m2(5007);

  //+
  BOOST_CHECK_EQUAL(m1 + m2, T(2));
  BOOST_CHECK_EQUAL(m1 + T(3), T(3));
  BOOST_CHECK_EQUAL(m2 + T(3), T(5));
  BOOST_CHECK_EQUAL(T(6) + m1, T(6));
  BOOST_CHECK_EQUAL(T(6) + m2, T(8));
  m1 += T(3);
  BOOST_CHECK_EQUAL(m1, T(3));
  m1 += m2;
  BOOST_CHECK_EQUAL(m1, T(5));

  //-
  BOOST_CHECK_EQUAL(m1 - m2, T(3));
  BOOST_CHECK_EQUAL(m1 - T(3), T(2));
  BOOST_CHECK_EQUAL(m2 - T(3), T(5004));
  BOOST_CHECK_EQUAL(T(6) - m1, T(1));
  BOOST_CHECK_EQUAL(T(6) - m2, T(4));
  m2 -= T(3);
  BOOST_CHECK_EQUAL(m2, T(5004));
  m2 -= m1;
  BOOST_CHECK_EQUAL(m2, T(4999));

  //*
  BOOST_CHECK_EQUAL(m1 * m2, T(4975));
  BOOST_CHECK_EQUAL(m1 * T(3), T(15));
  BOOST_CHECK_EQUAL(m2 * T(3), T(4987));
  BOOST_CHECK_EQUAL(T(6) * m1, T(30));
  BOOST_CHECK_EQUAL(T(6) * m2, T(4969));
  m1 *= T(3);
  BOOST_CHECK_EQUAL(m1, T(15));
  m1 *= m2;
  BOOST_CHECK_EQUAL(m1, T(4915));

  //==
  BOOST_CHECK(m1 != m2);
  m2 -= T(84);
  BOOST_CHECK(m1 == m2);
  BOOST_CHECK(m1 == T(4915));
  BOOST_CHECK(T(4915) == m1);
  BOOST_CHECK(m2 == T(4915));
  BOOST_CHECK(T(4915) == m2);
  BOOST_CHECK(m1 != T(1));
  BOOST_CHECK(T(3) != m1);
  BOOST_CHECK(m2 != T(1));
  BOOST_CHECK(T(3) != m2);
}

template <class MF>
void test_multi_field_properties() {
  using T = typename MF::Element;

  MF m1(1);
  MF m2(7);

  BOOST_CHECK_EQUAL(m1.get_inverse(), T(1));
  BOOST_CHECK_EQUAL(m2.get_inverse(), T(2758));
  BOOST_CHECK(m1.get_partial_inverse(35) == std::make_pair(MF(1716), T(35)));
  BOOST_CHECK(m2.get_partial_inverse(35) == std::make_pair(MF(3003), T(5)));

  BOOST_CHECK_EQUAL(m1.get_additive_identity(), T(0));
  BOOST_CHECK_EQUAL(m2.get_additive_identity(), T(0));
  BOOST_CHECK_EQUAL(m1.get_multiplicative_identity(), T(1));
  BOOST_CHECK_EQUAL(m2.get_multiplicative_identity(), T(1));
  BOOST_CHECK_EQUAL(m1.get_partial_multiplicative_identity(7), T(715));
  BOOST_CHECK_EQUAL(m2.get_partial_multiplicative_identity(7), T(715));

  BOOST_CHECK_EQUAL(m1.get_characteristic(), 5005);
  BOOST_CHECK_EQUAL(m2.get_characteristic(), 5005);

  BOOST_CHECK_EQUAL(m1.get_value(), 1);
  BOOST_CHECK_EQUAL(m2.get_value(), 7);
}

BOOST_AUTO_TEST_CASE(Multi_Field_constructors) {
#ifdef PM_GMP_FOUND
  test_multi_field_constructors<Multi_field_element<5, 13> >();
#endif
  test_multi_field_constructors<Multi_field_element_with_small_characteristics<5, 13> >();
}

BOOST_AUTO_TEST_CASE(Multi_Field_operators) {
#ifdef PM_GMP_FOUND
  test_multi_field_operators<Multi_field_element<5, 13> >();
#endif
  test_multi_field_operators<Multi_field_element_with_small_characteristics<5, 13> >();
}

BOOST_AUTO_TEST_CASE(Multi_Field_properties) {
  test_multi_field_properties<Multi_field_element_with_small_characteristics<5, 13> >();
#ifdef PM_GMP_FOUND
  test_multi_field_properties<Multi_field_element<5, 13> >();

  Multi_field_element<3, 30> mb1(2);
  Multi_field_element_with_small_characteristics<3, 30> mb2(2);

  BOOST_CHECK_EQUAL(mb1.get_characteristic(), mb2.get_characteristic());  // == 3234846615
  BOOST_CHECK_EQUAL(mb1.get_partial_inverse(35).first.get_value(),
                    mb2.get_partial_inverse(35).first.get_value());  // == 2033332158
#endif
}

BOOST_AUTO_TEST_CASE(Shared_Multi_Field_constructors) {
#ifdef PM_GMP_FOUND
  Shared_multi_field_element::initialize(5, 13);
  test_multi_field_constructors<Shared_multi_field_element>();
#endif
  Shared_multi_field_element_with_small_characteristics<>::initialize(5, 13);
  test_multi_field_constructors<Shared_multi_field_element_with_small_characteristics<> >();
}

BOOST_AUTO_TEST_CASE(Shared_Multi_Field_operators) {
#ifdef PM_GMP_FOUND
  Shared_multi_field_element::initialize(5, 13);
  test_multi_field_operators<Shared_multi_field_element>();
#endif
  Shared_multi_field_element_with_small_characteristics<>::initialize(5, 13);
  test_multi_field_operators<Shared_multi_field_element_with_small_characteristics<> >();
}

BOOST_AUTO_TEST_CASE(Shared_Multi_Field_properties) {
  Shared_multi_field_element_with_small_characteristics<>::initialize(5, 13);
  test_multi_field_properties<Shared_multi_field_element_with_small_characteristics<> >();

#ifdef PM_GMP_FOUND
  Shared_multi_field_element::initialize(5, 13);
  test_multi_field_properties<Shared_multi_field_element>();

  Shared_multi_field_element::initialize(3, 30);
  Shared_multi_field_element_with_small_characteristics<>::initialize(3, 30);
  Shared_multi_field_element mb1(2);
  Shared_multi_field_element_with_small_characteristics<> mb2(2);

  BOOST_CHECK_EQUAL(mb1.get_characteristic(), mb2.get_characteristic());  // == 3234846615
  BOOST_CHECK_EQUAL(mb1.get_partial_inverse(35).first.get_value(),
                    mb2.get_partial_inverse(35).first.get_value());  // == 2033332158
#endif
}

namespace {

using ll = long long int;

ll ref_mod(ll v, ll p) {
  const ll r = v % p;
  return r < 0 ? r + p : r;
}

// Ring axioms, opposites and subtraction for the first `nb` elements F(0), F(1), ...
template <class F>
void test_element_ring_axioms(int nb) {
  const F zero(0), one(1);
  for (int i = 0; i < nb; ++i) {
    const F a(i);
    BOOST_CHECK(a + zero == a);
    BOOST_CHECK(a * one == a);
    BOOST_CHECK(a * zero == zero);
    BOOST_CHECK(a + a.get_opposite() == zero);
    BOOST_CHECK(a.get_opposite().get_opposite() == a);
    BOOST_CHECK(zero - a == a.get_opposite());
    for (int j = 0; j < nb; ++j) {
      const F b(j);
      BOOST_CHECK(a + b == b + a);
      BOOST_CHECK(a * b == b * a);
      BOOST_CHECK(a - b == a + b.get_opposite());
      F r = a;
      r += b;
      BOOST_CHECK(r == a + b);
      r -= b;
      BOOST_CHECK(r == a);
      r *= b;
      BOOST_CHECK(r == a * b);
      for (int k = 0; k < nb; ++k) {
        const F c(k);
        BOOST_CHECK((a + b) + c == a + (b + c));
        BOOST_CHECK((a * b) * c == a * (b * c));
        BOOST_CHECK(a * (b + c) == a * b + a * c);
      }
    }
  }
}

// Inverses in a field Z_p.
template <class F>
void test_element_field_inverses(int p) {
  const F one(1);
  for (int i = 0; i < p; ++i) {
    const F a(i);
    if (i == 0) {
      BOOST_CHECK(a.get_inverse() == a);
    } else {
      BOOST_CHECK(a * a.get_inverse() == one);
      BOOST_CHECK(a.get_inverse().get_inverse() == a);
    }
    const auto partial = a.get_partial_inverse(F::get_characteristic());
    BOOST_CHECK(partial.first == a.get_inverse());
  }
}

// Assignments from temporaries, moved elements and integers.
template <class F>
void test_element_assignments() {
  F a(1);
  a = F(2) + F(3);
  BOOST_CHECK(a == F(2) + F(3));
  a = F(4);
  BOOST_CHECK(a == F(4));
  F b(3);
  a = std::move(b);
  BOOST_CHECK(a == F(3));
  F c(1), d(1);
  c = d;
  BOOST_CHECK(c == d);
  c = c;  // self assignment
  BOOST_CHECK(c == d);
  c = F(1) * F(1);
  BOOST_CHECK(c == F(1));
  c = d.get_opposite();
  BOOST_CHECK(c == d.get_opposite());
}

// Mixed arithmetic with native integers: the elements of Z_p with an integer of any type or value.
template <class F>
void test_element_mixed_integer_arithmetic(ll p) {
  const std::vector<ll> values = {-300, -17, -5, -1, 0, 1, 2, 3, 7, 12, 100, 251};
  for (ll v : values) {
    const F fv(static_cast<int>(v));  // constructed from an integer, which can be negative
    BOOST_CHECK(fv == F(ref_mod(v, p)));
    BOOST_CHECK(fv == static_cast<int>(v));
    BOOST_CHECK(static_cast<int>(v) == fv);
    BOOST_CHECK(F(static_cast<long long>(v)) == fv);
    BOOST_CHECK(F(static_cast<short>(v)) == fv);
    if (v >= 0) {
      BOOST_CHECK(F(static_cast<unsigned long long>(v)) == fv);
      BOOST_CHECK(F(static_cast<unsigned char>(v)) == F(ref_mod(static_cast<unsigned char>(v), p)));
    }
    for (int i = 0; i < 5; ++i) {
      const F a(i);
      BOOST_CHECK(a + static_cast<int>(v) == F(ref_mod(i + v, p)));
      BOOST_CHECK(a - static_cast<int>(v) == F(ref_mod(i - v, p)));
      BOOST_CHECK(a * static_cast<int>(v) == F(ref_mod(i * v, p)));
      BOOST_CHECK(a + static_cast<long long>(v) == a + fv);
      BOOST_CHECK(a * static_cast<short>(v) == a * fv);
      F r = a;
      r += static_cast<int>(v);
      BOOST_CHECK(r == a + fv);
      r = a;
      r -= static_cast<long long>(v);
      BOOST_CHECK(r == a - fv);
      r = a;
      r *= static_cast<int>(v);
      BOOST_CHECK(r == a * fv);
      F q = a;
      q = static_cast<int>(v);  // assignment from an integer
      BOOST_CHECK(q == fv);
      BOOST_CHECK((a == static_cast<int>(v)) == (a == fv));
      BOOST_CHECK((a != static_cast<int>(v)) == (a != fv));
    }
  }
  BOOST_CHECK(F(true) == F(1));
  BOOST_CHECK(F(false) == F(0));
}

#ifdef PM_GMP_FOUND
mpz_class to_mpz(std::uint64_t value) {
  mpz_class result;
  mpz_import(result.get_mpz_t(), 1, 1, sizeof(value), 0, 0, &value);
  return result;
}

std::uint64_t from_mpz(const mpz_class& value) {
  static const mpz_class max_value("18446744073709551615");
  if (value < 0 || value > max_value) throw std::out_of_range("mpz_class value does not fit in uint64_t");
  std::uint64_t result = 0;
  mpz_export(&result, nullptr, 1, sizeof(result), 0, 0, value.get_mpz_t());
  return result;
}
#endif

template <class F>
std::vector<std::uint64_t> element_values(int nb, std::uint64_t P) {
  std::vector<std::uint64_t> res = {0, 1, 2, P - 1};
  std::uint64_t state = 99;
  while (static_cast<int>(res.size()) < nb) {
    state = (state * 6364136223846793005ULL) + 1442695040888963407ULL;
    res.push_back((state >> 11) % P);
  }
  return res;
}

}  // namespace

BOOST_AUTO_TEST_CASE(Field_opposite_and_inverse) {
  test_element_ring_axioms<Z2_field_element>(2);
  test_element_field_inverses<Z2_field_element>(2);

  test_element_ring_axioms<Zp_field_element<unsigned int, 2> >(2);
  test_element_ring_axioms<Zp_field_element<unsigned int, 5> >(5);
  test_element_ring_axioms<Zp_field_element<unsigned int, 13> >(13);
  test_element_field_inverses<Zp_field_element<unsigned int, 5> >(5);
  test_element_field_inverses<Zp_field_element<unsigned int, 13> >(13);
  test_element_field_inverses<Zp_field_element<unsigned int, 65537> >(65537);  // inverses computed on demand
  test_element_ring_axioms<Zp_field_element<std::uint8_t, 7> >(7);
  test_element_field_inverses<Zp_field_element<std::uint8_t, 127> >(127);
  test_element_ring_axioms<Zp_field_element<std::uint16_t, 251> >(8);
  test_element_field_inverses<Zp_field_element<std::uint16_t, 251> >(251);
  test_element_ring_axioms<Zp_field_element<std::uint64_t, 5> >(5);
  test_element_field_inverses<Zp_field_element<std::uint64_t, 13> >(13);
  test_element_ring_axioms<Zp_field_element<std::uint64_t, 2305843009213693951ull> >(6);

  for (unsigned int p : {2u, 3u, 5u, 13u, 251u}) {
    Shared_Zp_field_element<std::uint64_t>::initialize(p);
    test_element_ring_axioms<Shared_Zp_field_element<std::uint64_t> >(static_cast<int>(p > 13 ? 8 : p));
    test_element_field_inverses<Shared_Zp_field_element<std::uint64_t> >(static_cast<int>(p));
  }

  // multi-fields: the product of the characteristics is not a prime, only the elements co-prime with it have an inverse
  test_element_ring_axioms<Multi_field_element_with_small_characteristics<2, 7> >(9);
  test_element_ring_axioms<Multi_field_element_with_small_characteristics<2, 7, std::uint8_t> >(9);
  test_element_ring_axioms<Multi_field_element_with_small_characteristics<2, 13, std::uint16_t> >(7);
  test_element_ring_axioms<Multi_field_element_with_small_characteristics<2, 47, std::uint64_t> >(7);
  Shared_multi_field_element_with_small_characteristics<std::uint64_t>::initialize(2, 11);
  test_element_ring_axioms<Shared_multi_field_element_with_small_characteristics<std::uint64_t> >(9);
#ifdef PM_GMP_FOUND
  test_element_ring_axioms<Multi_field_element<2, 7> >(9);
  Shared_multi_field_element::initialize(2, 11);
  test_element_ring_axioms<Shared_multi_field_element>(9);
#endif
}

BOOST_AUTO_TEST_CASE(Field_assignments_from_temporaries) {
  test_element_assignments<Z2_field_element>();
  test_element_assignments<Zp_field_element<unsigned int, 7> >();
  test_element_assignments<Zp_field_element<std::uint8_t, 7> >();
  test_element_assignments<Zp_field_element<std::uint64_t, 7> >();
  Shared_Zp_field_element<>::initialize(7);
  test_element_assignments<Shared_Zp_field_element<> >();
  test_element_assignments<Multi_field_element_with_small_characteristics<2, 7> >();
  test_element_assignments<Multi_field_element_with_small_characteristics<2, 47, std::uint64_t> >();
  Shared_multi_field_element_with_small_characteristics<>::initialize(2, 7);
  test_element_assignments<Shared_multi_field_element_with_small_characteristics<> >();
#ifdef PM_GMP_FOUND
  test_element_assignments<Multi_field_element<2, 7> >();
  Shared_multi_field_element::initialize(2, 7);
  test_element_assignments<Shared_multi_field_element>();
#endif
}

BOOST_AUTO_TEST_CASE(Field_mixed_integer_arithmetic) {
  test_element_mixed_integer_arithmetic<Z2_field_element>(2);
  test_element_mixed_integer_arithmetic<Zp_field_element<unsigned int, 5> >(5);
  test_element_mixed_integer_arithmetic<Zp_field_element<unsigned int, 251> >(251);
  test_element_mixed_integer_arithmetic<Zp_field_element<std::uint8_t, 127> >(127);
  test_element_mixed_integer_arithmetic<Zp_field_element<std::uint16_t, 251> >(251);
  test_element_mixed_integer_arithmetic<Zp_field_element<std::uint64_t, 2305843009213693951ull> >(
      2305843009213693951ll);
  Shared_Zp_field_element<std::uint64_t>::initialize(13);
  test_element_mixed_integer_arithmetic<Shared_Zp_field_element<std::uint64_t> >(13);
  test_element_mixed_integer_arithmetic<Multi_field_element_with_small_characteristics<2, 7> >(210);
  test_element_mixed_integer_arithmetic<Multi_field_element_with_small_characteristics<2, 47, std::uint64_t> >(
      614889782588491410ll);
  Shared_multi_field_element_with_small_characteristics<std::uint64_t>::initialize(2, 11);
  test_element_mixed_integer_arithmetic<Shared_multi_field_element_with_small_characteristics<std::uint64_t> >(2310);
}

BOOST_AUTO_TEST_CASE(Field_element_types) {
  // the conversion to an integer returns the value without any loss, whatever the size of the type is
  using Z61 = Zp_field_element<std::uint64_t, 2305843009213693951ull>;  // 2^61 - 1
  static_assert(std::is_convertible_v<Z61, std::uint64_t>);
  const Z61 big(2305843009213693950ull);
  const std::uint64_t value = big;
  BOOST_CHECK_EQUAL(value, 2305843009213693950ull);
  BOOST_CHECK_EQUAL(big.get_value(), 2305843009213693950ull);
  BOOST_CHECK(big * big == Z61(1));  // (-1)^2
  BOOST_CHECK(big + Z61(1) == Z61(0));
  BOOST_CHECK(Z61(2).get_inverse() == Z61(1152921504606846976ull));  // 2^60
  BOOST_CHECK(Z61(-1) == big);
  BOOST_CHECK(Z61::get_characteristic() == 2305843009213693951ull);

  using Z63 = Zp_field_element<std::uint64_t, 9223372036854775783ull>;  // largest prime below 2^63
  BOOST_CHECK(Z63(-1) * Z63(-1) == Z63(1));
  BOOST_CHECK(Z63(2).get_inverse() * Z63(2) == Z63(1));
  BOOST_CHECK_EQUAL(static_cast<std::uint64_t>(Z63(-1)), 9223372036854775782ull);
  BOOST_CHECK(Z63(std::numeric_limits<std::uint64_t>::max()) ==
              Z63(std::numeric_limits<std::uint64_t>::max() % 9223372036854775783ull));

  using Z31 = Zp_field_element<std::uint32_t, 2147483647u>;
  BOOST_CHECK_EQUAL(static_cast<std::uint32_t>(Z31(-1)), 2147483646u);
  BOOST_CHECK(Z31(2).get_inverse() == Z31(1073741824u));

  using Z127 = Zp_field_element<std::uint8_t, 127>;
  const std::uint8_t small_value = Z127(-1);
  BOOST_CHECK_EQUAL(static_cast<int>(small_value), 126);
  BOOST_CHECK(Z127(200) == Z127(73));
  BOOST_CHECK(Z127(126) * Z127(126) == Z127(1));
  using Z251 = Zp_field_element<std::uint16_t, 251>;
  BOOST_CHECK_EQUAL(static_cast<int>(static_cast<std::uint16_t>(Z251(250) + Z251(250))), 249);

  // 64 bits multi-fields give the same results than the GMP ones
  using Small47 = Multi_field_element_with_small_characteristics<2, 47, std::uint64_t>;
  BOOST_CHECK_EQUAL(Small47::get_characteristic(), 614889782588491410ull);
  using Small53 = Multi_field_element_with_small_characteristics<5, 53, std::uint64_t>;  // identities on demand
  BOOST_CHECK_EQUAL(Small53::get_characteristic(), 5431526412865007455ull);
  const auto values47 = element_values<Small47>(10, 614889782588491410ull);
  const auto values53 = element_values<Small53>(10, 5431526412865007455ull);
#ifdef PM_GMP_FOUND
  using Big47 = Multi_field_element<2, 47>;
  using Big53 = Multi_field_element<5, 53>;
  BOOST_CHECK_EQUAL(from_mpz(Big47::get_characteristic()), Small47::get_characteristic());
  for (std::uint64_t a : values47) {
    const Small47 sa(a);
    const Big47 ba(to_mpz(a));
    BOOST_CHECK_EQUAL(sa.get_opposite().get_value(), from_mpz(ba.get_opposite().get_value()));
    BOOST_CHECK_EQUAL(sa.get_inverse().get_value(), from_mpz(ba.get_inverse().get_value()));
    for (std::uint64_t b : values47) {
      const Small47 sb(b);
      const Big47 bb(to_mpz(b));
      BOOST_CHECK_EQUAL((sa + sb).get_value(), from_mpz((ba + bb).get_value()));
      BOOST_CHECK_EQUAL((sa * sb).get_value(), from_mpz((ba * bb).get_value()));
      BOOST_CHECK_EQUAL((sa - sb).get_value(), from_mpz((ba - bb).get_value()));
    }
  }
  for (std::uint64_t a : values53) {
    const Small53 sa(a);
    const Big53 ba(to_mpz(a));
    const auto ps = sa.get_partial_inverse(Small53::get_characteristic());
    const auto pb = ba.get_partial_inverse(Big53::get_characteristic());
    BOOST_CHECK_EQUAL(ps.first.get_value(), from_mpz(pb.first.get_value()));
    BOOST_CHECK_EQUAL(ps.second, from_mpz(pb.second));
  }
#endif
  for (std::uint64_t a : values47) {
    const Small47 sa(a);
    BOOST_CHECK(sa + sa.get_opposite() == Small47(0));
    BOOST_CHECK((sa * Small47(1)) == sa);
  }
}

#ifdef GUDHI_DEBUG
// In debug mode, using a shared field which was not initialized is detected instead of silently giving wrong values.
// (The classes below are not used by any other test, so that nothing initialized them before. The GMP shared class
// cannot be tested that way, since other tests initialize it.)
BOOST_AUTO_TEST_CASE(Shared_Field_not_initialized) {
  BOOST_CHECK_THROW((void)Shared_Zp_field_element<std::uint8_t>(3), std::logic_error);
  BOOST_CHECK_THROW((void)Shared_multi_field_element_with_small_characteristics<std::uint8_t>(3), std::logic_error);
  Shared_Zp_field_element<std::uint8_t>::initialize(5);  // initializing fixes it
  BOOST_CHECK(Shared_Zp_field_element<std::uint8_t>(7) == Shared_Zp_field_element<std::uint8_t>(2));
}
#endif