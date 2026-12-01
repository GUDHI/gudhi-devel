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
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE "persistence_matrix"
#include <boost/test/unit_test.hpp>

#include "gudhi/Fields/Z2_field_operators.h"
#include "gudhi/Fields/Zp_field_operators.h"
#include "gudhi/Fields/Multi_field_small_operators.h"
#ifdef PM_GMP_FOUND
#include "gudhi/Fields/Multi_field_operators.h"

using Gudhi::persistence_fields::Multi_field_operators;
#endif
using Gudhi::persistence_fields::Multi_field_operators_with_small_characteristics;
using Gudhi::persistence_fields::Z2_field_operators;
using Gudhi::persistence_fields::Zp_field_operators;

template <class Z2>
void test_z2_standard_field_operators(Z2& op) {
  using T = typename Z2::Element;

  unsigned int z21 = 7u;
  unsigned int z22 = 2u;
  T z23 = op.get_value(7u);
  T z24 = op.get_value(2u);

  // e * m + a
  BOOST_CHECK_EQUAL(op.multiply_and_add(z21, z22, 3u), 1);
  BOOST_CHECK_EQUAL(op.multiply_and_add(z23, z24, T(3)), 1);

  //(e + a) * m
  BOOST_CHECK_EQUAL(op.add_and_multiply(z21, z22, 3u), 1);
  BOOST_CHECK_EQUAL(op.add_and_multiply(z23, z24, T(3)), 1);

  //+
  BOOST_CHECK_EQUAL(op.add(z21, z22), 1);
  BOOST_CHECK_EQUAL(op.add(z23, z24), 1);
  BOOST_CHECK_EQUAL(op.add(z23, T(3)), 0);
  BOOST_CHECK_EQUAL(op.add(z24, T(3)), 1);
  BOOST_CHECK_EQUAL(op.add(op.get_value(6u), z23), 1);
  BOOST_CHECK_EQUAL(op.add(op.get_value(6u), z24), 0);
  z21 = op.add(z21, 3u);
  BOOST_CHECK_EQUAL(z21, 0);
  z21 = op.add(z21, z22);
  BOOST_CHECK_EQUAL(z21, 0);
  z23 = op.get_value(z21);

  //-
  BOOST_CHECK_EQUAL(op.subtract(z21, z22), 0);
  BOOST_CHECK_EQUAL(op.subtract(z23, z24), 0);
  BOOST_CHECK_EQUAL(op.subtract(z23, T(3)), 1);
  BOOST_CHECK_EQUAL(op.subtract(z24, T(3)), 1);
  BOOST_CHECK_EQUAL(op.subtract(op.get_value(6u), z23), 0);
  BOOST_CHECK_EQUAL(op.subtract(op.get_value(6u), z24), 0);
  z21 = op.subtract(z21, 3u);
  BOOST_CHECK_EQUAL(z21, 1);
  z21 = op.subtract(z21, z22);
  BOOST_CHECK_EQUAL(z21, 1);
  z23 = op.get_value(z21);

  //*
  BOOST_CHECK_EQUAL(op.multiply(z21, z22), 0);
  BOOST_CHECK_EQUAL(op.multiply(z23, z24), 0);
  BOOST_CHECK_EQUAL(op.multiply(z23, T(3)), 1);
  BOOST_CHECK_EQUAL(op.multiply(z24, T(3)), 0);
  BOOST_CHECK_EQUAL(op.multiply(op.get_value(6u), z23), 0);
  BOOST_CHECK_EQUAL(op.multiply(op.get_value(6u), z24), 0);
  z21 = op.multiply(z21, 3u);
  BOOST_CHECK_EQUAL(z21, 1);
  z21 = op.multiply(z21, z22);
  BOOST_CHECK_EQUAL(z21, 0);
  z23 = op.get_value(z21);

  //==
  BOOST_CHECK(op.are_equal(z21, 0u));
  BOOST_CHECK(op.are_equal(z21, z22));
  BOOST_CHECK(op.are_equal(op.get_value(z21), z23));
  BOOST_CHECK(op.are_equal(op.get_value(z21), z24));
}

template <class Z5>
void test_z5_standard_field_operators(Z5& op) {
  unsigned int z51 = 7;
  unsigned int z52 = 3;
  auto z53 = op.get_value(7);
  auto z54 = op.get_value(3);

  // e * m + a
  BOOST_CHECK_EQUAL(op.multiply_and_add(z51, z52, 3), 4);
  BOOST_CHECK_EQUAL(op.multiply_and_add(z53, z54, 3), 4);

  //(e + a) * m
  BOOST_CHECK_EQUAL(op.add_and_multiply(z51, z52, 3), 0);
  BOOST_CHECK_EQUAL(op.add_and_multiply(z53, z54, 3), 0);

  //+
  BOOST_CHECK_EQUAL(op.add(z51, z52), 0);
  BOOST_CHECK_EQUAL(op.add(z53, z54), 0);
  BOOST_CHECK_EQUAL(op.add(z53, 3), 0);
  BOOST_CHECK_EQUAL(op.add(z54, 3), 1);
  BOOST_CHECK_EQUAL(op.add(7, z53), 4);
  BOOST_CHECK_EQUAL(op.add(7, z54), 0);
  z51 = op.add(z51, 3);
  BOOST_CHECK_EQUAL(z51, 0);
  z51 = op.add(z51, z52);
  BOOST_CHECK_EQUAL(z51, 3);
  z53 = op.get_value(z51);

  //-
  BOOST_CHECK_EQUAL(op.subtract(z51, z52), 0);
  BOOST_CHECK_EQUAL(op.subtract(z53, z54), 0);
  BOOST_CHECK_EQUAL(op.subtract(z53, 3), 0);
  BOOST_CHECK_EQUAL(op.subtract(z54, 3), 0);
  BOOST_CHECK_EQUAL(op.subtract(7, z53), 4);
  BOOST_CHECK_EQUAL(op.subtract(7, z54), 4);
  z51 = op.subtract(z51, 3);
  BOOST_CHECK_EQUAL(z51, 0);
  z51 = op.subtract(z51, z52);
  BOOST_CHECK_EQUAL(z51, 2);
  z53 = op.get_value(z51);

  //*
  BOOST_CHECK_EQUAL(op.multiply(z51, z52), 1);
  BOOST_CHECK_EQUAL(op.multiply(z53, z54), 1);
  BOOST_CHECK_EQUAL(op.multiply(z53, 3), 1);
  BOOST_CHECK_EQUAL(op.multiply(z54, 3), 4);
  BOOST_CHECK_EQUAL(op.multiply(7, z53), 4);
  BOOST_CHECK_EQUAL(op.multiply(7, z54), 1);
  z51 = op.multiply(z51, 3);
  BOOST_CHECK_EQUAL(z51, 1);
  z51 = op.multiply(z51, z52);
  BOOST_CHECK_EQUAL(z51, 3);
  z53 = op.get_value(z51);

  //==
  BOOST_CHECK(op.are_equal(z51, 3));
  BOOST_CHECK(op.are_equal(z51, z52));
  BOOST_CHECK(op.are_equal(z51, z53));
  BOOST_CHECK(op.are_equal(z51, z54));
}

template <class Z2>
void test_z2_standard_field_inplace_operators(Z2& op) {
  using T = typename Z2::Element;

  T z23 = op.get_value(7u);
  T z24 = op.get_value(2u);
  T z25 = 3;

  // e * m + a
  op.multiply_and_add_inplace_front(z23, z24, T(3));
  BOOST_CHECK_EQUAL(z23, 1);
  z23 = op.get_value(7u);
  op.multiply_and_add_inplace_back(z23, z24, z25);
  BOOST_CHECK_EQUAL(z25, 1);
  z25 = 3;

  //(e + a) * m
  op.add_and_multiply_inplace_front(z23, z24, T(3));
  BOOST_CHECK_EQUAL(z23, 1);
  z23 = op.get_value(7u);
  op.add_and_multiply_inplace_back(z23, z24, z25);
  BOOST_CHECK_EQUAL(z25, 1);
  z25 = 3;

  //+
  op.add_inplace(z23, z24);
  BOOST_CHECK_EQUAL(z23, 1);
  z23 = op.get_value(7u);
  op.add_inplace(z23, T(3));
  BOOST_CHECK_EQUAL(z23, 0);
  z23 = op.get_value(7u);
  op.add_inplace(z24, T(3));
  BOOST_CHECK_EQUAL(z24, 1);
  z24 = op.get_value(2u);
  op.add_inplace(z23, op.get_value(6u));
  BOOST_CHECK_EQUAL(z23, 1);
  z23 = op.get_value(7u);
  op.add_inplace(z24, op.get_value(6u));
  BOOST_CHECK_EQUAL(z24, 0);
  z24 = op.get_value(2u);
  z23 = 0;

  //-
  op.subtract_inplace_front(z23, z24);
  BOOST_CHECK_EQUAL(z23, 0);
  z23 = 0;
  op.subtract_inplace_front(z23, T(3));
  BOOST_CHECK_EQUAL(z23, 1);
  z23 = 0;
  op.subtract_inplace_front(z24, T(3));
  BOOST_CHECK_EQUAL(z24, 1);
  z24 = op.get_value(2u);
  op.subtract_inplace_back(op.get_value(6u), z23);
  BOOST_CHECK_EQUAL(z23, 0);
  z23 = 0;
  op.subtract_inplace_back(op.get_value(6u), z24);
  BOOST_CHECK_EQUAL(z24, 0);
  z24 = op.get_value(2u);
  z23 = 1;

  //*
  op.multiply_inplace(z23, z24);
  BOOST_CHECK_EQUAL(z23, 0);
  z23 = 1;
  op.multiply_inplace(z23, T(3));
  BOOST_CHECK_EQUAL(z23, 1);
  z23 = 1;
  op.multiply_inplace(z24, T(3));
  BOOST_CHECK_EQUAL(z24, 0);
  z24 = op.get_value(2u);
  op.multiply_inplace(z23, op.get_value(6u));
  BOOST_CHECK_EQUAL(z23, 0);
  op.multiply_inplace(z24, op.get_value(6u));
  BOOST_CHECK_EQUAL(z24, 0);
}

template <class Z5>
void test_z5_standard_field_inplace_operators(Z5& op) {
  using T = typename Z5::Element;

  T z53 = op.get_value(7);
  T z54 = op.get_value(3);
  T z55 = 3;

  // e * m + a
  op.multiply_and_add_inplace_front(z53, z54, 3);
  BOOST_CHECK_EQUAL(z53, 4);
  z53 = op.get_value(7);
  op.multiply_and_add_inplace_back(z53, z54, z55);
  BOOST_CHECK_EQUAL(z55, 4);
  z55 = 3;

  //(e + a) * m
  op.add_and_multiply_inplace_front(z53, z54, 3);
  BOOST_CHECK_EQUAL(z53, 0);
  z53 = op.get_value(7);
  op.add_and_multiply_inplace_back(z53, z54, z55);
  BOOST_CHECK_EQUAL(z55, 0);
  z55 = 3;

  //+
  op.add_inplace(z53, z54);
  BOOST_CHECK_EQUAL(z53, 0);
  z53 = op.get_value(7);
  op.add_inplace(z53, 3);
  BOOST_CHECK_EQUAL(z53, 0);
  z53 = op.get_value(7);
  op.add_inplace(z54, 3);
  BOOST_CHECK_EQUAL(z54, 1);
  z54 = op.get_value(3);
  op.add_inplace(z53, 7);
  BOOST_CHECK_EQUAL(z53, 4);
  z53 = op.get_value(7);
  op.add_inplace(z54, 7);
  BOOST_CHECK_EQUAL(z54, 0);
  z54 = op.get_value(3);
  z53 = 3;

  //-
  op.subtract_inplace_front(z53, z54);
  BOOST_CHECK_EQUAL(z53, 0);
  z53 = 3;
  op.subtract_inplace_front(z53, 3);
  BOOST_CHECK_EQUAL(z53, 0);
  z53 = 3;
  op.subtract_inplace_front(z54, 3);
  BOOST_CHECK_EQUAL(z54, 0);
  z54 = op.get_value(3);
  op.subtract_inplace_back(7, z53);
  BOOST_CHECK_EQUAL(z53, 4);
  z53 = 3;
  op.subtract_inplace_back(7, z54);
  BOOST_CHECK_EQUAL(z54, 4);
  z54 = op.get_value(3);
  z53 = 2;

  //*
  op.multiply_inplace(z53, z54);
  BOOST_CHECK_EQUAL(z53, 1);
  z53 = 2;
  op.multiply_inplace(z53, 3);
  BOOST_CHECK_EQUAL(z53, 1);
  z53 = 2;
  op.multiply_inplace(z54, 3);
  BOOST_CHECK_EQUAL(z54, 4);
  z54 = op.get_value(3);
  op.multiply_inplace(z53, 7);
  BOOST_CHECK_EQUAL(z53, 4);
  z53 = 2;
  op.multiply_inplace(z54, 7);
  BOOST_CHECK_EQUAL(z54, 1);
}

template <class Z2>
void test_z2_standard_field_properties(Z2& op) {
  unsigned int z21 = 7;
  unsigned int z22 = 2;

  BOOST_CHECK_EQUAL(op.get_inverse(z21), 1);
  BOOST_CHECK_EQUAL(op.get_inverse(z22), 0);
  BOOST_CHECK(op.get_partial_inverse(z21, 35) == std::make_pair(typename Z2::Element(1), 35u));
  BOOST_CHECK(op.get_partial_inverse(z22, 35) == std::make_pair(typename Z2::Element(0), 35u));

  BOOST_CHECK_EQUAL(op.get_additive_identity(), 0);
  BOOST_CHECK_EQUAL(op.get_multiplicative_identity(), 1);
  BOOST_CHECK_EQUAL(op.get_partial_multiplicative_identity(35), 1);

  BOOST_CHECK_EQUAL(op.get_characteristic(), 2);

  BOOST_CHECK_EQUAL(op.get_value(z21), 1);
  BOOST_CHECK_EQUAL(op.get_value(z22), 0);
}

template <class Z5>
void test_z5_standard_field_properties(Z5& op) {
  unsigned int z51 = 7;
  unsigned int z52 = 3;

  BOOST_CHECK_EQUAL(op.get_inverse(z51), 3);
  BOOST_CHECK_EQUAL(op.get_inverse(z52), 2);
  BOOST_CHECK(op.get_partial_inverse(z51, 35) == std::make_pair(3u, 35u));
  BOOST_CHECK(op.get_partial_inverse(z52, 35) == std::make_pair(2u, 35u));

  BOOST_CHECK_EQUAL(op.get_additive_identity(), 0);

  BOOST_CHECK_EQUAL(op.get_multiplicative_identity(), 1);
  BOOST_CHECK_EQUAL(op.get_partial_multiplicative_identity(35), 1);

  BOOST_CHECK_EQUAL(op.get_characteristic(), 5);

  BOOST_CHECK_EQUAL(op.get_value(z51), 2);
  BOOST_CHECK_EQUAL(op.get_value(z52), 3);
}

template <class Z7>
void test_z7_standard_field_properties(Z7& op) {
  unsigned int z71 = 8;
  unsigned int z72 = 3;

  BOOST_CHECK_EQUAL(op.get_inverse(z71), 1);
  BOOST_CHECK_EQUAL(op.get_inverse(z72), 5);
  BOOST_CHECK(op.get_partial_inverse(z71, 35) == std::make_pair(1u, 35u));
  BOOST_CHECK(op.get_partial_inverse(z72, 35) == std::make_pair(5u, 35u));

  BOOST_CHECK_EQUAL(op.get_additive_identity(), 0);

  BOOST_CHECK_EQUAL(op.get_multiplicative_identity(), 1);
  BOOST_CHECK_EQUAL(op.get_partial_multiplicative_identity(35), 1);

  BOOST_CHECK_EQUAL(op.get_characteristic(), 7);

  BOOST_CHECK_EQUAL(op.get_value(z71), 1);
  BOOST_CHECK_EQUAL(op.get_value(z72), 3);
}

BOOST_AUTO_TEST_CASE(Field_operators_operation) {
  Z2_field_operators z2op;
  test_z2_standard_field_operators(z2op);
  test_z2_standard_field_inplace_operators(z2op);

  Zp_field_operators zpop;
  zpop.set_characteristic(2);
  test_z2_standard_field_operators(zpop);
  test_z2_standard_field_inplace_operators(zpop);
  zpop.set_characteristic(5);
  test_z5_standard_field_operators(zpop);
  test_z5_standard_field_inplace_operators(zpop);
}

BOOST_AUTO_TEST_CASE(Field_operators_properties) {
  Z2_field_operators z2op;
  test_z2_standard_field_properties(z2op);

  Zp_field_operators zpop;
  zpop.set_characteristic(2);
  test_z2_standard_field_properties(zpop);
  zpop.set_characteristic(5);
  test_z5_standard_field_properties(zpop);
  zpop.set_characteristic(7);
  test_z7_standard_field_properties(zpop);
}

template <class MF>
void test_multi_field_operators(MF& op) {
  using T = typename MF::Element;

  T m1(5005);
  T m2(5007);

  // e * m + a
  BOOST_CHECK_EQUAL(op.multiply_and_add(m1, m2, 3), 3);

  //(e + a) * m
  BOOST_CHECK_EQUAL(op.add_and_multiply(m1, m2, 3), 6);

  //+
  BOOST_CHECK_EQUAL(op.add(m1, m2), T(2));
  BOOST_CHECK_EQUAL(op.add(m1, 3), T(3));
  BOOST_CHECK_EQUAL(op.add(m2, 3), T(5));
  BOOST_CHECK_EQUAL(op.add(6, m1), T(6));
  BOOST_CHECK_EQUAL(op.add(6, m2), T(8));
  m1 = op.add(m1, 3);
  BOOST_CHECK_EQUAL(m1, T(3));
  m1 = op.add(m1, m2);
  BOOST_CHECK_EQUAL(m1, T(5));

  //-
  BOOST_CHECK_EQUAL(op.subtract(m1, m2), T(3));
  BOOST_CHECK_EQUAL(op.subtract(m1, 3), T(2));
  BOOST_CHECK_EQUAL(op.subtract(m2, 3), T(5004));
  BOOST_CHECK_EQUAL(op.subtract(6, m1), T(1));
  BOOST_CHECK_EQUAL(op.subtract(6, m2), T(4));
  m2 = op.subtract(m2, 3);
  BOOST_CHECK_EQUAL(m2, T(5004));
  m2 = op.subtract(m2, m1);
  BOOST_CHECK_EQUAL(m2, T(4999));

  //*
  BOOST_CHECK_EQUAL(op.multiply(m1, m2), T(4975));
  BOOST_CHECK_EQUAL(op.multiply(m1, 3), T(15));
  BOOST_CHECK_EQUAL(op.multiply(m2, 3), T(4987));
  BOOST_CHECK_EQUAL(op.multiply(6, m1), T(30));
  BOOST_CHECK_EQUAL(op.multiply(6, m2), T(4969));
  m1 = op.multiply(m1, 3);
  BOOST_CHECK_EQUAL(m1, T(15));
  m1 = op.multiply(m1, m2);
  BOOST_CHECK_EQUAL(m1, T(4915));

  //==
  BOOST_CHECK(!op.are_equal(m1, m2));
  m2 = op.subtract(m2, 84);
  BOOST_CHECK(op.are_equal(m1, T(4915)));
  BOOST_CHECK(op.are_equal(m1, m2));
}

template <class MF>
void test_multi_field_inplace_operators(MF& op) {
  using T = typename MF::Element;

  T m1(5005);
  T m2(5007);
  T m3(3);

  // e * m + a
  op.multiply_and_add_inplace_front(m1, m2, 3);
  BOOST_CHECK_EQUAL(m1, 3);
  m1 = 5005;
  op.multiply_and_add_inplace_back(m1, m2, m3);
  BOOST_CHECK_EQUAL(m3, 3);
  m3 = 3;

  //(e + a) * m
  op.add_and_multiply_inplace_front(m1, m2, 3);
  BOOST_CHECK_EQUAL(m1, 6);
  m1 = 5005;
  op.add_and_multiply_inplace_back(m1, m2, m3);
  BOOST_CHECK_EQUAL(m3, 6);
  m3 = 3;

  //+
  op.add_inplace(m1, m2);
  BOOST_CHECK_EQUAL(m1, T(2));
  m1 = 5005;
  op.add_inplace(m1, 3);
  BOOST_CHECK_EQUAL(m1, T(3));
  m1 = 5005;
  op.add_inplace(m2, 3);
  BOOST_CHECK_EQUAL(m2, T(5));
  m2 = 5007;
  op.add_inplace(m1, 6);
  BOOST_CHECK_EQUAL(m1, T(6));
  m1 = 5005;
  op.add_inplace(m2, 6);
  BOOST_CHECK_EQUAL(m2, T(8));
  m2 = 5007;
  m1 = 5;

  //-
  op.subtract_inplace_front(m1, m2);
  BOOST_CHECK_EQUAL(m1, T(3));
  m1 = 5;
  op.subtract_inplace_front(m1, 3);
  BOOST_CHECK_EQUAL(m1, T(2));
  m1 = 5;
  op.subtract_inplace_front(m2, 3);
  BOOST_CHECK_EQUAL(m2, T(5004));
  m2 = 5007;
  op.subtract_inplace_back(6, m1);
  BOOST_CHECK_EQUAL(m1, T(1));
  m1 = 5;
  op.subtract_inplace_back(6, m2);
  BOOST_CHECK_EQUAL(m2, T(4));
  m2 = 4999;

  //*
  op.multiply_inplace(m1, m2);
  BOOST_CHECK_EQUAL(m1, T(4975));
  m1 = 5;
  op.multiply_inplace(m1, 3);
  BOOST_CHECK_EQUAL(m1, T(15));
  m1 = 5;
  op.multiply_inplace(m2, 3);
  BOOST_CHECK_EQUAL(m2, T(4987));
  m2 = 4999;
  op.multiply_inplace(m1, 6);
  BOOST_CHECK_EQUAL(m1, T(30));
  m1 = 5;
  op.multiply_inplace(m2, 6);
  BOOST_CHECK_EQUAL(m2, T(4969));
}

template <class MF>
void test_multi_field_properties(MF& op) {
  using T = typename MF::Element;

  T m1(1);
  T m2(7);

  BOOST_CHECK_EQUAL(op.get_inverse(m1), T(1));
  BOOST_CHECK_EQUAL(op.get_inverse(m2), T(2758));
  BOOST_CHECK(op.get_partial_inverse(m1, 35) == std::make_pair(T(1716), T(35)));
  BOOST_CHECK(op.get_partial_inverse(m2, 35) == std::make_pair(T(3003), T(5)));

  BOOST_CHECK_EQUAL(op.get_additive_identity(), T(0));
  BOOST_CHECK_EQUAL(op.get_multiplicative_identity(), T(1));
  BOOST_CHECK_EQUAL(op.get_partial_multiplicative_identity(7), T(715));

  BOOST_CHECK_EQUAL(op.get_characteristic(), 5005);

  BOOST_CHECK_EQUAL(op.get_value(m1), 1);
  BOOST_CHECK_EQUAL(op.get_value(m2), 7);
}

BOOST_AUTO_TEST_CASE(Multi_Field_operators_operation) {
#ifdef PM_GMP_FOUND
  Multi_field_operators mfop;
  mfop.set_characteristic(5, 13);
  test_multi_field_operators(mfop);
  test_multi_field_inplace_operators(mfop);
#endif
  Multi_field_operators_with_small_characteristics smfop;
  smfop.set_characteristic(5, 13);
  test_multi_field_operators(smfop);
  test_multi_field_inplace_operators(smfop);
}

BOOST_AUTO_TEST_CASE(Multi_Field_operators_properties) {
  Multi_field_operators_with_small_characteristics smfop;
  smfop.set_characteristic(5, 13);
  test_multi_field_properties(smfop);
#ifdef PM_GMP_FOUND
  Multi_field_operators mfop;
  mfop.set_characteristic(5, 13);
  test_multi_field_properties(mfop);

  mfop.set_characteristic(3, 30);
  smfop.set_characteristic(3, 30);

  BOOST_CHECK_EQUAL(mfop.get_characteristic(), smfop.get_characteristic());                            // == 3234846615
  BOOST_CHECK_EQUAL(mfop.get_partial_inverse(2, 35).first, smfop.get_partial_inverse(2, 35).first);    // == 2033332158
  BOOST_CHECK_EQUAL(mfop.get_partial_inverse(2, 35).second, smfop.get_partial_inverse(2, 35).second);  // == 2033332158
  BOOST_CHECK_EQUAL(mfop.get_partial_multiplicative_identity(35), smfop.get_partial_multiplicative_identity(35));
#endif
}

namespace {

using ll = long long int;
using ull = unsigned long long int;

ll ref_mod(ll v, ll p) {
  const ll r = v % p;
  return r < 0 ? r + p : r;  // no overflow, even for p close to the maximal value of ll
}

template <class T>
ull to_ull(const T& x) {
  return static_cast<ull>(x);
}
#ifdef PM_GMP_FOUND
ull to_ull(const mpz_class& x) { return x.get_ui(); }  // unsigned long has 64 bits on LP64 platforms
#endif

template <class E>
E make_element(ull v) {
#ifdef PM_GMP_FOUND
  if constexpr (std::is_same_v<E, mpz_class>) {
    return E(static_cast<unsigned long>(v));
  } else {
    return static_cast<E>(v);
  }
#else
  return static_cast<E>(v);
#endif
}

template <class F, class... Ts>
void for_each_type(F&& f, std::tuple<Ts...>*) {
  (f(Ts{}), ...);
}

using IntegerTypes = std::tuple<std::int8_t, std::uint8_t, unsigned short, int, unsigned int, unsigned long, long long,
                                unsigned long long>;
using IntegerTypes3 = std::tuple<std::int8_t, unsigned short, int, unsigned long long>;

const std::vector<ll> test_values = {-300, -17, -5, -1, 0, 1, 2, 3, 7, 12, 100, 251};

template <class T>
bool representable(ll v) {
  if constexpr (std::is_signed_v<T>) {
    return v >= static_cast<ll>(std::numeric_limits<T>::min()) && v <= static_cast<ll>(std::numeric_limits<T>::max());
  } else {
    return v >= 0 && static_cast<ull>(v) <= static_cast<ull>(std::numeric_limits<T>::max());
  }
}

// Operators with elements of native type (all except the GMP ones). `p` is the characteristic.
template <class Op>
void test_generic_integer_arguments(const Op& op, ll p) {
  using E = typename Op::Element;
  const auto expected = [p](ll v) { return static_cast<E>(ref_mod(v, p)); };

  for_each_type(
      [&](auto t1) {
        using T1 = decltype(t1);
        for (ll va : test_values) {
          if (!representable<T1>(va)) continue;
          const T1 a = static_cast<T1>(va);
          BOOST_CHECK_EQUAL(op.get_value(a), expected(va));
          BOOST_CHECK_EQUAL(op.get_opposite(a), expected(-va));
          for_each_type(
              [&](auto t2) {
                using T2 = decltype(t2);
                for (ll vb : test_values) {
                  if (!representable<T2>(vb)) continue;
                  const T2 b = static_cast<T2>(vb);
                  BOOST_CHECK_EQUAL(op.add(a, b), expected(va + vb));
                  BOOST_CHECK_EQUAL(op.subtract(a, b), expected(va - vb));
                  BOOST_CHECK_EQUAL(op.multiply(a, b), expected(va * vb));
                  BOOST_CHECK_EQUAL(op.are_equal(a, b), ref_mod(va, p) == ref_mod(vb, p));
                  E x = expected(va);  // the stored element is always an Element
                  op.add_inplace(x, b);
                  BOOST_CHECK_EQUAL(x, expected(va + vb));
                  x = expected(va);
                  op.subtract_inplace_front(x, b);
                  BOOST_CHECK_EQUAL(x, expected(va - vb));
                  x = expected(vb);
                  op.subtract_inplace_back(a, x);  // a - x
                  BOOST_CHECK_EQUAL(x, expected(va - vb));
                  x = expected(va);
                  op.multiply_inplace(x, b);
                  BOOST_CHECK_EQUAL(x, expected(va * vb));
                  for_each_type(
                      [&](auto t3) {
                        using T3 = decltype(t3);
                        for (ll vc : test_values) {
                          if (!representable<T3>(vc)) continue;
                          const T3 c = static_cast<T3>(vc);
                          BOOST_CHECK_EQUAL(op.multiply_and_add(a, b, c), expected(va * vb + vc));
                          BOOST_CHECK_EQUAL(op.add_and_multiply(a, b, c), expected((va + vb) * vc));
                          E y = expected(va);
                          op.multiply_and_add_inplace_front(y, b, c);
                          BOOST_CHECK_EQUAL(y, expected(va * vb + vc));
                          y = expected(va);
                          op.add_and_multiply_inplace_front(y, b, c);
                          BOOST_CHECK_EQUAL(y, expected((va + vb) * vc));
                          y = expected(vc);
                          op.multiply_and_add_inplace_back(a, b, y);  // a * b + y
                          BOOST_CHECK_EQUAL(y, expected(va * vb + vc));
                          y = expected(vc);
                          op.add_and_multiply_inplace_back(a, b, y);  // (a + b) * y
                          BOOST_CHECK_EQUAL(y, expected((va + vb) * vc));
                        }
                      },
                      static_cast<IntegerTypes3*>(nullptr));
                }
              },
              static_cast<IntegerTypes*>(nullptr));
        }
      },
      static_cast<IntegerTypes*>(nullptr));
  BOOST_CHECK_EQUAL(op.get_value(true), expected(1));
  BOOST_CHECK_EQUAL(op.get_value(false), expected(0));
}

// Reduced variants have to give the same results as the variants reducing their arguments.
template <class Op>
void test_reduced_variants(const Op& op, const std::vector<typename Op::Element>& elements) {
  using E = typename Op::Element;
  const auto Q = op.get_characteristic();
  for (const E& a : elements) {
    BOOST_CHECK(op.get_opposite_reduced(a) == op.get_opposite(a));
    BOOST_CHECK(op.get_inverse_reduced(a) == op.get_inverse(a));
    BOOST_CHECK(op.get_partial_inverse_reduced(a, Q) == op.get_partial_inverse(a, Q));
    for (const E& b : elements) {
      BOOST_CHECK(op.add_reduced(a, b) == op.add(a, b));
      BOOST_CHECK(op.subtract_reduced(a, b) == op.subtract(a, b));
      BOOST_CHECK(op.multiply_reduced(a, b) == op.multiply(a, b));
      E x = a;
      op.add_inplace_reduced(x, b);
      BOOST_CHECK(x == op.add(a, b));
      x = a;
      op.subtract_inplace_front_reduced(x, b);
      BOOST_CHECK(x == op.subtract(a, b));
      x = a;
      op.multiply_inplace_reduced(x, b);
      BOOST_CHECK(x == op.multiply(a, b));
      for (const E& c : elements) {
        BOOST_CHECK(op.multiply_and_add_reduced(a, b, c) == op.multiply_and_add(a, b, c));
        x = a;
        op.multiply_and_add_inplace_front_reduced(x, b, c);
        BOOST_CHECK(x == op.multiply_and_add(a, b, c));
        x = c;
        op.multiply_and_add_inplace_back_reduced(a, b, x);
        BOOST_CHECK(x == op.multiply_and_add(a, b, c));
      }
    }
  }
}

template <class Op>
std::vector<typename Op::Element> sample_elements(const Op& op, std::size_t nb) {
  using E = typename Op::Element;
  const ull P = to_ull(op.get_characteristic());
  std::vector<E> res = {make_element<E>(0), make_element<E>(1), make_element<E>(P - 1)};
  ull state = 12345;
  while (res.size() < nb) {
    state = state * 6364136223846793005ull + 1442695040888963407ull;  // LCG
    res.push_back(make_element<E>((state >> 11) % P));
  }
  return res;
}

// Opposite and inverse in a field Z_p.
template <class Op>
void test_field_opposite_and_inverse(const Op& op, ull p) {
  using E = typename Op::Element;
  for (ull x = 0; x < p; ++x) {
    const E e = make_element<E>(x);
    BOOST_CHECK_EQUAL(op.add(e, op.get_opposite(e)), 0);
    BOOST_CHECK_EQUAL(to_ull(op.get_opposite(e)), (p - x) % p);
    E y = e;
    op.get_opposite_inplace(y);
    BOOST_CHECK_EQUAL(y, op.get_opposite(e));
    if (x == 0) {
      BOOST_CHECK_EQUAL(op.get_inverse(e), 0);
    } else {
      BOOST_CHECK_EQUAL(op.multiply(e, op.get_inverse(e)), 1);
    }
  }
}

// Semantics of the partial inverses and partial identities of a multi-field with primes `primes`, exhaustive.
template <class Op>
void test_multi_field_partial_inverses(const Op& op, const std::vector<ull>& primes) {
  using E = typename Op::Element;
  ull P = 1;
  for (ull p : primes) P *= p;
  BOOST_CHECK_EQUAL(to_ull(op.get_characteristic()), P);
  const std::size_t k = primes.size();
  for (std::size_t mask = 1; mask < (std::size_t(1) << k); ++mask) {
    ull Q = 1;
    for (std::size_t i = 0; i < k; ++i)
      if (mask & (std::size_t(1) << i)) Q *= primes[i];
    if (Q != P) {
      const ull id = to_ull(op.get_partial_multiplicative_identity(make_element<E>(Q)));
      for (ull p : primes) BOOST_CHECK_EQUAL(id % p, (Q % p == 0) ? 1u : 0u);
    }
    for (ull e = 0; e < P; ++e) {
      ull expectedQT = 1;
      for (ull p : primes)
        if (Q % p == 0 && e % p != 0) expectedQT *= p;
      const auto res = op.get_partial_inverse(make_element<E>(e), make_element<E>(Q));
      if (expectedQT == 1) {
        BOOST_CHECK_EQUAL(to_ull(res.first), 0u);
        BOOST_CHECK_EQUAL(to_ull(res.second), 1u);
        continue;
      }
      BOOST_CHECK_EQUAL(to_ull(res.second), expectedQT);
      BOOST_CHECK(to_ull(res.first) < P);
      for (ull p : primes) {
        if (expectedQT % p == 0) {
          BOOST_CHECK_EQUAL((e % p) * (to_ull(res.first) % p) % p, 1u);
        } else {
          BOOST_CHECK_EQUAL(to_ull(res.first) % p, 0u);
        }
      }
    }
  }
  BOOST_CHECK_EQUAL(to_ull(op.get_partial_multiplicative_identity(make_element<E>(0))), 1u);
  BOOST_CHECK_EQUAL(to_ull(op.get_partial_multiplicative_identity(make_element<E>(P))), 1u);
  BOOST_CHECK_EQUAL(to_ull(op.get_partial_multiplicative_identity(make_element<E>(1))), 0u);
  for (ull e = 0; e < P; e += (P > 100 ? 7 : 1)) {  // opposites and inverses
    const E x = make_element<E>(e);
    BOOST_CHECK_EQUAL(op.add(x, op.get_opposite(x)), 0);
    ull g = e, h = P;
    while (h) {
      const ull t = g % h;
      g = h;
      h = t;
    }
    if (g == 1) BOOST_CHECK_EQUAL(op.multiply(x, op.get_inverse(x)), 1);
  }
}

// Multiplication by a fixed element.
template <class Op>
void test_prepared_multiplier(const Op& op) {
  using E = typename Op::Element;
  const auto elements = sample_elements(op, 12);
  for (const E& w : elements) {
    const auto prep = op.prepare_multiplier(w);
    BOOST_CHECK(prep.value == w);
    for (const E& x : elements) {
      BOOST_CHECK(op.multiply_prepared(x, prep) == op.multiply(x, w));
      for (const E& a : elements) BOOST_CHECK(op.multiply_and_add_prepared(x, prep, a) == op.multiply_and_add(x, w, a));
    }
    // any integer type and any value, also negative ones, or not reduced
    for (ll v : test_values) {
      BOOST_CHECK(op.multiply_prepared(v, prep) == op.multiply(v, w));
      BOOST_CHECK(op.multiply_prepared(static_cast<std::int16_t>(v), prep) == op.multiply(v, w));
      BOOST_CHECK(op.multiply_and_add_prepared(v, prep, -v) == op.multiply_and_add(v, w, -v));
    }
    BOOST_CHECK(op.multiply_prepared(std::numeric_limits<unsigned int>::max(), prep) ==
                op.multiply(std::numeric_limits<unsigned int>::max(), w));
    BOOST_CHECK(op.multiply_prepared(std::numeric_limits<ull>::max(), prep) ==
                op.multiply(std::numeric_limits<ull>::max(), w));
  }
  BOOST_CHECK(op.prepare_multiplier(-1).value == op.get_value(-1));
}

}  // namespace

BOOST_AUTO_TEST_CASE(Field_operators_generic_integer_types) {
  Z2_field_operators z2;
  test_generic_integer_arguments(z2, 2);

  for (unsigned int p : {2u, 3u, 5u, 13u, 127u}) {
    Zp_field_operators<unsigned int> zp(p);
    test_generic_integer_arguments(zp, p);
  }
  Zp_field_operators<std::uint8_t> zp8(127);
  test_generic_integer_arguments(zp8, 127);
  Zp_field_operators<std::uint8_t> zp8_2(2);
  test_generic_integer_arguments(zp8_2, 2);
  Zp_field_operators<std::uint16_t> zp16(251);
  test_generic_integer_arguments(zp16, 251);
  Zp_field_operators<std::uint16_t> zp16_big(32749);
  test_generic_integer_arguments(zp16_big, 32749);
  Zp_field_operators<std::uint32_t> zp32(2147483647u);
  test_generic_integer_arguments(zp32, 2147483647ll);
  Zp_field_operators<std::uint64_t> zp64(2305843009213693951ull);
  test_generic_integer_arguments(zp64, 2305843009213693951ll);
  Zp_field_operators<std::uint64_t> zp64_max(9223372036854775783ull);  // largest prime below 2^63
  test_generic_integer_arguments(zp64_max, 9223372036854775783ll);

  // the characteristic of a multi-field is the product of the primes
  Multi_field_operators_with_small_characteristics<std::uint8_t> m8(2, 7);
  test_generic_integer_arguments(m8, 210);
  Multi_field_operators_with_small_characteristics<std::uint16_t> m16(2, 13);
  test_generic_integer_arguments(m16, 30030);
  Multi_field_operators_with_small_characteristics<std::uint32_t> m32(2, 23);
  test_generic_integer_arguments(m32, 223092870);
  Multi_field_operators_with_small_characteristics<std::uint32_t> m32_big(3, 29);  // above 2^31
  test_generic_integer_arguments(m32_big, 3234846615ll);
  Multi_field_operators_with_small_characteristics<std::uint64_t> m64(2, 47);
  test_generic_integer_arguments(m64, 614889782588491410ll);
}

BOOST_AUTO_TEST_CASE(Field_operators_reduced_variants) {
  Z2_field_operators z2;
  test_reduced_variants(z2, {false, true});

  for (unsigned int p : {2u, 3u, 7u, 13u}) {
    Zp_field_operators<unsigned int> zp(p);
    std::vector<unsigned int> all;
    for (unsigned int x = 0; x < p; ++x) all.push_back(x);
    test_reduced_variants(zp, all);
  }
  Zp_field_operators<std::uint8_t> zp8(101);
  test_reduced_variants(zp8, sample_elements(zp8, 14));
  Zp_field_operators<std::uint16_t> zp16(32749);
  test_reduced_variants(zp16, sample_elements(zp16, 14));
  Zp_field_operators<std::uint32_t> zp32(2147483647u);
  test_reduced_variants(zp32, sample_elements(zp32, 14));
  Zp_field_operators<std::uint32_t> zp32_notable(1000003u);  // inverses computed on demand
  test_reduced_variants(zp32_notable, sample_elements(zp32_notable, 14));
  Zp_field_operators<std::uint64_t> zp64(2305843009213693951ull);
  test_reduced_variants(zp64, sample_elements(zp64, 14));

  Multi_field_operators_with_small_characteristics<std::uint8_t> m8(2, 7);
  test_reduced_variants(m8, sample_elements(m8, 14));
  Multi_field_operators_with_small_characteristics<std::uint32_t> m32(2, 23);
  test_reduced_variants(m32, sample_elements(m32, 14));
  Multi_field_operators_with_small_characteristics<std::uint64_t> m64(2, 47);
  test_reduced_variants(m64, sample_elements(m64, 14));
}

BOOST_AUTO_TEST_CASE(Field_operators_opposite_and_inverse) {
  Z2_field_operators z2;
  test_field_opposite_and_inverse(z2, 2);
  for (unsigned int p : {2u, 3u, 5u, 7u, 13u, 101u, 251u}) {
    Zp_field_operators<unsigned int> zp(p);
    test_field_opposite_and_inverse(zp, p);
    Zp_field_operators<std::uint64_t> zp64(p);
    test_field_opposite_and_inverse(zp64, p);
  }
  Zp_field_operators<std::uint8_t> zp8(127);
  test_field_opposite_and_inverse(zp8, 127);
  Zp_field_operators<std::uint16_t> zp16(32749);
  test_field_opposite_and_inverse(zp16, 32749);
  Zp_field_operators<std::uint32_t> zp_table_limit(65521);  // largest prime with a table of inverses
  test_field_opposite_and_inverse(zp_table_limit, 65521);
  Zp_field_operators<std::uint32_t> zp_no_table(65537);  // inverses computed on demand
  test_field_opposite_and_inverse(zp_no_table, 65537);

  // large characteristics: spot checks
  Zp_field_operators<std::uint64_t> zp61(2305843009213693951ull);  // 2^61 - 1
  BOOST_CHECK_EQUAL(zp61.get_inverse(2), 1152921504606846976ull);  // 2^60
  BOOST_CHECK_EQUAL(zp61.multiply(2305843009213693950ull, 2305843009213693950ull), 1);
  BOOST_CHECK_EQUAL(zp61.get_opposite(1), 2305843009213693950ull);
  BOOST_CHECK_EQUAL(zp61.add(2305843009213693950ull, 1), 0);
  Zp_field_operators<std::uint64_t> zp63(9223372036854775783ull);  // largest prime below 2^63
  BOOST_CHECK_EQUAL(zp63.get_inverse(2), 4611686018427387892ull);  // (p + 1) / 2
  BOOST_CHECK_EQUAL(zp63.multiply(9223372036854775782ull, 9223372036854775782ull), 1);
  BOOST_CHECK_EQUAL(zp63.subtract(0, 1), 9223372036854775782ull);
  Zp_field_operators<std::uint32_t> zp31(2147483647u);
  BOOST_CHECK_EQUAL(zp31.get_inverse(2), 1073741824u);
  BOOST_CHECK_EQUAL(zp31.multiply(2147483646u, 2147483646u), 1u);

  // multi-fields
  Multi_field_operators_with_small_characteristics<std::uint8_t> m8(2, 7);
  test_multi_field_partial_inverses(m8, {2, 3, 5, 7});
  Multi_field_operators_with_small_characteristics<std::uint16_t> m16(2, 11);
  test_multi_field_partial_inverses(m16, {2, 3, 5, 7, 11});
  Multi_field_operators_with_small_characteristics<std::uint32_t> m32(2, 11);
  test_multi_field_partial_inverses(m32, {2, 3, 5, 7, 11});
  Multi_field_operators_with_small_characteristics<std::uint64_t> m64(2, 11);
  test_multi_field_partial_inverses(m64, {2, 3, 5, 7, 11});
  Multi_field_operators_with_small_characteristics<std::uint64_t> m64_single(65521, 65521);
  test_multi_field_partial_inverses(m64_single, {65521});
#ifdef PM_GMP_FOUND
  Multi_field_operators gmp(2, 11);
  test_multi_field_partial_inverses(gmp, {2, 3, 5, 7, 11});
#endif
}

BOOST_AUTO_TEST_CASE(Field_operators_element_types) {
  // largest allowed characteristics
  BOOST_CHECK_EQUAL(Zp_field_operators<std::uint8_t>(127).get_characteristic(), 127);
  BOOST_CHECK_EQUAL(Zp_field_operators<std::uint16_t>(32749).get_characteristic(), 32749);
  BOOST_CHECK_EQUAL(Zp_field_operators<std::uint32_t>(2147483647u).get_characteristic(), 2147483647u);
  BOOST_CHECK_EQUAL(Zp_field_operators<std::uint64_t>(9223372036854775783ull).get_characteristic(),
                    9223372036854775783ull);

  // exhaustive on 8 bits, for all primes
  for (unsigned int p = 2; p < 128; ++p) {
    bool prime = true;
    for (unsigned int d = 2; d * d <= p; ++d) prime = prime && p % d != 0;
    if (!prime) continue;
    Zp_field_operators<std::uint8_t> op(static_cast<std::uint8_t>(p));
    for (unsigned int a = 0; a < 256; ++a) {
      for (unsigned int b = 0; b < 256; ++b) {
        const auto A = static_cast<std::uint8_t>(a);
        const auto B = static_cast<std::uint8_t>(b);
        BOOST_CHECK_EQUAL(op.add(A, B), (a % p + b % p) % p);
        BOOST_CHECK_EQUAL(op.multiply(A, B), (a % p) * (b % p) % p);
        BOOST_CHECK_EQUAL(op.subtract(A, B), (a % p + p - b % p) % p);
      }
    }
  }
  // the values of the type, which are not reduced
  Zp_field_operators<std::uint8_t> op7(7);
  BOOST_CHECK_EQUAL(op7.get_value(std::numeric_limits<std::uint8_t>::max()), 3);  // 255 = 36 * 7 + 3
  Zp_field_operators<std::uint16_t> op251(251);
  BOOST_CHECK_EQUAL(op251.get_value(std::numeric_limits<std::uint16_t>::max()), 65535 % 251);
  BOOST_CHECK_EQUAL(op251.multiply(std::uint16_t(250), std::uint16_t(250)), 1);
  Zp_field_operators<std::uint32_t> op5(5);
  BOOST_CHECK_EQUAL(op5.get_value(std::numeric_limits<std::uint32_t>::max()), 0);  // 2^32 - 1 = 4294967295
  Zp_field_operators<std::uint64_t> op5_64(5);
  BOOST_CHECK_EQUAL(op5_64.get_value(std::numeric_limits<std::uint64_t>::max()), 0);
  BOOST_CHECK_EQUAL(op5_64.get_value(std::numeric_limits<std::int64_t>::min()), 2);  // -2^63 = -(5 * k + 3)
  BOOST_CHECK_EQUAL(op5_64.get_value(std::numeric_limits<std::int64_t>::max()), 2);  // 2^63 - 1 = 5 * k + 2

  // 64 bits multi-fields against GMP, whose results are the reference
#ifdef PM_GMP_FOUND
  for (std::pair<int, int> range : {std::make_pair(2, 37), std::make_pair(2, 41), std::make_pair(2, 47),
                                    std::make_pair(5, 53), std::make_pair(2, 2)}) {
    Multi_field_operators_with_small_characteristics<std::uint64_t> small(range.first, range.second);
    Multi_field_operators big(range.first, range.second);
    BOOST_CHECK_EQUAL(mpz_class(static_cast<unsigned long>(small.get_characteristic())), big.get_characteristic());
    const auto elements = sample_elements(small, 12);
    for (std::uint64_t a : elements) {
      const mpz_class A(static_cast<unsigned long>(a));
      BOOST_CHECK_EQUAL(mpz_class(static_cast<unsigned long>(small.get_opposite(a))), big.get_opposite(A));
      for (std::uint64_t b : elements) {
        const mpz_class B(static_cast<unsigned long>(b));
        BOOST_CHECK_EQUAL(mpz_class(static_cast<unsigned long>(small.add(a, b))), big.add(A, B));
        BOOST_CHECK_EQUAL(mpz_class(static_cast<unsigned long>(small.multiply(a, b))), big.multiply(A, B));
        BOOST_CHECK_EQUAL(mpz_class(static_cast<unsigned long>(small.subtract(a, b))), big.subtract(A, B));
        const auto rs = small.get_partial_inverse(a, small.get_characteristic());
        const auto rb = big.get_partial_inverse(A, big.get_characteristic());
        BOOST_CHECK_EQUAL(mpz_class(static_cast<unsigned long>(rs.first)), rb.first);
        BOOST_CHECK_EQUAL(mpz_class(static_cast<unsigned long>(rs.second)), rb.second);
      }
    }
  }
#endif
}

namespace {

template <class Op>
void test_multi_field_invalid_intervals(const std::vector<std::pair<int, int> >& invalid) {
  for (const auto& r : invalid) {
    Op op;
    BOOST_CHECK_THROW(op.set_characteristic(r.first, r.second), std::invalid_argument);
    BOOST_CHECK_THROW((void)Op(r.first, r.second), std::invalid_argument);
  }
  // strong exception guarantee: a failure leaves the object as it was
  Op op(2, 3);
  for (const auto& r : invalid) BOOST_CHECK_THROW(op.set_characteristic(r.first, r.second), std::invalid_argument);
  BOOST_CHECK_EQUAL(to_ull(op.get_characteristic()), 6u);
  BOOST_CHECK_EQUAL(op.multiply(make_element<typename Op::Element>(5), make_element<typename Op::Element>(5)), 1);
}

template <class Op, class Characteristic>
void test_zp_invalid_characteristics(const std::vector<Characteristic>& invalid) {
  for (Characteristic c : invalid) {
    Op op;
    BOOST_CHECK_THROW(op.set_characteristic(c), std::invalid_argument);
    BOOST_CHECK_THROW((void)Op(c), std::invalid_argument);
  }
  Op op(static_cast<Characteristic>(5));
  for (Characteristic c : invalid) BOOST_CHECK_THROW(op.set_characteristic(c), std::invalid_argument);
  BOOST_CHECK_EQUAL(op.get_characteristic(), 5);  // strong exception guarantee
  BOOST_CHECK_EQUAL(op.multiply(4, 4), 1);
  BOOST_CHECK_EQUAL(op.get_inverse(2), 3);
}

}  // namespace

BOOST_AUTO_TEST_CASE(Field_operators_errors) {
  // not a prime number (561 and 3215031751 are pseudo-primes to some bases)
  test_zp_invalid_characteristics<Zp_field_operators<unsigned int>, unsigned int>(
      {1u, 4u, 9u, 15u, 100u, 561u, 65535u, 65536u, 1000001u});
  test_zp_invalid_characteristics<Zp_field_operators<std::uint64_t>, std::uint64_t>(
      {1ull, 4ull, 561ull, 3215031751ull, 1000000007ull * 3ull, 9223372036854775807ull});
  // the characteristic has to be below 2^(bits - 1), even if it is prime
  test_zp_invalid_characteristics<Zp_field_operators<std::uint8_t>, std::uint8_t>(
      {std::uint8_t(1), std::uint8_t(4), std::uint8_t(100), std::uint8_t(128), std::uint8_t(251), std::uint8_t(255)});
  test_zp_invalid_characteristics<Zp_field_operators<std::uint16_t>, std::uint16_t>(
      {std::uint16_t(1), std::uint16_t(561), std::uint16_t(32768), std::uint16_t(65521), std::uint16_t(65535)});
  test_zp_invalid_characteristics<Zp_field_operators<std::uint32_t>, std::uint32_t>(
      {2147483648u, 4294967291u, 4294967295u});
  test_zp_invalid_characteristics<Zp_field_operators<std::uint64_t>, std::uint64_t>(
      {9223372036854775808ull, 18446744073709551557ull, 18446744073709551615ull});

  // not initialized
  BOOST_CHECK_EQUAL(Zp_field_operators<>().get_characteristic(), Zp_field_operators<>::nullCharacteristic);
  BOOST_CHECK_EQUAL(Zp_field_operators<>::nullCharacteristic, 0);

  // multi-fields: invalid intervals, or such that the product of the primes does not fit in the element type
  const std::vector<std::pair<int, int> > invalid = {{24, 28}, {10, 2}, {1, 1}, {8, 8}, {-5, 1}, {0, 0}};
  auto with = [&](std::vector<std::pair<int, int> > more) {
    more.insert(more.end(), invalid.begin(), invalid.end());
    return more;
  };
  test_multi_field_invalid_intervals<Multi_field_operators_with_small_characteristics<std::uint8_t> >(
      with({{2, 11}, {2, 13}}));  // 2310 > 255
  test_multi_field_invalid_intervals<Multi_field_operators_with_small_characteristics<std::uint16_t> >(
      with({{2, 17}}));  // 510510 > 65535
  test_multi_field_invalid_intervals<Multi_field_operators_with_small_characteristics<std::uint32_t> >(
      with({{2, 29}, {2, 31}}));  // 6469693230 > 2^32
  test_multi_field_invalid_intervals<Multi_field_operators_with_small_characteristics<std::uint64_t> >(
      with({{2, 53}, {3, 53}, {2, 59}}));  // above 2^63
#ifdef PM_GMP_FOUND
  test_multi_field_invalid_intervals<Multi_field_operators>(invalid);
#endif

  // limits which are accepted
  BOOST_CHECK_EQUAL(Multi_field_operators_with_small_characteristics<std::uint8_t>(2, 7).get_characteristic(), 210);
  BOOST_CHECK_EQUAL(Multi_field_operators_with_small_characteristics<std::uint8_t>(251, 251).get_characteristic(), 251);
  BOOST_CHECK_EQUAL(Multi_field_operators_with_small_characteristics<std::uint32_t>(3, 29).get_characteristic(),
                    3234846615u);
  BOOST_CHECK_EQUAL(Multi_field_operators_with_small_characteristics<std::uint64_t>(5, 53).get_characteristic(),
                    5431526412865007455ull);
  BOOST_CHECK_EQUAL(Multi_field_operators_with_small_characteristics<std::uint64_t>(-10, 5).get_characteristic(), 30u);
}

BOOST_AUTO_TEST_CASE(Field_operators_prepared_multiplier) {
  for (unsigned int p : {2u, 3u, 5u, 46337u, 1000003u, 2147483647u}) {
    Zp_field_operators<std::uint32_t> op(p);
    test_prepared_multiplier(op);
  }
  Zp_field_operators<std::uint8_t> op8(127);
  test_prepared_multiplier(op8);
  Zp_field_operators<std::uint8_t> op8_2(2);
  test_prepared_multiplier(op8_2);
  Zp_field_operators<std::uint16_t> op16(32749);
  test_prepared_multiplier(op16);
  Zp_field_operators<std::uint64_t> op64(2305843009213693951ull);
  test_prepared_multiplier(op64);
  Zp_field_operators<std::uint64_t> op64_max(9223372036854775783ull);
  test_prepared_multiplier(op64_max);

  Multi_field_operators_with_small_characteristics<std::uint8_t> m8(2, 7);
  test_prepared_multiplier(m8);
  Multi_field_operators_with_small_characteristics<std::uint16_t> m16(2, 13);
  test_prepared_multiplier(m16);
  Multi_field_operators_with_small_characteristics<std::uint32_t> m32(2, 23);
  test_prepared_multiplier(m32);
  Multi_field_operators_with_small_characteristics<std::uint32_t> m32_big(3, 29);  // above 2^31
  test_prepared_multiplier(m32_big);
  Multi_field_operators_with_small_characteristics<std::uint64_t> m64(2, 47);
  test_prepared_multiplier(m64);
}

BOOST_AUTO_TEST_CASE(Field_operators_swap_and_copy) {
  Zp_field_operators<unsigned int> a(13), b(70001);  // with and without table of inverses
  swap(a, b);
  BOOST_CHECK_EQUAL(a.get_characteristic(), 70001);
  BOOST_CHECK_EQUAL(b.get_characteristic(), 13);
  BOOST_CHECK_EQUAL(a.get_inverse(2), 35001);  // 2 * 35001 = 70002
  BOOST_CHECK_EQUAL(b.get_inverse(2), 7);      // 2 * 7 = 14
  Zp_field_operators<unsigned int> c(a);
  BOOST_CHECK_EQUAL(c.get_characteristic(), 70001);
  BOOST_CHECK_EQUAL(c.multiply(70000, 70000), 1);
  c = b;
  BOOST_CHECK_EQUAL(c.get_characteristic(), 13);
  BOOST_CHECK_EQUAL(c.get_inverse(5), 8);  // 5 * 8 = 40 = 3 * 13 + 1

  Multi_field_operators_with_small_characteristics<> s1(2, 5), s2(3, 7);
  swap(s1, s2);
  BOOST_CHECK_EQUAL(s1.get_characteristic(), 105);
  BOOST_CHECK_EQUAL(s2.get_characteristic(), 30);
  BOOST_CHECK_EQUAL(s1.get_partial_multiplicative_identity(3), 70);  // 1 modulo 3, 0 modulo 5 and 7
  BOOST_CHECK_EQUAL(s2.get_partial_multiplicative_identity(3), 10);  // 1 modulo 3, 0 modulo 2 and 5
  auto s3 = s1;
  BOOST_CHECK_EQUAL(s3.get_partial_multiplicative_identity(5), 21);  // 1 modulo 5, 0 modulo 3 and 7
#ifdef PM_GMP_FOUND
  Multi_field_operators g1(2, 5), g2(3, 7);
  swap(g1, g2);
  BOOST_CHECK_EQUAL(g1.get_characteristic(), 105);
  BOOST_CHECK_EQUAL(g2.get_characteristic(), 30);
  BOOST_CHECK_EQUAL(g1.get_partial_multiplicative_identity(3), 70);
  BOOST_CHECK_EQUAL(g2.get_partial_multiplicative_identity(3), 10);
#endif
}

#ifdef PM_GMP_FOUND
BOOST_AUTO_TEST_CASE(Multi_Field_operators_gmp_specifics) {
  Multi_field_operators op(2, 13);
  const mpz_class P = op.get_characteristic();
  BOOST_CHECK_EQUAL(P, 30030);

  // any value: not reduced, negative, huge
  const mpz_class huge("123456789012345678901234567890123456789");
  BOOST_CHECK_EQUAL(op.get_value(huge), huge % P);
  BOOST_CHECK_EQUAL(op.get_value(mpz_class(-1)), P - 1);
  BOOST_CHECK_EQUAL(op.get_value(-P), 0);
  BOOST_CHECK_EQUAL(op.get_value(-P - 1), P - 1);
  BOOST_CHECK_EQUAL(op.get_value(-2 * P), 0);
  BOOST_CHECK_EQUAL(op.get_value(P), 0);
  BOOST_CHECK_EQUAL(op.get_value(P + 5), 5);
  BOOST_CHECK_EQUAL(op.get_value(2 * P - 1), P - 1);
  BOOST_CHECK_EQUAL(op.get_value(2 * P), 0);
  BOOST_CHECK_EQUAL(op.get_value(5), 5);
  mpz_class e = -7;
  op.get_value_inplace(e);
  BOOST_CHECK_EQUAL(e, P - 7);
  e = 3 * P + 4;
  op.get_value_inplace(e);
  BOOST_CHECK_EQUAL(e, 4);

  // native integers are converted to mpz_class
  BOOST_CHECK_EQUAL(op.add(5, -7), P - 2);
  BOOST_CHECK_EQUAL(op.subtract(5u, 7ul), P - 2);
  BOOST_CHECK_EQUAL(op.multiply(-3, 4L), P - 12);
  BOOST_CHECK_EQUAL(op.multiply_and_add(-3, 4, 20), 8);
  BOOST_CHECK_EQUAL(op.add_and_multiply(2, -5, 7), P - 21);

  BOOST_CHECK(op.are_equal(mpz_class(-1), P - 1));
  BOOST_CHECK(op.are_equal(0, P));
  BOOST_CHECK(op.are_equal(3 * P + 2, 2));
  BOOST_CHECK(!op.are_equal(1, 2));

  // in place versions, arguments of any value
  mpz_class x = -3;
  op.multiply_and_add_inplace_back(mpz_class(7), mpz_class(-2), x);  // 7 * (-2) + (-3) = -17
  BOOST_CHECK_EQUAL(x, P - 17);
  x = 2 * P + 3;
  op.add_inplace(x, mpz_class(-5));
  BOOST_CHECK_EQUAL(x, P - 2);
  x = 4;
  op.subtract_inplace_back(mpz_class(1), x);  // 1 - 4
  BOOST_CHECK_EQUAL(x, P - 3);

  // reduced variants never produce values out of [0, P)
  const mpz_class last = P - 1;
  BOOST_CHECK_EQUAL(op.add_reduced(last, last), P - 2);
  BOOST_CHECK_EQUAL(op.subtract_reduced(0, last), 1);
  BOOST_CHECK_EQUAL(op.multiply_reduced(last, last), 1);
  BOOST_CHECK_EQUAL(op.get_opposite_reduced(0), 0);
  BOOST_CHECK_EQUAL(op.get_opposite_reduced(1), P - 1);
  x = last;
  op.multiply_and_add_inplace_back_reduced(last, last, x);  // (P - 1)^2 + (P - 1) = P * (P - 1)
  BOOST_CHECK_EQUAL(x, 0);

  // constants
  BOOST_CHECK_EQUAL(Multi_field_operators::get_additive_identity(), 0);
  BOOST_CHECK_EQUAL(Multi_field_operators::get_multiplicative_identity(), 1);
}
#endif

#ifdef GUDHI_DEBUG
// In debug mode, using operators whose characteristic was not set is detected instead of silently giving wrong values.
BOOST_AUTO_TEST_CASE(Field_operators_uninitialized_characteristic) {
  Zp_field_operators<unsigned int> zp;
  BOOST_CHECK_THROW((void)zp.get_value(3), std::logic_error);
  BOOST_CHECK_THROW((void)zp.add(1, 2), std::logic_error);
  Multi_field_operators_with_small_characteristics<> small;
  BOOST_CHECK_THROW((void)small.get_value(3), std::logic_error);
  BOOST_CHECK_THROW((void)small.multiply(1, 2), std::logic_error);
#ifdef PM_GMP_FOUND
  Multi_field_operators big;
  mpz_class e(3);
  BOOST_CHECK_THROW(big.get_value_inplace(e), std::logic_error);
#endif
  zp.set_characteristic(5);  // setting it fixes the problem
  BOOST_CHECK_EQUAL(zp.get_value(7), 2);
}
#endif