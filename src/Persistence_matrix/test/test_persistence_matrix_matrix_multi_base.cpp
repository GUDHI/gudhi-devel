/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Hannah Schreiber
 *
 *    Copyright (C) 2026 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#include <cstdint>
#include <map>
#include <type_traits>  // std::conditional_t
#include <utility>      // std::pair, std::move, std::swap
#include <vector>

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE "persistence_matrix"
#include <boost/test/unit_test.hpp>
#include <boost/mpl/list.hpp>

#include <gudhi/Matrix.h>
#include <gudhi/persistence_matrix_options.h>
#include <gudhi/Fields/Multi_field_operators.h>
#include <gudhi/Fields/Multi_field_small_operators.h>

using Gudhi::persistence_fields::Multi_field_operators;
using Gudhi::persistence_fields::Multi_field_operators_with_small_characteristics;
using Gudhi::persistence_matrix::Column_types;
using Gudhi::persistence_matrix::Default_options;
using Gudhi::persistence_matrix::Matrix;

#ifdef PM_TEST_INTR_LIST
constexpr const Column_types colType = Column_types::INTRUSIVE_LIST;
#else
#ifdef PM_TEST_INTR_SET
constexpr const Column_types colType = Column_types::INTRUSIVE_SET;
#else
#ifdef PM_TEST_LIST
constexpr const Column_types colType = Column_types::LIST;
#else
#ifdef PM_TEST_SET
constexpr const Column_types colType = Column_types::SET;
#else
#ifdef PM_TEST_HEAP
constexpr const Column_types colType = Column_types::HEAP;
#else
#ifdef PM_TEST_UNORD_SET
constexpr const Column_types colType = Column_types::UNORDERED_SET;
#else
#ifdef PM_TEST_NAIVE_VECTOR
constexpr const Column_types colType = Column_types::NAIVE_VECTOR;
#else
#ifdef PM_TEST_SMALL_VECTOR
constexpr const Column_types colType = Column_types::SMALL_VECTOR;
#else  // PM_TEST_VECTOR
constexpr const Column_types colType = Column_types::VECTOR;
#endif
#endif
#endif
#endif
#endif
#endif
#endif
#endif

template <class MultiFieldOperators>
using Multi_field_matrix_options = Default_options<colType, false, MultiFieldOperators>;

template <class MultiFieldOperators>
struct Multi_field_matrix_compression_options : Default_options<colType, false, MultiFieldOperators> {
  static const bool has_column_compression = true;
};

using no_compression_matrices = boost::mpl::list<
    Matrix<Multi_field_matrix_options<Multi_field_operators_with_small_characteristics<std::uint32_t>>>,
    Matrix<Multi_field_matrix_options<Multi_field_operators_with_small_characteristics<std::uint64_t>>>,
    Matrix<Multi_field_matrix_options<Multi_field_operators>>>;

using with_compression_matrices = boost::mpl::list<
    Matrix<Multi_field_matrix_options<Multi_field_operators_with_small_characteristics<std::uint32_t>>>,
    Matrix<Multi_field_matrix_options<Multi_field_operators_with_small_characteristics<std::uint64_t>>>,
    Matrix<Multi_field_matrix_options<Multi_field_operators>>,
    Matrix<Multi_field_matrix_compression_options<Multi_field_operators_with_small_characteristics<std::uint32_t>>>,
    Matrix<Multi_field_matrix_compression_options<Multi_field_operators_with_small_characteristics<std::uint64_t>>>,
    Matrix<Multi_field_matrix_compression_options<Multi_field_operators>>>;

using full_matrices =
    std::conditional_t<colType == Column_types::HEAP, no_compression_matrices, with_compression_matrices>;

// primes: 2, 3 and 5, so the coefficients are computed modulo 2 * 3 * 5 = 30.
// 30 is not a prime: some non zero coefficients are not invertible and some
// products of non zero coefficients are zero (e.g. 15 * 2)
constexpr int min_characteristic = 2;
constexpr int max_characteristic = 5;

template <class Matrix>
using Element_type = typename Matrix::Column::Field_element;
template <class Matrix>
using Entry_rep = std::pair<unsigned int, Element_type<Matrix>>;
template <class Matrix>
using Column_content = std::vector<Entry_rep<Matrix>>;
template <class Matrix>
using Witness = std::vector<Column_content<Matrix>>;

// Same shape as the general matrix of the Zp tests, but with coefficients covering the whole range [0,30).
template <class Matrix>
Witness<Matrix> build_general_matrix() {
  Witness<Matrix> columns;
  columns.emplace_back();
  columns.emplace_back();
  columns.emplace_back();
  columns.push_back({{0, 1}, {1, 7}, {4, 11}});
  columns.emplace_back();
  columns.push_back({{1, 13}, {2, 29}});
  columns.push_back({{0, 17}, {4, 23}});
  columns.push_back({{3, 1}, {4, 19}, {5, 4}});
  columns.push_back({{1, 13}, {2, 29}});
  columns.push_back({{0, 1}, {1, 7}, {4, 11}});
  columns.push_back({{0, 17}, {4, 23}});
  columns.push_back({{0, 1}, {1, 7}, {4, 11}});
  return columns;
}

template <class Matrix>
Matrix build_matrix(const Witness<Matrix>& columns) {
  Matrix m(static_cast<unsigned int>(columns.size()));
  m.set_characteristic(min_characteristic, max_characteristic);
  for (const auto& col : columns) m.insert_column(col);
  return m;
}

template <class Column>
auto get_column_content(const Column& col) {
  using Operators = typename Column::Master::Option_list::Field_coeff_operators;
  using Element = typename Column::Field_element;
  Operators operators(min_characteristic, max_characteristic);

  std::map<unsigned int, Element> entries;
  for (const auto& entry : col) {
    auto p = entries.try_emplace(entry.get_row_index(), 0);
    operators.add_inplace(p.first->second, entry.get_element());
  }

  std::vector<std::pair<unsigned int, Element>> res;
  for (const auto& p : entries) {
    if (p.second != 0) res.push_back(p);
  }
  return res;
}

template <class Matrix>
void test_content_equality(const Witness<Matrix>& witness, Matrix& m) {
  BOOST_CHECK_EQUAL(m.get_number_of_columns(), witness.size());
  for (unsigned int i = 0; i < witness.size(); ++i) {
    const auto& col = m.get_column(i);  // to force the const version
    auto content = get_column_content(col);
    BOOST_REQUIRE_EQUAL(content.size(), witness[i].size());
    for (unsigned int j = 0; j < content.size(); ++j) {
      BOOST_CHECK_EQUAL(content[j].first, witness[i][j].first);
      BOOST_CHECK_EQUAL(content[j].second, witness[i][j].second);
    }
  }
}

template <class Matrix>
void test_multi_constructors() {
  Witness<Matrix> empty;
  Witness<Matrix> columns = build_general_matrix<Matrix>();

  // default constructor
  Matrix m;
  BOOST_CHECK_EQUAL(m.get_number_of_columns(), 0);
  test_content_equality(empty, m);

  // constructor reserving column space
  Matrix mr(5);
  BOOST_CHECK_EQUAL(mr.get_number_of_columns(), 0);
  test_content_equality(empty, mr);

  // multi-field matrices can only be filled once the interval of the characteristics was set
  Matrix mb = build_matrix<Matrix>(columns);
  BOOST_CHECK_EQUAL(mb.get_number_of_columns(), 12);
  test_content_equality(columns, mb);

  // copy constructor
  Matrix mc1(mb);
  Matrix mc2 = mb;
  BOOST_CHECK_EQUAL(mc1.get_number_of_columns(), 12);
  BOOST_CHECK_EQUAL(mc2.get_number_of_columns(), 12);
  test_content_equality(columns, mc1);
  test_content_equality(columns, mc2);

  // move constructor
  Matrix mm(std::move(mb));
  BOOST_CHECK_EQUAL(mm.get_number_of_columns(), 12);
  BOOST_CHECK_EQUAL(mb.get_number_of_columns(), 0);
  test_content_equality(columns, mm);
  test_content_equality(empty, mb);

  // swap
  swap(mm, mb);
  BOOST_CHECK_EQUAL(mm.get_number_of_columns(), 0);
  BOOST_CHECK_EQUAL(mb.get_number_of_columns(), 12);
  test_content_equality(empty, mm);
  test_content_equality(columns, mb);
}

template <class Matrix>
void test_multi_general_insertion() {
  auto columns = build_general_matrix<Matrix>();
  auto col2 = columns.back();
  columns.pop_back();
  auto col1 = columns.back();
  columns.pop_back();

  Matrix m = build_matrix<Matrix>(columns);
  BOOST_CHECK(m.is_zero_entry(1, 0));
  BOOST_CHECK(!m.is_zero_entry(3, 0));
  BOOST_CHECK(m.is_zero_column(0));
  BOOST_CHECK(m.is_zero_column(1));
  BOOST_CHECK(m.is_zero_column(2));
  BOOST_CHECK(!m.is_zero_column(3));
  BOOST_CHECK(m.is_zero_column(4));
  for (unsigned int i = 5; i < 10; ++i) BOOST_CHECK(!m.is_zero_column(i));
  BOOST_CHECK_EQUAL(m.get_number_of_columns(), 10);
  m.insert_column(col1);
  BOOST_CHECK_EQUAL(m.get_number_of_columns(), 11);
  m.insert_column(col2);
  BOOST_CHECK_EQUAL(m.get_number_of_columns(), 12);
  BOOST_CHECK(m.is_zero_entry(1, 0));
  BOOST_CHECK(!m.is_zero_entry(3, 0));
  BOOST_CHECK(m.is_zero_column(0));
  BOOST_CHECK(m.is_zero_column(1));
  BOOST_CHECK(m.is_zero_column(2));
  BOOST_CHECK(!m.is_zero_column(3));
  BOOST_CHECK(m.is_zero_column(4));
  for (unsigned int i = 5; i < 12; ++i) BOOST_CHECK(!m.is_zero_column(i));
  BOOST_CHECK(!m.is_zero_entry(3, 1));

  // column with a single entry
  m.insert_column(3, 7);
  BOOST_CHECK_EQUAL(m.get_number_of_columns(), 13);
  {
    const auto& col = m.get_column(12);
    auto it = col.begin();
    BOOST_CHECK_EQUAL(it->get_row_index(), 3);
    BOOST_CHECK_EQUAL(it->get_element(), 7);
    ++it;
    BOOST_CHECK(it == col.end());
  }

  // the coefficient is stored modulo the product of the characteristics (37 = 7 + 30)
  m.insert_column(4, 37);
  BOOST_CHECK_EQUAL(m.get_number_of_columns(), 14);
  {
    const auto& col = m.get_column(13);
    auto it = col.begin();
    BOOST_CHECK_EQUAL(it->get_row_index(), 4);
    BOOST_CHECK_EQUAL(it->get_element(), 7);
    ++it;
    BOOST_CHECK(it == col.end());
  }
}

template <class Matrix>
void test_multi_base_access() {
  auto columns = build_general_matrix<Matrix>();
  auto col2 = columns.back();
  columns.pop_back();
  auto col1 = columns.back();
  columns.pop_back();

  Matrix m = build_matrix<Matrix>(columns);

  test_content_equality(columns, m);

  m.insert_column(col1);
  columns.push_back(col1);
  m.insert_column(col2);
  columns.push_back(col2);

  test_content_equality(columns, m);
}

// not available with column compression
template <class Matrix>
void test_multi_zeroing() {
  static_assert(!Matrix::Option_list::has_column_compression);
  auto columns = build_general_matrix<Matrix>();
  Matrix m = build_matrix<Matrix>(columns);

  BOOST_CHECK(!m.is_zero_entry(3, 1));
  BOOST_CHECK(!m.is_zero_column(3));
  m.zero_entry(3, 1);
  BOOST_CHECK(m.is_zero_entry(3, 1));
  BOOST_CHECK(!m.is_zero_entry(3, 0));
  BOOST_CHECK(!m.is_zero_column(3));
  m.zero_column(3);
  BOOST_CHECK(m.is_zero_entry(3, 0));
  BOOST_CHECK(m.is_zero_entry(3, 1));
  BOOST_CHECK(m.is_zero_entry(3, 4));
  BOOST_CHECK(m.is_zero_column(3));

  // the other columns are not affected
  BOOST_CHECK(!m.is_zero_column(9));
  BOOST_CHECK(!m.is_zero_entry(9, 1));
}

template <class Matrix>
void test_multi_base_operation() {
  auto columns = build_general_matrix<Matrix>();
  Matrix m = build_matrix<Matrix>(columns);

  test_content_equality(columns, m);

  // col7 += col6
  m.add_to(6, 7);
  columns[7] = {{0, 17}, {3, 1}, {4, 12}, {5, 4}};
  test_content_equality(columns, m);

  // col10 += col3, with a column of the matrix itself as source
  m.add_to(m.get_column(3), 10);
  if constexpr (Matrix::Option_list::has_column_compression) {
    columns[6] = {{0, 18}, {1, 7}, {4, 4}};
  }
  columns[10] = {{0, 18}, {1, 7}, {4, 4}};
  test_content_equality(columns, m);

  if constexpr (!Matrix::Option_list::has_column_compression) {
    // col5 = 3 * col5 + col3
    m.multiply_target_and_add_to(3, 3, 5);
    columns[5] = {{0, 1}, {1, 16}, {2, 27}, {4, 11}};
    test_content_equality(columns, m);

    // col6 += 3 * col3
    m.multiply_source_and_add_to(3, 3, 6);
    columns[6] = {{0, 20}, {1, 21}, {4, 26}};
    test_content_equality(columns, m);

    // col11 += 29 * col9, where 29 is the opposite of 1 and col9 == col11: the result is the zero column
    BOOST_CHECK(!m.is_zero_column(11));
    m.multiply_source_and_add_to(29, 9, 11);
    columns[11] = {};
    test_content_equality(columns, m);
    BOOST_CHECK(m.is_zero_column(11));

    // col7 = 15 * col7 (+ empty column): 15 is not invertible and 15 * 12 and 15 * 4 are both 0 modulo 30, so the
    // corresponding entries have a zero value.
    m.multiply_target_and_add_to(0, 15, 7);
    columns[7] = {{0, 15}, {3, 15}};
    test_content_equality(columns, m);

    // col8 = 10 * col8 (+ empty column)
    m.multiply_target_and_add_to(0, 10, 8);
    columns[8] = {{1, 10}, {2, 20}};
    test_content_equality(columns, m);
  } else {
    // col5 = 3 * col5 + col3 (and col8 too)
    m.multiply_target_and_add_to(m.get_column(3), 3, 5);
    columns[5] = {{0, 1}, {1, 16}, {2, 27}, {4, 11}};
    columns[8] = columns[5];
    test_content_equality(columns, m);

    // col6 += 3 * col3 (and col10 too)
    m.multiply_source_and_add_to(3, m.get_column(3), 6);
    columns[6] = {{0, 21}, {1, 28}, {4, 7}};
    columns[10] = columns[6];
    test_content_equality(columns, m);

    // col5 += 29 * col3 (and col8 too): the entries of row 0 and 4 cancel each other
    m.multiply_source_and_add_to(29, m.get_column(3), 5);
    columns[5] = {{1, 9}, {2, 27}};
    columns[8] = columns[5];
    test_content_equality(columns, m);
    BOOST_CHECK(m.is_zero_entry(5, 0));
    BOOST_CHECK(m.is_zero_entry(8, 4));

    // col7 = 15 * col7 (+ empty column): 15 is not invertible and 15 * 12 and 15 * 4 are both 0 modulo 30
    m.multiply_target_and_add_to(0, 15, 7);
    columns[7] = {{0, 15}, {3, 15}};
    test_content_equality(columns, m);

    // col8 = 7 * col8 (+ empty column) (and col5 too)
    m.multiply_target_and_add_to(0, 7, 8);
    columns[8] = {{1, 3}, {2, 9}};
    columns[5] = columns[8];
    test_content_equality(columns, m);
  }
}

template <class Matrix>
void test_multi_base_entry_range_operation() {
  using Entry = typename Matrix::Matrix_entry;

  auto columns = build_general_matrix<Matrix>();
  Matrix m = build_matrix<Matrix>(columns);

  std::vector<Entry> range;
  range = {Entry(0), Entry(1), Entry(4)};
  range[0].set_element(1);
  range[1].set_element(7);
  range[2].set_element(11);

  test_content_equality(columns, m);

  // col10 += range (and col6 too with column compression)
  m.add_to(range, 10);
  if constexpr (Matrix::Option_list::has_column_compression) {
    columns[6] = {{0, 18}, {1, 7}, {4, 4}};
  }
  columns[10] = {{0, 18}, {1, 7}, {4, 4}};
  test_content_equality(columns, m);

  // col5 = 3 * col5 + range (and col8 too with column compression)
  m.multiply_target_and_add_to(range, 3, 5);
  columns[5] = {{0, 1}, {1, 16}, {2, 27}, {4, 11}};
  if constexpr (Matrix::Option_list::has_column_compression) columns[8] = columns[5];
  test_content_equality(columns, m);

  // col6 += 3 * range (and col10 too with column compression)
  m.multiply_source_and_add_to(3, range, 6);
  if constexpr (Matrix::Option_list::has_column_compression) {
    columns[6] = {{0, 21}, {1, 28}, {4, 7}};
    columns[10] = columns[6];
  } else {
    columns[6] = {{0, 20}, {1, 21}, {4, 26}};
  }
  test_content_equality(columns, m);

  if constexpr (!Matrix::Option_list::has_column_compression) {
    // col11 += 29 * range, where col11 == range: the result is the zero column
    m.multiply_source_and_add_to(29, range, 11);
    columns[11] = {};
    test_content_equality(columns, m);
    BOOST_CHECK(m.is_zero_column(11));
  } else {
    // col5 += 29 * range (and col8 too): the entries of row 0 and 4 cancel each other
    m.multiply_source_and_add_to(29, range, 5);
    columns[5] = {{1, 9}, {2, 27}};
    columns[8] = columns[5];
    test_content_equality(columns, m);
    BOOST_CHECK(m.is_zero_entry(5, 0));
    BOOST_CHECK(m.is_zero_entry(8, 4));
  }
}

template <class Matrix>
void test_multi_const_operation() {
  using C = typename Matrix::Column;
  using Entries = Column_content<Matrix>;
  constexpr bool comp = Matrix::Option_list::has_column_compression;

  // columns outside of a matrix need their own settings, with the characteristics set
  typename Matrix::Column_settings settings;
  settings.operators.set_characteristic(min_characteristic, max_characteristic);

  auto columns = build_general_matrix<Matrix>();
  Matrix m = build_matrix<Matrix>(columns);

  test_content_equality(columns, m);

  const Entries source = {{0, 1}, {1, 7}, {4, 11}};

  // col10 += source (and col6 too with column compression)
  m.add_to(C(source, &settings), 10);  // only works with the const version because of reference
  if constexpr (comp) columns[6] = {{0, 18}, {1, 7}, {4, 4}};
  columns[10] = {{0, 18}, {1, 7}, {4, 4}};
  test_content_equality(columns, m);

  // col5 = 3 * col5 + source (and col8 too with column compression)
  m.multiply_target_and_add_to(C(source, &settings), 3, 5);
  columns[5] = {{0, 1}, {1, 16}, {2, 27}, {4, 11}};
  if constexpr (comp) columns[8] = columns[5];
  test_content_equality(columns, m);

  // col6 += 3 * source (and col10 too with column compression)
  m.multiply_source_and_add_to(3, C(source, &settings), 6);
  if constexpr (comp) {
    columns[6] = {{0, 21}, {1, 28}, {4, 7}};
    columns[10] = columns[6];
  } else {
    columns[6] = {{0, 20}, {1, 21}, {4, 26}};
  }
  test_content_equality(columns, m);

  if constexpr (!comp) {
    // col11 += 29 * source, where col11 == source: the result is the zero column
    m.multiply_source_and_add_to(29, C(source, &settings), 11);
    columns[11] = {};
    test_content_equality(columns, m);
    BOOST_CHECK(m.is_zero_column(11));
  } else {
    // col5 += 29 * source (and col8 too): the entries of row 0 and 4 cancel each other
    m.multiply_source_and_add_to(29, C(source, &settings), 5);
    columns[5] = {{1, 9}, {2, 27}};
    columns[8] = columns[5];
    test_content_equality(columns, m);
    BOOST_CHECK(m.is_zero_entry(5, 0));
    BOOST_CHECK(m.is_zero_entry(8, 4));
  }
}

template <class Matrix>
void test_multi_zero_divisors() {
  using C = typename Matrix::Column;
  using Entry = typename Matrix::Matrix_entry;
  using Entries = Column_content<Matrix>;

  typename Matrix::Column_settings settings;
  settings.operators.set_characteristic(min_characteristic, max_characteristic);

  // 0: {0:1, 1:2, 2:4}, 1: {0:2, 1:4}, 2: empty, 3: {0:3}
  // As 15 * 2 == 15 * 4 == 0 modulo 30, the entries of row 1 and 2 of the first column and all the entries of the
  // second column are nullified by a multiplication with 15, but not the entries 0:1 and 0:3 (15 * 3 == 15).
  Witness<Matrix> columns = {{{0, 1}, {1, 2}, {2, 4}}, {{0, 2}, {1, 4}}, {}, {{0, 3}}};

  // multiplication of the target
  {
    Matrix m = build_matrix<Matrix>(columns);
    m.multiply_target_and_add_to(2, 15, 0);
    BOOST_CHECK(!m.is_zero_column(0));
    BOOST_CHECK(!m.is_zero_entry(0, 0));
    BOOST_CHECK(m.is_zero_entry(0, 1));
    BOOST_CHECK(m.is_zero_entry(0, 2));
    m.multiply_target_and_add_to(2, 15, 1);
    BOOST_CHECK(m.is_zero_entry(1, 0));
    BOOST_CHECK(m.is_zero_entry(1, 1));
    BOOST_CHECK(m.is_zero_column(1));
  }

  // multiplication of the source
  {
    Matrix m = build_matrix<Matrix>(columns);
    m.multiply_source_and_add_to(15, 0, 3);  // col3 = {0:3} + 15 * {0:1, 1:2, 2:4} == {0:18}
    BOOST_CHECK(!m.is_zero_column(3));
    BOOST_CHECK(!m.is_zero_entry(3, 0));
    BOOST_CHECK(m.is_zero_entry(3, 1));
    BOOST_CHECK(m.is_zero_entry(3, 2));
    // TODO: using an empty column as target currently crashes with column compression
    if constexpr (!Matrix::Option_list::has_column_compression) {
      m.multiply_source_and_add_to(15, 1, 2);  // col2 = {} + 15 * {0:2, 1:4} == {}
      BOOST_CHECK(m.is_zero_entry(2, 0));
      BOOST_CHECK(m.is_zero_entry(2, 1));
      BOOST_CHECK(m.is_zero_column(2));
    }
  }

  // same with a range of entries as source
  {
    std::vector<Entry> range = {Entry(0), Entry(1), Entry(2)};
    range[0].set_element(1);
    range[1].set_element(2);
    range[2].set_element(4);

    Matrix m = build_matrix<Matrix>(columns);
    m.multiply_source_and_add_to(15, range, 3);
    BOOST_CHECK(!m.is_zero_column(3));
    BOOST_CHECK(!m.is_zero_entry(3, 0));
    BOOST_CHECK(m.is_zero_entry(3, 1));
    BOOST_CHECK(m.is_zero_entry(3, 2));
    m.multiply_target_and_add_to(range, 15, 0);  // col0 = 15 * {0:1, 1:2, 2:4} + {0:1, 1:2, 2:4} == {0:16, 1:2, 2:4}
    BOOST_CHECK(!m.is_zero_entry(0, 0));
    BOOST_CHECK(!m.is_zero_entry(0, 1));
    BOOST_CHECK(!m.is_zero_entry(0, 2));
    m.multiply_target_and_add_to(range, 15, 1);  // col1 = 15 * {0:2, 1:4} + {0:1, 1:2, 2:4} == {0:1, 1:2, 2:4}
    BOOST_CHECK(!m.is_zero_entry(1, 0));
    BOOST_CHECK(!m.is_zero_entry(1, 1));
    BOOST_CHECK(!m.is_zero_entry(1, 2));
  }

  // same with a column outside of the matrix as source
  {
    const Entries source = {{0, 1}, {1, 2}, {2, 4}};

    Matrix m = build_matrix<Matrix>(columns);
    m.multiply_source_and_add_to(15, C(source, &settings), 3);
    BOOST_CHECK(!m.is_zero_column(3));
    BOOST_CHECK(!m.is_zero_entry(3, 0));
    BOOST_CHECK(m.is_zero_entry(3, 1));
    BOOST_CHECK(m.is_zero_entry(3, 2));
    m.multiply_target_and_add_to(C(source, &settings), 15, 1);
    BOOST_CHECK(!m.is_zero_entry(1, 0));
    BOOST_CHECK(!m.is_zero_entry(1, 1));
    BOOST_CHECK(!m.is_zero_entry(1, 2));
  }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(Base_matrix_multi_constructors, Matrix, full_matrices) {
  test_multi_constructors<Matrix>();
}

BOOST_AUTO_TEST_CASE_TEMPLATE(Base_matrix_multi_insertion, Matrix, full_matrices) {
  test_multi_general_insertion<Matrix>();
}

BOOST_AUTO_TEST_CASE_TEMPLATE(Base_matrix_multi_access, Matrix, full_matrices) { test_multi_base_access<Matrix>(); }

BOOST_AUTO_TEST_CASE_TEMPLATE(Base_matrix_multi_zeroing, Matrix, no_compression_matrices) {
  test_multi_zeroing<Matrix>();
}

BOOST_AUTO_TEST_CASE_TEMPLATE(Base_matrix_multi_operation, Matrix, full_matrices) {
  test_multi_base_operation<Matrix>();
  test_multi_base_entry_range_operation<Matrix>();
  test_multi_const_operation<Matrix>();
}

BOOST_AUTO_TEST_CASE_TEMPLATE(Base_matrix_multi_zero_divisors, Matrix, full_matrices) {
  test_multi_zero_divisors<Matrix>();
}