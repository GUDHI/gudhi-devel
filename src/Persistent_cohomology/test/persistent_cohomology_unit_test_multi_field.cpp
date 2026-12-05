#include <iostream>
#include <string>
#include <algorithm>
#include <utility> // std::pair, std::make_pair
#include <cmath> // float comparison
#include <limits>
#include <array>
#include <tuple>
#include <vector>

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE "persistent_cohomology_multi_field"
#include <boost/test/unit_test.hpp>

#include <gudhi/graph_simplicial_complex.h>
#include <gudhi/reader_utils.h>
#include <gudhi/Simplex_tree.h>
#include <gudhi/Persistent_cohomology.h>
#include <gudhi/Persistent_cohomology/Multi_field.h>

using namespace Gudhi;
using namespace Gudhi::persistent_cohomology;
using namespace boost::unit_test;

typedef Simplex_tree<> typeST;

std::string test_persistence(int min_coefficient, int max_coefficient, double min_persistence) {
  // file is copied in CMakeLists.txt
  std::ifstream simplex_tree_stream;
  simplex_tree_stream.open("simplex_tree_file_for_multi_field_unit_test.txt");
  typeST st;
  simplex_tree_stream >> st;
  simplex_tree_stream.close();

  // Display the Simplex_tree
  std::clog << "The complex contains " << st.num_simplices() << " simplices" << " - dimension= " << st.dimension()
      << std::endl;

  // Check
  BOOST_CHECK(st.num_simplices() == 58);
  BOOST_CHECK(st.dimension() == 3);

  // Sort the simplices in the order of the filtration
  st.initialize_filtration();

  // Compute the persistence diagram of the complex
  Persistent_cohomology<Simplex_tree<>, Multi_field> pcoh(st);

  pcoh.init_coefficients(min_coefficient, max_coefficient); // initializes the coefficient field for homology
  // Compute the persistent homology of the complex
  pcoh.compute_persistent_cohomology(min_persistence); // Minimal lifetime of homology feature to be recorded.

  std::ostringstream ossPers;
  pcoh.output_diagram(ossPers);

  std::string strPers = ossPers.str();
  return strPers;
}

void test_persistence_with_coeff_field(int min_coefficient, int max_coefficient) {
  // there are 2 discontinued ensembles 
  std::string value0("  0 0.25 inf");
  std::string value1("  1 0.4 inf");
  // And a big hole - cut in 2 pieces after 0.3
  std::string value2("  0 0.2 0.3");

  // For dim <= 1 =>
  std::string value3("  1 0.25 inf");
  std::string value4("  2 0.25 inf");
  std::string value5("  1 0.3 inf");
  std::string value6("  2 0.3 inf");
  std::string value7("  2 0.4 inf");

  std::clog << "********************************************************************" << std::endl;
  std::clog << "TEST OF PERSISTENT_COHOMOLOGY_MULTI_FIELD MIN_COEFF=" << min_coefficient << " MAX_COEFF=" << max_coefficient << " MIN_PERS=0" << std::endl;

  std::string str_persistence = test_persistence(min_coefficient, max_coefficient, 0.0);
  std::clog << "str_persistence=" << str_persistence << std::endl;

  BOOST_CHECK(str_persistence.find(value0) != std::string::npos); // Check found
  BOOST_CHECK(str_persistence.find(value1) != std::string::npos); // Check found
  BOOST_CHECK(str_persistence.find(value2) != std::string::npos); // Check found

  if ((min_coefficient < 2) && (max_coefficient < 2)) {
    BOOST_CHECK(str_persistence.find(value3) != std::string::npos); // Check found
    BOOST_CHECK(str_persistence.find(value4) != std::string::npos); // Check found
    BOOST_CHECK(str_persistence.find(value5) != std::string::npos); // Check found
    BOOST_CHECK(str_persistence.find(value6) != std::string::npos); // Check found
    BOOST_CHECK(str_persistence.find(value7) != std::string::npos); // Check found
  } else {
    BOOST_CHECK(str_persistence.find(value3) == std::string::npos); // Check not found
    BOOST_CHECK(str_persistence.find(value4) == std::string::npos); // Check not found
    BOOST_CHECK(str_persistence.find(value5) == std::string::npos); // Check not found
    BOOST_CHECK(str_persistence.find(value6) == std::string::npos); // Check not found
    BOOST_CHECK(str_persistence.find(value7) == std::string::npos); // Check not found
  }

}

BOOST_AUTO_TEST_CASE(persistent_cohomology_multi_field_coeff_0_0) {
  BOOST_CHECK_THROW(test_persistence_with_coeff_field(0, 0), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(persistent_cohomology_multi_field_coeff_0_1) {
  BOOST_CHECK_THROW(test_persistence_with_coeff_field(0, 1), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(persistent_cohomology_multi_field_coeff_0_6) {
  test_persistence_with_coeff_field(0, 6);
}

BOOST_AUTO_TEST_CASE(persistent_cohomology_multi_field_coeff_1_2) {
  test_persistence_with_coeff_field(1, 2);
}

BOOST_AUTO_TEST_CASE(persistent_cohomology_multi_field_coeff_1_3) {
  test_persistence_with_coeff_field(1, 3);
}

BOOST_AUTO_TEST_CASE(persistent_cohomology_multi_field_coeff_1_5) {
  test_persistence_with_coeff_field(1, 5);
}

BOOST_AUTO_TEST_CASE(persistent_cohomology_multi_field_coeff_2_3) {
  test_persistence_with_coeff_field(2, 3);
}

BOOST_AUTO_TEST_CASE(persistent_cohomology_multi_field_coeff_3_4) {
  test_persistence_with_coeff_field(3, 4);
}

using FastST = Simplex_tree<Simplex_tree_options_fast_persistence>;

void check_persistence_with_zero_products(const FastST& complex, bool extra_loop) {
  using Interval = std::tuple<unsigned long, int, float, float>;
  const float infinity = std::numeric_limits<float>::infinity();

  for (float min_persistence : {0.0f, infinity}) {
    BOOST_TEST_CONTEXT("extra_loop=" << extra_loop << ", min_persistence=" << min_persistence) {
      FastST st(complex);
      st.initialize_filtration();
      Persistent_cohomology<FastST, Multi_field> pcoh(st);
      pcoh.init_coefficients(2, 3);
      pcoh.compute_persistent_cohomology(min_persistence);

      std::vector<Interval> intervals;
      for (const auto& pair : pcoh.get_persistent_pairs()) {
        auto birth = std::get<0>(pair);
        auto death = std::get<1>(pair);
        intervals.emplace_back(std::get<2>(pair).get_ui(), st.dimension(birth), st.filtration(birth),
                               death == st.null_simplex() ? infinity : st.filtration(death));
      }

      std::vector<Interval> expected{{6, 0, 0.0f, infinity}};
      if (extra_loop) expected.emplace_back(6, 1, 1.0f, infinity);
      if (min_persistence == 0) {
        expected.emplace_back(2, 1, 0.0f, 1.0f);
        expected.emplace_back(2, 1, 1.0f, 2.0f);
        expected.emplace_back(3, 1, 0.0f, 2.0f);
      }
      std::sort(intervals.begin(), intervals.end());
      std::sort(expected.begin(), expected.end());
      BOOST_CHECK(intervals == expected);
    }
  }
}

BOOST_AUTO_TEST_CASE(persistent_cohomology_multi_field_zero_product_at_column_end) {
  FastST st;
  const std::array<int, 2> boundary[] = {{0, 1}, {1, 3}, {3, 4}, {2, 4}, {0, 2}};
  for (const auto& edge : boundary) st.insert_simplex_and_subfaces(edge, 0);

  // The boundary circle becomes twice the core of a Mobius band at filtration 1.
  const std::array<int, 3> band[] = {{0, 2, 3}, {0, 3, 4}, {1, 2, 3}, {0, 1, 4}, {1, 2, 4}};
  for (const auto& triangle : band) st.insert_simplex_and_subfaces(triangle, 1);
  st.insert_simplex_and_subfaces({0, 1, 2}, 2);

  BOOST_CHECK_EQUAL(st.num_simplices(), 21);
  check_persistence_with_zero_products(st, false);
}

BOOST_AUTO_TEST_CASE(persistent_cohomology_multi_field_zero_product_inside_column) {
  FastST st;
  const std::array<int, 2> boundary[] = {{0, 4}, {1, 2}, {2, 3}, {3, 5}, {0, 5}, {1, 4}};
  for (const auto& edge : boundary) st.insert_simplex_and_subfaces(edge, 0);

  // This filtration also keeps an independent loop, exercising insertion before an existing coordinate.
  const std::array<int, 3> triangles[] = {
      {0, 1, 2}, {2, 3, 4}, {1, 3, 4}, {0, 2, 4}, {0, 3, 5}, {0, 1, 3}, {2, 4, 5}};
  for (const auto& triangle : triangles) st.insert_simplex_and_subfaces(triangle, 1);
  st.insert_simplex_and_subfaces({0, 1, 4}, 2);

  BOOST_CHECK_EQUAL(st.num_simplices(), 28);
  check_persistence_with_zero_products(st, true);
}
