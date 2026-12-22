/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Hannah Schreiber
 *
 *    Copyright (C) 2026 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#include <cassert>
#include <iostream>
#include <sstream>
#include <vector>

#include <gudhi/Multi_parameter_filtration_value.h>
#include <gudhi/Multi_filtration/Flat_array_filtration.h>

using Filtration_value =
    Gudhi::multi_filtration::Multi_parameter_filtration_value<Gudhi::multi_filtration::Flat_array_filtration<double> >;

// Text round trip with operator<< / operator>>
void stream_io_example(const Filtration_value& f) {
  std::stringstream text;
  text << f;
  Filtration_value from_text;
  text >> from_text;
  std::cout << "after a text round trip:   " << from_text << ", equal to f: " << (from_text == f) << '\n';
  assert(from_text == f);
}

// binary round trip
void serialization_example(const Filtration_value& f) {
  std::vector<char> buffer(get_serialization_size_of(f));
  char* end = serialize_value_to_char_buffer(f, buffer.data());
  assert(end == buffer.data() + buffer.size());

  Filtration_value from_binary;
  const char* read_end = deserialize_value_from_char_buffer(from_binary, buffer.data());
  assert(read_end == buffer.data() + buffer.size());
  std::cout << "after a binary round trip: " << from_binary << " (" << buffer.size()
            << " bytes), equal to f: " << (from_binary == f) << '\n';
  assert(from_binary == f);
}

int main() {
  std::cout << std::boolalpha;  // prints boolean as `false` or `true` instead of `0` or `1`

  Filtration_value f({0.13, 2.71});
  f.add_generator({0.52, 1.94});
  f.add_generator({1.31, 0.38});
  std::cout << "f = " << f << "\n\n";

  stream_io_example(f);

  // more compact and efficient than operator<< / operator>>, but not humanly readable
  serialization_example(f);

  return 0;
}
