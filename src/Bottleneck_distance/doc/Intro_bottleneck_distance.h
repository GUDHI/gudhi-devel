/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author:       François Godi
 *
 *    Copyright (C) 2015 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 *      - 2019/06 Vincent Rouvreau : Fix #11 - Distance computation shall be better documented.
 */

#ifndef DOC_BOTTLENECK_DISTANCE_INTRO_BOTTLENECK_DISTANCE_H_
#define DOC_BOTTLENECK_DISTANCE_INTRO_BOTTLENECK_DISTANCE_H_

// needs namespace for Doxygen to link on classes
namespace Gudhi {
// needs namespace for Doxygen to link on classes
namespace persistence_diagram {

/**  \defgroup bottleneck_distance Bottleneck distance
 * 
 * \author    Fran&ccedil;ois Godi
 * @{
 * 
 * \section bottleneckdefinition Definition
 * 
 * The bottleneck distance measures the similarity between two persistence diagrams. It is the shortest distance b for
 * which there exists a perfect matching between the points of the two diagrams (completed with all the points on the
 * diagonal in order to ignore cardinality mismatches) such that any couple of matched points are at distance at most b,
 * where the distance between points is the sup norm in \f$\mathbb{R}^2\f$ (not the Euclidean distance).
 *
 * \image html perturb_pd.png On this picture, the red edges represent the matching. The bottleneck distance is the length of the longest edge.
 *
 * \section bottleneckalgorithm Algorithm
 *
 * An interval can be matched to the diagonal at a cost of half its persistence.
 * At a given radius only points with a higher deletion cost need a partner.
 * We adapt the bottleneck augmenting paths of Derigs and Zimmermann
 * \cite DerigsZimmermann1978 to process points of both diagrams in decreasing
 * order of deletion cost. An alternating path can end at a free point or
 * release a partner that is still optional. When a search fails, the cheapest
 * edge leaving the alternating tree gives a lower bound, capped at the cost
 * of deleting the current point.
 *
 * For large alternating trees it can be faster to find several paths at once.
 * After a bounded amount of work we continue from the current matching and
 * distance bounds with a geometric threshold search, using ideas from
 * \cite DBLP:journals/algorithmica/EfratIK01 and \cite Kerber:2017:GHC:3047249.3064175.
 * Both searches use k-d trees and avoid storing the matrix of pairwise
 * distances. The incremental search reuses a fixed tree for each diagram,
 * temporarily marking visited points. The threshold search builds trees
 * for subsets of points and removes each neighbor as it is found.
 *
 * \section bottleneckdistanceprecision Distance computation
 *
 * Pass zero as the third argument for an exact computation with double-precision edge weights.
 * The default absolute tolerance is the smallest positive normal double.
 * A fourth argument specifies a relative tolerance. For example,
 * \c bottleneck_distance(diag1,diag2,0.,0.01) allows a factor of 1.01 in either direction
 * and returns zero for diagrams at distance zero.
 *
 * With both tolerances, an estimate \f$x\f$ of the distance \f$D\f$ satisfies
 * \f$|x-D| \le e + \delta \min(x,D)\f$ up to rounding error. Only the absolute tolerance
 * \f$e\f$ allows discarding intervals with persistence at most \f$e\f$ before matching.
 * Different orders of the input may give different estimates within these bounds.
 *
 * The following example computes the distance to the diagonal.
 *
 * \code{.cpp}
#include <gudhi/Bottleneck.h>

#include <iostream>
#include <vector>
#include <utility>  // for pair

int main() {
  std::vector< std::pair<double, double> > diag1, diag2;
  diag1.emplace_back(0., 0.);
  diag2.emplace_back(0., 13.);

  double b = Gudhi::persistence_diagram::bottleneck_distance(diag1, diag2);
  std::clog << "Bottleneck distance = " << b << std::endl;
}
 * \endcode
 *
 * \code Bottleneck distance = 6.5
 * \endcode
 *
 * \image html bottleneck_distance_example.png The point (0, 13) is at distance 6.5 from the diagonal and more specifically from the point (6.5, 6.5)
 *
 * \section bottleneckpair A pair realizing the distance
 *
 * To obtain one longest edge of an optimal matching, use
 * \c bottleneck_distance_with_pair. It computes the exact distance.
 *
 * \code{.cpp}
 * auto [distance, pair] = Gudhi::persistence_diagram::bottleneck_distance_with_pair(diag1, diag2);
 * if (pair) {
 *   auto [i, j] = *pair;
 *   // In the example above, i == -1 and j == 0.
 * }
 * \endcode
 *
 * The indices count from zero in the original diagrams. An index of -1
 * denotes the diagonal. The optional pair is empty for zero or infinite
 * distance. If several pairs qualify, the choice may depend on input order.
 *
 * \section bottleneckbasicexample Basic example
 *
 * This other example computes the bottleneck distance from 2 persistence diagrams:
 * \include bottleneck_basic_example.cpp
 *
 * The distance is 0.75. The second call allows an absolute error of 0.1
 * and the third allows a factor of 1.01 in either direction.

 */
/** @} */  // end defgroup bottleneck_distance

}  // namespace persistence_diagram

}  // namespace Gudhi

#endif  // DOC_BOTTLENECK_DISTANCE_INTRO_BOTTLENECK_DISTANCE_H_
