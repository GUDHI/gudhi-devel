/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Hannah Schreiber
 *
 *    Copyright (C) 2026 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#ifndef DOC_VINEYARD_INTRO_H_
#define DOC_VINEYARD_INTRO_H_

// needs namespace for Doxygen to link on classes
namespace Gudhi {
namespace vineyard {

/** \defgroup vineyard Vineyard
 * @{
 * \author    Hannah Schreiber
 *
 * \section vineyardintro Vineyard
 *
 * From a filtration of the form
 * \f$ \mathcal{K}_0 \rightarrow \mathcal{K}_1 \rightarrow \cdots \rightarrow \mathcal{K}_n \f$ we can compute the
 * persistence diagram. For example, let us take two adjacent triangles and add their faces one after the other:
 * \code{.cpp}
      Gudhi::Simplex_tree<> st;

      st.insert_simplex({0}, 0);
      st.insert_simplex({1}, 1);
      st.insert_simplex({2}, 2);
      st.insert_simplex({3}, 3);
      st.insert_simplex({0, 3}, 4);
      st.insert_simplex({0, 2}, 5);
      st.insert_simplex({1, 2}, 6);
      st.insert_simplex({2, 3}, 7);
      st.insert_simplex({0, 1}, 8);
      st.insert_simplex({0, 1, 2}, 9);
      st.insert_simplex({0, 2, 3}, 10);
 * \endcode
 * This will result in the following diagram:
 * \image html "vy_intro_ex1.png"
 * But now we could decide to let \f$ \{2, 3\} \f$ appear before \f$ \{1, 2\} \f$ and the resulting filtration would
 * still be valid (any face appears before its cofaces), but the first 1-cycle would be born one step earlier:
 * \image html "vy_intro_ex2.png"
 * Note that the number of bars does not change as the final complex remains the same. And because persistence diagrams
 * are stable under the right distance functions, the points in the diagram will not move a lot. Therefore we can
 * "stack" those diagrams and obtain lines which are tracing the changes of the barcode under those "swap operations".
 * One of those lines is called a **vine** and the set of all the vines of the same filtered complex is called a
 * **vineyard**.
 *
 * \subsection vyimpldetails Implementation details
 *
 * To ensure the right matching of a point in a persistence diagram with the next diagram and to avoid recomputing
 * all persistence pairs from scratch, the first layer of the vineyard is computed like any other diagram, but the
 * remaining layers are computed by updating the columns and rows corresponding to the two swapped cells in the
 * underlying matrix from the initial computation. The implementation is based on @cite vineyards and @cite zigzag.
 *
 * The vineyards are built by the @ref Vineyard_builder class, which uses the @ref Vineyard_base class to compute
 * the updates. The resulting vines can either be represented as flat tensors, or for more convenience, in a @ref Vine
 * class.
 *
 * In addition to the vineyard, @ref Vineyard_builder can also retrieve a **representative cycle** for the diagram
 * points of the latest layer, if asked for at construction. With filtration values (see section below to differentiate
 * "with filtration values" and "with swaps"), only the cycles of bars with strict positive length are kept.
 * With swaps, all cycles of the latest stored bars are kept, and they are only updated when a layer is added: after
 * a swap with the second argument set to `false`, they still correspond to the layer recorded before.
 *
 * Note also the existence of the helper method @ref build_boundary_matrix_from_complex which constructs the right
 * input for @ref Vineyard_builder from a filtered complex such as @ref Gudhi::Simplex_tree and
 * @ref Gudhi::cubical_complex::Bitmap_cubical_complex. Its optional argument `maxDimension` ignores all cells of
 * higher dimension. The same value has to be used when retrieving the new filtration values for an update.
 *
 * \subsection vyinterface Two ways of building a vineyard
 *
 * The underlying complex is given once, to @ref Vineyard_builder::initialize, as a boundary matrix together with the
 * dimension of each cell, and stays the same afterwards. There are then two ways of describing the filtration and its
 * changes.
 *
 * - **With filtration values.** @ref Vineyard_builder::initialize takes one value per cell and each call to
 *   @ref Vineyard_builder::update takes a new set of values. The sequence of swaps is deduced automatically and one
 *   layer is added to the vineyard per call. The stored points are (birth value, death value).
 * - **Swap by swap.** @ref Vineyard_builder::initialize takes a comparator `is_before_in_filtration(i, j)`, returning
 *   `true` if and only if cell \f$ i \f$ appears strictly before cell \f$ j \f$, and each call to
 *   @ref Vineyard_builder::update takes a position `p` and swaps the cells at positions `p` and `p + 1`. The stored
 *   points are (birth cell, death cell), given as indices in the initial boundary matrix. If needed, it is up to the
 *   user to translate them into filtration values.
 *
 * The two ways should not be mixed on the same vineyard, as it would then contain both values and cell indices.
 *
 * \subsubsection vyvalues With filtration values
 *
 * The new filtration values can differ completely from the previous ones, but the resulting vineyard will only show
 * the start and end state of the points, not the intermediate swaps (as there is no way to know which of the several
 * possible swap sequences is the right one, only the endpoints are guaranteed). It is then the user's responsibility
 * to provide filtration steps as close as necessary to obtain the desired approximation of the vineyard.
 *
 * \subsubsection vyswaps Swap by swap
 *
 * This option gives complete control over the path followed from one filtration to another.
 * But a few points to keep in mind:
 * - A position refers to the current order of the cells, which is first sorted by dimension and only then by the
 *   comparator. It is therefore not necessarily the index of the cell in the boundary matrix.
 * - To avoid the user to keep track of the current order, it can be retrieved with
 *   @ref Vineyard_builder::get_current_order.
 * - The order obtained after a swap has to remain a valid filtration (a face cannot be moved after one of its
 *   cofaces), otherwise the behaviour is undefined.
 * - By default, a swap only updates the current state. A layer is added to the vineyard only if the second argument
 *   of @ref Vineyard_builder::update is set to `true`. Several swaps can therefore be done before recording a layer.
 * - As the diagram points are cell indices, a swap only moves them when it changes the pairing.
 *
 * \subsection vystoring Restricting what is stored
 *
 * By default, the bars of all dimensions are stored. When the complex was truncated, the bars of maximal dimension are
 * often meaningless: for example, triangles are needed to compute the 1-dimensional bars of a Rips complex, but its
 * 2-dimensional bars are then artifacts of the truncation. Setting the last argument `storeLastPersDim` of
 * @ref Vineyard_builder::initialize to `false` leaves the bars of maximal dimension out of the vineyard (and of the
 * representative cycles). The cells are still part of the computation.
 *
 * \subsection vyadditional For more fine grained usage
 *
 * @ref Vineyard_builder covers both vineyards from a sequence of filtrations and from a sequence of swaps. But if one
 * needs a direct access to the state of the matrix, or does not need the vineyard to be stored, one can also use the
 * underlying @ref Gudhi::persistence_matrix::Matrix class. The template class of
 * @ref Gudhi::persistence_matrix::Matrix, @ref Gudhi::persistence_matrix::PersistenceMatrixOptions, just needs to be
 * set with @ref Gudhi::persistence_matrix::PersistenceMatrixOptions::has_vine_update "has_vine_update" to true. Then
 * use the @ref Gudhi::persistence_matrix::Matrix::vine_swap methods to perform the wished swaps. This will update the
 * state of the matrix and the barcode if stored (see
 * @ref Gudhi::persistence_matrix::PersistenceMatrixOptions::has_column_pairings "has_column_pairings" option).
 * See \gudhi_example_link{Persistence_matrix,example_vine_swaps.cpp} for an example.
 *
 * For something intermediate, one can also use @ref Vineyard_base directly which interfaces
 * @ref Gudhi::persistence_matrix::Matrix for the particular case of vineyard.
 *
 * \section vineyardexamples Examples
 *
 * \subsection vyminusage Minimalistic example
 *
 * A simple example to showcase how to use the @ref Vineyard_builder with filtration values:
 * <details open>
 *    \code{.cpp}
 *      // `true` to save non-trivial representative cycles and `1` to only store 1-cycles
        Gudhi::vineyard::Vineyard_builder<double> vyb(true, 1);

        // underlying complex
        std::vector<std::vector<int>> boundaries = {
            {}, {}, {}, {},
            {0, 3}, {0, 2}, {1, 2}, {2, 3}, {0, 1},
            {5, 6, 8}, {4, 5, 7}
        };
        std::vector<int> dimensions = {0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2};
        // filtrations values at each step
        std::vector<double> f1 = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10};
        std::vector<double> f2 = {0, 1, 2, 3, 4, 7, 6, 5, 8, 9, 10};
        std::vector<double> f3 = {0, 1, 2, 3, 4, 5, 7, 6, 8, 9, 10};

        // creates first layer of the vineyard
        vyb.initialize(boundaries, dimensions, f1);
        // if rep 1-cycles are needed
        const auto& cycles_step0 = vyb.get_latest_representative_cycles();
        // do something with `cycles_step0`

        // creates second layer of the vineyard
        vyb.update(f2);
        const auto& cycles_step1 = vyb.get_latest_representative_cycles();
        // do something with `cycles_step1`

        // creates third layer of the vineyard
        vyb.update(f3);
        const auto& cycles_step2 = vyb.get_latest_representative_cycles();
        // do something with `cycles_step2`

        const auto& vineyard = vyb.get_current_vineyard();
        // do something with `vineyard`
        // for example print vines of dimension 1
        for (const auto& vine : vineyard) {
          auto dim = vine.get_dimension();
          if (dim == 1) {
            for (const std::array<double, 2>& pair : vine.get_pairs()) {
              std::cout << "(" << pair[0] << ", " << pair[1] << ") ";
            }
            std::cout << "\n";
          }
        }
        std::cout << "\n";
 *    \endcode
 *  The output is the following:
 *    \code{.unparsed}
        (7, 10) (7, 10) (6, 10) 
        (8, 9) (8, 9) (8, 9)
 *    \endcode
 *  You can see that even if there were several swaps done at the first update, only the end result is recorded.
 *  The second layer is identical to the first because at the end of the swaps, the edges {0, 2} and {2, 3} just simply
 *  switched roles.
 * </details>
 *
 * The same complex, but the filtration is modified one swap at a time:
 * <details open>
 *    \code{.cpp}
        // the birth and death values are cell indices, so an integer type is enough
        Gudhi::vineyard::Vineyard_builder<unsigned int> vyb;

        std::vector<std::vector<int>> boundaries = {
            {}, {}, {}, {},
            {0, 3}, {0, 2}, {1, 2}, {2, 3}, {0, 1},
            {5, 6, 8}, {4, 5, 7}
        };
        std::vector<int> dimensions = {0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2};

        // the cells are already listed in filtration order
        vyb.initialize(boundaries, dimensions, [](auto i, auto j) { return i < j; });

        // swaps {0, 2} and {1, 2} (positions 5 and 6), without recording a layer
        vyb.update(5);
        // swaps {0, 2} and {2, 3} (now at positions 6 and 7)
        vyb.update(6);
        // swaps {1, 2} and {2, 3} (now at positions 5 and 6) and records a layer
        vyb.update(5, true);

        vyb.update(6);
        vyb.update(5, true);

        for (const auto& vine : vyb.get_current_vineyard()) {
          std::cout << vine << "\n";
        }
 *    \endcode
 *  The output is the following, where `inf` indicates an infinite bar:
 *    \code{.unparsed}
        [0] (0 - inf) (0 - inf) (0 - inf) 
        [0] (1 - 6) (1 - 6) (1 - 6) 
        [0] (2 - 5) (2 - 7) (2 - 5) 
        [0] (3 - 4) (3 - 4) (3 - 4) 
        [1] (7 - 10) (5 - 10) (7 - 10) 
        [1] (8 - 9) (8 - 9) (8 - 9)
 *    \endcode
 *  If we apply to the cell indices the filtration values of the first example, we find again the same 1-dimensional
 *  vines. Although the first two layers have then the same values, the indices show us that the bars were not generated
 *  by the same cell as {0, 2} and {2, 3} (resp. index 5 and 7) switched roles.
 * </details>
 *
 * \subsection vyexamples More elaborate example
 *
 * Example of how to use the @ref Vineyard_builder to construct the vineyard and representative 1-cycles from point
 * clouds using rips filtrations. For more details, see directly the example file
 * \gudhi_example_link{Vineyard,example_simple_vineyard.cpp}.
 * <details open>
 *   @dontinclude example_simple_vineyard.cpp
 *   @skip int main()
 *   @until }
 * </details>
 *
 * @}
 */
}  // namespace vineyard
}  // namespace Gudhi

#endif  // DOC_VINEYARD_INTRO_H_