/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author: Marc Glisse
 *
 *    Copyright (C) 2026 Inria
 */

/** \defgroup wasserstein_distance Wasserstein distance
 *
 * GUDHI's sparse solver adapts the method of Baptiste Genest and David Coeurjolly
 * in [Scalable Exact Optimal Transport Assignments](https://arxiv.org/abs/2612.22399)
 * \cite genest2026scalable. It solves a matching problem on a small set of
 * candidate pairs and uses dual prices to find missing pairs that could
 * lower the cost.
 *
 * \section wasserstein_definition Distance between diagrams
 *
 * Consider two persistence diagrams \f$X\f$ and \f$Y\f$.
 * A partial matching \f$M\f$ pairs points across the diagrams and sends every
 * unpaired point to the diagonal. For ground norm \f$L^p\f$ and order \f$q\f$,
 * its cost is
 * \f[
 *   C(M) = \left(\sum_{(x,y)\ \mathrm{paired}} \|x-y\|_p^q
 *         + \sum_{z\ \mathrm{unpaired}} d_p(z,\Delta)^q\right)^{1/q}.
 * \f]
 * The Wasserstein distance \f$W_q\f$ is the minimum over such matchings.
 * Both exponents can be real. The order must satisfy \f$1\le q<\infty\f$ and
 * the ground norm exponent \f$1\le p\le\infty\f$. For a finite point
 * \f$z=(b,d)\f$ the deletion cost before taking powers is
 * \f$d_p(z,\Delta)=2^{1/p-1}(d-b)\f$.
 *
 * \section wasserstein_usage Computing the distance and a matching
 *
 * Include \c <gudhi/Wasserstein.h>. Each input is a range of pairs
 * (birth, death) with birth at most death. The defaults are order one
 * and the infinity norm.
 *
 * \ref Gudhi::persistence_diagram::wasserstein_distance returns an upper
 * bound \f$U\f$ on the distance. For a finite distance and a finite
 * positive relative tolerance \f$\delta\f$,
 * \f[
 *     W_q \le U \le (1+\delta)W_q.
 * \f]
 * With the default \c delta of 0.01, the result is at most 1% above the
 * true distance. This factor applies after taking the \f$q\f$-th root.
 *
 * \ref Gudhi::persistence_diagram::wasserstein_distance_with_bounds also
 * returns a lower bound \f$L\f$ and, on request, a matching \f$M\f$. Its
 * cost \f$C(M)\f$ as defined above satisfies
 * \f[
 *     L \le W_q \le C(M) \le U \le (1+\delta)L.
 * \f]
 * The indices refer to the original input ranges, starting at zero.
 * An index of -1 represents the diagonal.
 *
 * Setting \c delta to positive infinity drops the last inequality.
 * The solver still establishes \f$L \le W_q \le C(M) \le U\f$, but
 * \f$L\f$ can be zero even when \f$U\f$ is positive. Request both
 * bounds to check the accuracy achieved, for example against an absolute
 * error budget. The scalar function still returns \f$U\f$.
 *
 * In this example the two copies of (0, 3) pair together. Sending (0, 10)
 * and (0, 1) to the diagonal gives squared cost \f$50+0.5=50.5\f$.
 *
 * \snippet example_wasserstein_distance.cpp wasserstein_example
 *
 * Points already on the diagonal pair with the diagonal at zero cost.
 * The other points with infinite endpoints must pair within each of the
 * types \f$(-\infty,d)\f$, \f$(b,+\infty)\f$ and \f$(-\infty,+\infty)\f$.
 * Different counts of any type give two infinite bounds and no matching.
 * Otherwise the solver pairs the sorted finite endpoints within each type.
 *
 * \section wasserstein_refinement Choosing a method (automatic or refine)
 *
 * The \c method parameter controls how thoroughly to search for a low-cost
 * matching. The \c delta parameter controls the accuracy of the distance.
 *
 * Leave \c method at its default, \ref Gudhi::persistence_diagram::Wasserstein_method::automatic,
 * to allow the search to stop as soon as the bounds meet the requested tolerance.
 * You can also request the corresponding matching with this method.
 *
 * When the individual pairs matter, choose
 * \ref Gudhi::persistence_diagram::Wasserstein_method::refine.
 * For the diagrams \c x and \c y from the C++ example, write
 * \code{.cpp}
 * auto result = wasserstein_distance_with_bounds(x, y, 2, 2, 0.01, true, Wasserstein_method::refine);
 * \endcode
 * This selects a more thorough search from the outset. It can use a
 * different algorithm and continue looking for cheaper matchings after
 * reaching the requested accuracy. It does not first run \c automatic.
 * Either search can find the cheaper matching, especially near ties.
 * Neither guarantees optimality.
 *
 * The same \c delta applies in both cases. Here the result must still
 * meet the 1% tolerance. With \c refine and an infinite \c delta, the
 * solver still searches for a low-cost matching, but the bounds may
 * be far apart. With \c automatic and an infinite \c delta, it can
 * stop at the first valid bounds.
 *
 * Different matchings can satisfy the same tolerance even when only one
 * minimizes the total cost. For example,
 * take \f$X=\{(0,300)\}\f$, \f$Y=\{(0,101)\}\f$, \f$q=1\f$ and
 * \f$p=\infty\f$. Matching the points costs 199. Sending both to the
 * diagonal costs 200.5, still within 1% of the minimum. Moving 101 closer
 * to 100 from above makes the relative gap arbitrarily small.
 *
 * \section wasserstein_algorithms Implementation details
 *
 * Both choices first try shortcuts that exploit the structure of the diagrams.
 *
 * - With many copies of a few distinct points, a small transportation
 *   problem uses the multiplicities as supplies and demands. The solver
 *   expands the matching into original indices only on request.
 * - With a common birth or death, sorting suffices when \f$p=1\f$. For
 *   \f$q=1\f$ a linear pass after sorting solves independent chains of
 *   alternating crossings of the signed prefix count. For larger orders,
 *   the solver refines a path on successively finer subsequences and checks
 *   a lower bound using the Monge inequality. When \f$q=2\f$ and \f$p\f$
 *   is either 2 or infinity, a pruned dynamic program with quadratic
 *   worst-case time can also be used.
 * - For selected exponents on small exact grids the solver can aggregate
 *   points into an integer flow problem without perturbing coordinates.
 * - For close diagrams the solver can sometimes verify a bijection of
 *   nearest neighbors directly.
 *
 * Otherwise, \c automatic chooses between a sparse auction and shortest
 * augmenting paths. It favors paths for tight tolerances and can initialize
 * them with auction passes. If the first choice fails to reach the requested
 * accuracy, it can retry with the other algorithm.
 *
 * The \c refine option seeks tighter bounds
 * for ordered and grid problems. In the general case it uses shortest
 * augmenting paths, sometimes initialized by auction, and can keep looking
 * for improving edges after reaching the requested accuracy, subject to a
 * work limit and a tolerance on local prices.
 *
 * For the sparse auction, the search using dual prices and the adaptation
 * to persistence diagrams, see Sections 4, 5 and 8.3 of Genest and
 * Coeurjolly \cite genest2026scalable. GUDHI implements these ideas independently.
 *
 * A feasible matching gives an upper bound. To obtain a lower bound, write
 * \f$c_{ij}\f$ for the powered cost of an edge and \f$a_i,b_j\f$ for the
 * powered deletion costs. Given any column prices \f$v_j\le b_j\f$, set
 * \f$u_i=\min(a_i,\min_j(c_{ij}-v_j))\f$. Then
 * \f$\sum_i u_i+\sum_j v_j\le W_q^q\f$ for the finite diagrams. The inner
 * minimum covers every column, including edges absent from the sparse graph.
 * A kd-tree bounds the best offer in each subtree. The search can add
 * missing edges and repeat until the requested accuracy is reached.
 *
 * \section wasserstein_precision Arithmetic requirements
 *
 * The bounds apply after conversion of coordinates and exponents to double.
 * The solver saves the calling thread's floating-point environment and
 * restores it on return, including when it throws.
 *
 * Use non-trapping IEEE double arithmetic with gradual underflow. The target
 * must honor directed rounding, including for square root, fused multiply-add
 * and scaling by powers of two. With GCC and Clang the header protects the
 * operations used for bounds. No extra flags are needed on x86-64 or
 * AArch64. With MSVC use \c /fp:strict in translation units instantiating
 * the solver. Fast math and flushing subnormals to zero are unsupported.
 *
 * On first use the solver checks directed rounding on a few operations,
 * including fused multiply-add and subnormal scaling. It checks for
 * flushing subnormals on every call. WebAssembly, for example, always
 * rounds to nearest and cannot provide these bounds. These checks cannot
 * verify every operation on a target.
 *
 * For general exponents, library powers guide the search. The bounds use
 * multiplication and square roots to evaluate the integer and fractional
 * bits of a binary exponent. If the solver detects unsupported arithmetic
 * or cannot establish the requested bounds within the available precision,
 * range or work budget, it throws \c std::runtime_error. This can happen
 * even with an infinite \c delta.
 */
