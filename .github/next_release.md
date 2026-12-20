We are pleased to announce the release 3.14.0 of the GUDHI library.

As a major new feature, the GUDHI library now offers **...**

The GUDHI library is mainly developped using GitHub, do not hesitate to [fork the GUDHI project on GitHub](https://github.com/GUDHI/gudhi-devel).
From a user point of view, we recommend to download GUDHI user version (gudhi.3.X.X.tar.gz).

Below is a list of changes:

- [Module](link)
     - **...**

- Simplex tree [`[Python`](https://gudhi.inria.fr/python/latest/simplex_tree_ref.html)
     - `expansion_with_blocker` is deprecated. Please consider using `expansion_with_blockers`.

- Wasserstein distance [C++](https://gudhi.inria.fr/doc/latest/group__wasserstein__distance.html) [Python](https://gudhi.inria.fr/python/latest/wasserstein_distance_user.html)
     - A new CPU solver based on [Genest and Coeurjolly’s work](https://arxiv.org/abs/2612.22399) provides distance bounds and matchings.
     - `gudhi.wasserstein.wasserstein_distance` uses it by default (`delta=1e-8`). The POT version is now `gudhi.wasserstein.pot_wasserstein_distance`. Autodiff includes essential intervals by default.
     - `WassersteinDistance` and the `"wasserstein"` metric default to GUDHI (`delta=0.01`). For Hera use `mode="hera"` or `metric="hera_wasserstein"`.
     - Barycenters no longer require POT. Matchings and barycenter estimates can change.

- Miscellaneous
     - Reader utilities now require an explicit file path and raise an exception when the file cannot be opened.
     - Minimal doxygen version is now ≥ 1.9.5 (was not fixed).
     - The [list of bugs that were solved](https://github.com/GUDHI/gudhi-devel/issues?q=label%3A3.14.0+is%3Aclosed) is available on GitHub.

All modules are distributed under the terms of the MIT license.
However, there are still GPL dependencies for many modules. We invite you to check our [license dedicated web page](https://gudhi.inria.fr/licensing/) for further details.

We kindly ask users to cite the GUDHI library as appropriately as possible in their papers, and to mention the use of the GUDHI library on the web pages of their projects using GUDHI and provide us with links to these web pages.

We provide [bibtex entries](https://gudhi.inria.fr/doc/latest/_citation.html) for the modules of the User and Reference Manual, as well as for publications directly related to the GUDHI library.

Feel free to [contact us](https://gudhi.inria.fr/contact/) in case you have any questions or remarks.

For further information about downloading and installing the library ([C++](https://gudhi.inria.fr/doc/latest/installation.html) or [Python](https://gudhi.inria.fr/python/latest/installation.html)), please visit the [GUDHI web site](https://gudhi.inria.fr/).

## Contributors

- **...**
- **...**
