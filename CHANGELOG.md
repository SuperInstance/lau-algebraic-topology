# Changelog

## 0.2.0

Fixes. Signatures changed where an input can be refused.

- `torus()`, `rp2()`, `klein_bottle()` and `mobius_strip()` were not those surfaces. Their Betti numbers and Euler characteristics were wrong.
- Network homology left out 4-simplices, so a complete graph on 5 agents reported a 3-dimensional void.
- `cohomology_z2`, `kunneth`, the duality check, several `is_abelian` flags and the Mayer-Vietoris rank formula gave wrong answers. Mayer-Vietoris now needs the ranks of the maps.
- `is_valid` panicked on a filled triangle. A long chain of agents overflowed the stack.
- Overflow, oversize input and mismatched matrices are errors.
- Removed `intersection_form` (its signature was made up) and `ChainMap::induced_homology_matrix` (it returned the first map for every degree).

