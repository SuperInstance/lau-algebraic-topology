# lau-algebraic-topology

Integral homology of finite chain and simplicial complexes via Smith
normal form — free rank and torsion — plus named-space tables
(homotopy groups, CW models, Poincaré checks) that are lookups, not
computations. The distinction matters and is stated per module below.

```toml
[dependencies]
lau-algebraic-topology = "0.1.1"
```

## Why it exists

What are the Betti numbers and torsion of this finite complex? For a
chain complex of free abelian groups with integer boundary matrices,
that is a finite computation, and this crate does it exactly over ℤ
(no floating point in the homology path). It is not a general topology
engine: singular homology of arbitrary spaces, π_k(S^n) beyond a small
table, and cup products from geometry are not computed here, whatever
earlier documentation implied. Corrections in this release: π₁(S¹),
π₁(T²), π₁(RP²) were marked non-abelian (they are ℤ, ℤ×ℤ, ℤ/2 — all
abelian); the Künneth formula dropped free⊗torsion terms;
`cohomology_z2` ignored the Ext term and counted odd torsion. All
fixed and regression-pinned.

## Theory

A chain complex is ranks `r_n` and boundary matrices `d_n : C_n →
C_{n-1}` over ℤ. Homology `H_n = ker d_n / im d_{n+1}`; the crate
computes `free_rank = dim ker d_n − rank d_{n+1}` and reads torsion
from the invariant factors > 1 in the Smith normal form of `d_{n+1}`
(SNF implemented in `chain_complex::smith_normal_form`, exact integer
row/column operations). It does not verify `d_n ∘ d_{n+1} = 0`
(`is_valid` checks separately); feeding non-complexes gives meaningless
groups. Simplicial complexes build boundary matrices from oriented
simplices; `add_simplex` adds faces. Euler characteristic
`χ = Σ (−1)^n (#n-simplices) = Σ (−1)^n rank H_n` (torsion does not
contribute) — the equality is a pinned invariant on the named models.

Künneth: `H_n(X×Y) ≅ ⊕_{p+q=n} H_p⊗H_q ⊕ ⊕_{p+q=n−1} Tor(H_p,H_q)`
with `ℤ⊗ℤ/m = ℤ/m`, `ℤ/m⊗ℤ/n = ℤ/gcd(m,n)`,
`Tor(ℤ/m,ℤ/n) = ℤ/gcd(m,n)` (gcd 1 contributes nothing).
Universal coefficient for `cohomology_z2`:
`0 → Ext(H_{n−1}, ℤ/2) → H^n(;ℤ/2) → Hom(H_n, ℤ/2) → 0`, where
`Hom(ℤ/m,ℤ/2)` and `Ext(ℤ/m,ℤ/2)` are ℤ/2 for even m and 0 for odd m;
the returned `free_rank` is the ℤ/2-dimension. Example: RP² has
`H = (ℤ, ℤ/2, 0)`, so `H^2(RP²;ℤ/2) = ℤ/2` comes entirely from Ext —
the case the old code got wrong.

Named tables, honestly labelled: `homotopy` returns stored descriptions
for π₁ of a few spaces and π_k(S^n) for `(k,n) ∈ {(3,2),(4,2),(4,3)}`
plus the diagonal/subdiagonal rules; anything else is
`"Unknown / complex"`. `pin_s1(n)` assumes `n ≥ 2`; `pin_sn(0)` is
meaningless (π₀(S⁰) is two points, not ℤ). `singular` delegates to the
chain-complex computation; `ChainMap::induced_homology_matrix` ignores
its dimension argument and returns the first map — a placeholder, not
an induced map. `cohomology::ring_rp2_z2` lists integral groups and
*no* cup products (`cup_products` is empty); `CupProduct::compute`
evaluates a caller-supplied bilinear matrix and panics on dimension
mismatch. Mayer–Vietoris and Poincaré modules assemble/check named
cases rather than proving the theorems.

## Worked example

The circle as a triangle (3 vertices, 3 edges): `H_0 = ℤ`, `H_1 = ℤ`,
χ = 0. The 2-sphere as a tetrahedron boundary: `H_2 = ℤ`, χ = 2.

```rust
use lau_algebraic_topology::simplicial::{circle, sphere_2};

let s1 = circle();
assert_eq!(s1.betti_numbers(), vec![1, 1]);
assert_eq!(s1.euler_characteristic(), 0);
let s2 = sphere_2();
assert_eq!(s2.betti_numbers(), vec![1, 0, 1]);
assert_eq!(s2.euler_characteristic(), 2);
assert!(lau_algebraic_topology::pi1_s1().is_abelian); // pi_1(S^1) = Z
```

## API guide

Modules: `chain_complex` (`ChainComplex`, `HomologyGroup { dimension,
free_rank, torsion }`, `smith_normal_form`), `simplicial`
(`SimplicialComplex`, named models `circle`, `sphere_2`, `torus`,
`rp2`, …), `cw_complex`, `cohomology` (`kunneth`, `cohomology_z2`,
`CupProduct`), `homotopy`, `mayer_vietoris`, `poincare`, `euler`,
`singular`, `network` (agent-graph homology via the same machinery).
All re-exported at the root. Failures are panics on malformed shapes
(matrix dimension mismatches in nalgebra) rather than `Result`s;
homology of a dimension beyond the complex is the zero group.

## Honest limitations

- Exact integer SNF: coefficient growth makes large complexes slow;
  this is for small finite models.
- Homotopy/cohomology-ring/singular modules are tables and delegates,
  as labelled in Theory — not computations from geometry.
- No persistent homology, no field-coefficient reduction pipeline
  beyond `cohomology_z2`, no verification that inputs are complexes
  unless the caller runs `is_valid`.

## Not this? Look next

- Need graph spectra/connectivity rather than homology? Use
  [lau-graph-theory](https://github.com/SuperInstance/lau-graph-theory)
  or [lau-network-science](https://github.com/SuperInstance/lau-network-science).
- Need persistent homology at scale? Use a dedicated TDA library.
- Need Lie-algebra structure? Use
  [lau-lie-algebra](https://github.com/SuperInstance/lau-lie-algebra).

## Goes with

Recipe: build a `SimplicialComplex` (or boundary matrices) →
`betti_numbers` / `homology(n)` → cross-check χ against simplex counts
→ feed groups into `kunneth` for products. Companions:
[lau-network-science](https://github.com/SuperInstance/lau-network-science)
(graphs whose cycle space is H₁) and
[lau-graph-theory](https://github.com/SuperInstance/lau-graph-theory)
(Laplacian kernel dimension = components = rank H₀). Handoff types:
`HomologyGroup { free_rank: i64, torsion: Vec<i64> }`.

## Help improve / expand

- Make `induced_homology_matrix` compute the induced map on
  representatives modulo boundaries, or remove it; done when a test
  distinguishes it from `maps\[0\]`.
- Populate `ring_rp2_z2` cup products (a∪a = generator of H²) with a
  test evaluating `CupProduct::compute`.
- A finite complex where χ from simplices disagrees with χ from
  homology ranks falsifies the core claim — submit it.

## References

- Hatcher, A. (2002). *Algebraic Topology*. Cambridge UP. (Chain
  complexes, Künneth, universal coefficients, π₁ tables.)
- Munkres, J. R. (1984). *Elements of Algebraic Topology*.
  Addison-Wesley. (Smith normal form route to homology.)

MIT. Dependencies: `nalgebra`, `serde`.
