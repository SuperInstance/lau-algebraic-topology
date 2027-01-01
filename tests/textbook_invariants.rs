// Invariant tests from the textbook 0.1.1 slice, ported to the 0.2.0 API
// (homology paths return Result; is_abelian is Option<bool> "honest unknown").

use lau_algebraic_topology::chain_complex::{ChainComplex, HomologyGroup};
use lau_algebraic_topology::cohomology::{cohomology_z2, kunneth};
use lau_algebraic_topology::simplicial::{circle, rp2, sphere_2, torus};
use nalgebra::DMatrix;

#[test]
fn euler_equals_alternating_betti() {
    for k in [circle(), sphere_2(), torus()] {
        let alt: i64 = k
            .betti_numbers()
            .unwrap()
            .iter()
            .enumerate()
            .map(|(i, b)| if i % 2 == 0 { *b as i64 } else { -(*b as i64) })
            .sum();
        assert_eq!(k.euler_characteristic(), alt, "{}", k.name);
    }
}

#[test]
fn abelian_flags_corrected() {
    assert_eq!(lau_algebraic_topology::pi1_s1().is_abelian, Some(true));
    assert_eq!(
        lau_algebraic_topology::pi1_space("T^2").is_abelian,
        Some(true)
    );
    assert_eq!(
        lau_algebraic_topology::pi1_space("RP^2").is_abelian,
        Some(true)
    );
}

#[test]
fn kunneth_free_times_torsion() {
    // H_*(S^1) = (Z, Z); H_*(RP^2) = (Z, Z/2, 0).
    // H_2(product): Z (x) 0 + Z (x) Z/2 = Z/2 (free x torsion, once dropped).
    let s1 = vec![
        HomologyGroup {
            dimension: 0,
            free_rank: 1,
            torsion: vec![],
        },
        HomologyGroup {
            dimension: 1,
            free_rank: 1,
            torsion: vec![],
        },
    ];
    let rp = vec![
        HomologyGroup {
            dimension: 0,
            free_rank: 1,
            torsion: vec![],
        },
        HomologyGroup {
            dimension: 1,
            free_rank: 0,
            torsion: vec![2],
        },
        HomologyGroup {
            dimension: 2,
            free_rank: 0,
            torsion: vec![],
        },
    ];
    let h2 = kunneth(&s1, &rp, 2).unwrap();
    assert_eq!(h2.free_rank, 0);
    assert_eq!(h2.torsion, vec![2]);
}

#[test]
fn cohomology_z2_rp2_ext_term() {
    // RP^2 chain complex: C2 -2-> C1 -0-> C0.
    let cc = ChainComplex::from_ranks_and_maps(
        vec![1, 1, 1],
        vec![
            DMatrix::from_row_slice(1, 1, &[0]),
            DMatrix::from_row_slice(1, 1, &[2]),
        ],
    );
    assert_eq!(cohomology_z2(&cc, 0).unwrap().free_rank, 1);
    assert_eq!(cohomology_z2(&cc, 1).unwrap().free_rank, 1);
    assert_eq!(cohomology_z2(&cc, 2).unwrap().free_rank, 1); // Ext(H_1) term
    let _ = rp2();
}
