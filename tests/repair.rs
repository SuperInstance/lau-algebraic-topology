use lau_algebraic_topology::*;
use nalgebra::DMatrix;
use std::collections::HashMap;

fn hg(dimension: usize, free_rank: i64, torsion: &[i64]) -> HomologyGroup {
    HomologyGroup {
        dimension,
        free_rank,
        torsion: torsion.to_vec(),
    }
}

/// (edges in one triangle, edges in more than two)
fn edge_use(k: &SimplicialComplex) -> (usize, usize) {
    let mut n = HashMap::new();
    for e in k.simplices_of_dim(1) {
        let c = k
            .simplices_of_dim(2)
            .iter()
            .filter(|t| e.is_subset(t))
            .count();
        *n.entry(c.min(3)).or_insert(0) += 1;
    }
    (*n.get(&1).unwrap_or(&0), *n.get(&3).unwrap_or(&0))
}

#[test]
fn surfaces_are_closed_with_published_homology() {
    for (k, betti, torsion, chi) in [
        (torus(), [1, 2, 1], vec![], 0),
        (klein_bottle(), [1, 1, 0], vec![2], 0),
        (rp2(), [1, 0, 0], vec![2], 1),
    ] {
        assert_eq!(edge_use(&k), (0, 0), "{}", k.name);
        assert_eq!(k.betti_numbers().unwrap(), betti, "{}", k.name);
        assert_eq!(k.homology(1).unwrap().torsion, torsion, "{}", k.name);
        assert_eq!(k.euler_characteristic(), chi, "{}", k.name);
    }
    assert_eq!(mobius_strip().betti_numbers().unwrap()[..2], [1, 1]);
    assert_eq!(edge_use(&mobius_strip()).1, 0);
}

#[test]
fn complete_graph_has_no_void() {
    let mut net = AgentNetwork::new();
    for i in 0..5 {
        net.add_agent(&i.to_string());
        for j in 0..i {
            net.connect(&i.to_string(), &j.to_string());
        }
    }
    net.connect("0", "0");
    let h = net.network_homology(3).unwrap();
    assert_eq!(
        h.iter().map(|h| h.free_rank).collect::<Vec<_>>(),
        [1, 0, 0, 0]
    );
}

#[test]
fn long_chain_of_agents_has_one_component() {
    let mut net = AgentNetwork::new();
    for i in 0..200_000 {
        net.add_agent(&i.to_string());
    }
    for i in 1..200_000 {
        net.connect(&(i - 1).to_string(), &i.to_string());
    }
    assert_eq!(net.num_components(), 1);
}

#[test]
fn z2_cohomology_of_rp2() {
    let c = cw_rp2().chain_complex();
    for n in 0..3 {
        assert_eq!(cohomology_z2(&c, n).unwrap().free_rank, 1, "H^{n}");
    }
}

#[test]
fn a_filled_triangle_is_a_valid_complex() {
    assert!(disk().chain_complex().is_valid());
    assert!(torus().chain_complex().is_valid());
}

#[test]
fn kunneth_keeps_free_times_torsion() {
    let rp2 = [hg(0, 1, &[]), hg(1, 0, &[2]), hg(2, 0, &[])];
    let s1 = [hg(0, 1, &[]), hg(1, 1, &[])];
    let h = kunneth_all(&rp2, &s1, 3).unwrap();
    assert_eq!((h[1].free_rank, h[1].torsion.clone()), (1, vec![2]));
    assert_eq!((h[2].free_rank, h[2].torsion.clone()), (0, vec![2]));
    assert!(h[3].is_trivial());
}

#[test]
fn abelian_groups_are_called_abelian() {
    assert_eq!(pi1_s1().is_abelian, Some(true));
    assert_eq!(pi1_space("T^2").is_abelian, Some(true));
    assert!(FundamentalGroup::of_rp2().is_abelian);
    assert!(pin_s1(1).description.starts_with('Z'));
}

#[test]
fn duality_with_a_missing_group_is_not_verified() {
    assert!(!check_poincare_duality(&[hg(0, 1, &[])], 3).holds);
    let torsion_mismatch = [hg(0, 1, &[]), hg(1, 0, &[2]), hg(2, 0, &[]), hg(3, 1, &[])];
    assert!(check_poincare_duality(&torsion_mismatch, 3).holds);
}

#[test]
fn a_partial_or_wrong_check_does_not_pass_duality() {
    let wrong = [hg(0, 1, &[]), hg(1, 0, &[2]), hg(2, 1, &[]), hg(3, 1, &[])];
    assert!(!check_poincare_duality(&wrong, 3).holds);
}

#[test]
fn unknown_homotopy_is_said_to_be_unknown() {
    assert_eq!(pik_sn(7, 4).is_abelian, None);
    assert_eq!(pi1_space("lens space").is_abelian, None);
    assert_eq!(pin_sn(3).description, "Z");
}

#[test]
fn oversize_input_is_refused() {
    let mut k = SimplicialComplex::new("big");
    let many: Vec<usize> = (0..40).collect();
    assert!(k.add_simplex(&many).is_err());
    assert_eq!(k.dimension(), 0);
    assert!(EulerInfo::torus(100).is_none());
}

#[test]
fn kunneth_of_two_projective_planes() {
    let rp2 = [hg(0, 1, &[]), hg(1, 0, &[2]), hg(2, 0, &[])];
    let h = kunneth_all(&rp2, &rp2, 4).unwrap();
    let got: Vec<_> = h.iter().map(|h| (h.free_rank, h.torsion.len())).collect();
    // Hatcher, section 3.B: H_1 = (Z/2)^2, H_2 = H_3 = Z/2.
    assert_eq!(got, [(1, 0), (0, 2), (0, 1), (0, 1), (0, 0)]);
}

/// Rank over GF(p) by plain elimination.
fn rank_mod(mat: &DMatrix<i64>, p: i64) -> usize {
    let mut a: Vec<Vec<i64>> = (0..mat.nrows())
        .map(|i| {
            (0..mat.ncols())
                .map(|j| mat[(i, j)].rem_euclid(p))
                .collect()
        })
        .collect();
    let mut r = 0;
    for c in 0..mat.ncols() {
        let Some(piv) = (r..a.len()).find(|&i| a[i][c] != 0) else {
            continue;
        };
        a.swap(r, piv);
        let inv = (1..p).find(|x| x * a[r][c] % p == 1).unwrap();
        for i in r + 1..a.len() {
            let f = a[i][c] * inv % p;
            let pivot = a[r].clone();
            for (x, y) in a[i].iter_mut().zip(&pivot) {
                *x = (*x - f * y).rem_euclid(p);
            }
        }
        r += 1;
    }
    r
}

#[test]
fn random_complexes_agree_with_ranks_mod_p() {
    let mut seed = 12345u64;
    let mut next = move |n: u64| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 33) % n
    };
    for case in 0..300 {
        let mut k = SimplicialComplex::new("random");
        for _ in 0..1 + next(14) {
            let s: Vec<usize> = (0..1 + next(4)).map(|_| next(7) as usize).collect();
            k.add_simplex(&s).unwrap();
        }
        let cc = k.chain_complex();
        assert!(cc.is_valid(), "case {case}");
        for p in [2, 10007] {
            let ranks: Vec<usize> = cc.boundary_maps.iter().map(|m| rank_mod(m, p)).collect();
            for n in 0..=k.dimension() {
                let below = if n == 0 { 0 } else { ranks[n - 1] };
                let brute = cc.ranks[n] - below - ranks.get(n).copied().unwrap_or(0);
                let got = if p == 2 {
                    cohomology_z2(&cc, n).unwrap().free_rank
                } else {
                    cc.homology(n).unwrap().free_rank
                };
                assert_eq!(got as usize, brute, "case {case} degree {n} mod {p}");
            }
        }
    }
}
