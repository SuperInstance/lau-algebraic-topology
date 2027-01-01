//! Mayer-Vietoris sequence: Betti numbers of X = A ∪ B.

use crate::chain_complex::{HomologyGroup, MAX_SIDE};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct MayerVietorisResult {
    /// Betti numbers of A ∪ B. Torsion cannot be found from these inputs.
    pub free_ranks: Vec<usize>,
    pub homology_a: Vec<HomologyGroup>,
    pub homology_b: Vec<HomologyGroup>,
    pub homology_ab: Vec<HomologyGroup>,
}

/// Exactness gives rank H_n(X) = a_n + b_n - r_n + c_{n-1} - r_{n-1}, where a, b
/// and c are the Betti numbers of A, B and A ∩ B, and r_n is the rank of the map
/// H_n(A ∩ B) -> H_n(A) ⊕ H_n(B). The ranks of the groups alone do not fix the
/// answer, so `map_ranks[n]` = r_n must be given. Missing degrees are zero.
pub fn mayer_vietoris_homology(
    hom_a: &[HomologyGroup],
    hom_b: &[HomologyGroup],
    hom_ab: &[HomologyGroup],
    map_ranks: &[usize],
    max_dim: usize,
) -> Result<MayerVietorisResult, String> {
    if max_dim > MAX_SIDE {
        return Err(format!("degrees are limited to {MAX_SIDE}"));
    }
    let rank = |hom: &[HomologyGroup], dim: usize| -> Result<i128, String> {
        let r = hom
            .iter()
            .find(|h| h.dimension == dim)
            .map_or(0, |h| h.free_rank);
        if r < 0 {
            return Err(format!("negative rank in degree {dim}"));
        }
        Ok(r.into())
    };
    let mut free_ranks = Vec::new();
    let (mut c_below, mut r_below) = (0i128, 0i128);
    for n in 0..=max_dim {
        let (a, b, c) = (rank(hom_a, n)?, rank(hom_b, n)?, rank(hom_ab, n)?);
        let r = map_ranks.get(n).map_or(0, |&r| r as i128);
        if r > c.min(a + b) {
            return Err(format!("map rank {r} is impossible in degree {n}"));
        }
        let x = a + b - r + c_below - r_below;
        free_ranks.push(usize::try_from(x).map_err(|_| "rank is too large")?);
        (c_below, r_below) = (c, r);
    }

    Ok(MayerVietorisResult {
        free_ranks,
        homology_a: hom_a.to_vec(),
        homology_b: hom_b.to_vec(),
        homology_ab: hom_ab.to_vec(),
    })
}

fn free(dimension: usize, free_rank: i64) -> HomologyGroup {
    HomologyGroup {
        dimension,
        free_rank,
        torsion: vec![],
    }
}

/// The homology of S^n (the known answer). `None` over the size limit.
pub fn sphere_homology_mv(n: usize) -> Option<Vec<HomologyGroup>> {
    (n <= MAX_SIDE).then(|| {
        (0..=n)
            .map(|k| free(k, i64::from(k == 0) + i64::from(k == n)))
            .collect()
    })
}

/// Two circles joined at a point: Betti numbers [1, 2].
pub fn wedge_s1_s1_homology() -> Result<MayerVietorisResult, String> {
    let circle = [free(0, 1), free(1, 1)];
    mayer_vietoris_homology(&circle, &circle, &[free(0, 1)], &[1], 1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_mv_sphere_1() {
        let h = sphere_homology_mv(1).unwrap();
        assert_eq!(h[0].free_rank, 1);
        let h1 = h.iter().find(|g| g.dimension == 1).unwrap();
        assert_eq!(h1.free_rank, 1);
    }

    #[test]
    fn test_mv_sphere_2() {
        let h = sphere_homology_mv(2).unwrap();
        assert_eq!(h[0].free_rank, 1);
        let h1 = h.iter().find(|g| g.dimension == 1);
        assert!(h1.unwrap().is_trivial());
        let h2 = h.iter().find(|g| g.dimension == 2).unwrap();
        assert_eq!(h2.free_rank, 1);
    }

    #[test]
    fn test_mv_sphere_3() {
        let h = sphere_homology_mv(3).unwrap();
        assert_eq!(h[0].free_rank, 1);
        let h3 = h.iter().find(|g| g.dimension == 3).unwrap();
        assert_eq!(h3.free_rank, 1);
    }

    #[test]
    fn test_wedge_s1_s1() {
        let result = wedge_s1_s1_homology().unwrap();
        assert_eq!(result.free_ranks, [1, 2]);
    }

    #[test]
    fn test_mv_union_disks() {
        let hom_a = vec![HomologyGroup {
            dimension: 0,
            free_rank: 1,
            torsion: vec![],
        }];
        let hom_b = vec![HomologyGroup {
            dimension: 0,
            free_rank: 1,
            torsion: vec![],
        }];
        let hom_ab = vec![HomologyGroup {
            dimension: 0,
            free_rank: 1,
            torsion: vec![],
        }];
        let result = mayer_vietoris_homology(&hom_a, &hom_b, &hom_ab, &[1], 1).unwrap();
        assert_eq!(result.free_ranks, [1, 0]);
    }

    #[test]
    fn test_mv_circle_from_two_arcs() {
        let arc = [free(0, 1)];
        let result = mayer_vietoris_homology(&arc, &arc, &[free(0, 2)], &[1], 1).unwrap();
        assert_eq!(result.free_ranks, [1, 1]);
    }
}
