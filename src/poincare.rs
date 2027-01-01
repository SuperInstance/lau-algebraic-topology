//! Poincaré duality: H^k(M) ≅ H_{n-k}(M) for closed orientable n-manifolds.

use crate::chain_complex::{HomologyGroup, MAX_SIDE};
use serde::{Deserialize, Serialize};

/// Result of Poincaré duality check.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct PoincareDualityResult {
    /// Whether Poincaré duality holds.
    pub holds: bool,
    /// Dimension of the manifold.
    pub dimension: usize,
    /// Details of the check.
    pub details: String,
}

/// Check Poincaré duality for an n-dimensional closed orientable manifold.
/// Verifies that H^k ≅ H_{n-k} for all k.
/// Compare H^k (from the universal coefficient theorem) with H_{n-k}, ranks and
/// torsion, for k in 0..=n. Every degree 0..=n must be given exactly once.
/// Passing means the groups are consistent with duality, not that they come
/// from a closed orientable manifold.
pub fn check_poincare_duality(homology: &[HomologyGroup], n: usize) -> PoincareDualityResult {
    let done = |holds, details: String| PoincareDualityResult {
        holds,
        dimension: n,
        details,
    };
    if n > MAX_SIDE || homology.len() > MAX_SIDE {
        return done(false, "not checked: over the size limit".into());
    }
    let mut by_degree = Vec::new();
    for k in 0..=n {
        let mut found = homology.iter().filter(|h| h.dimension == k);
        let (Some(h), None) = (found.next(), found.next()) else {
            return done(false, format!("not checked: need exactly one H_{k}"));
        };
        let mut torsion = h.torsion.clone();
        torsion.sort_unstable();
        by_degree.push((h.free_rank, torsion));
    }
    if homology.iter().any(|h| h.dimension > n && !h.is_trivial()) {
        return done(false, format!("there is homology above degree {n}"));
    }
    let mut problems = Vec::new();
    for k in 0..=n {
        let cohomology_torsion = if k == 0 { &[][..] } else { &by_degree[k - 1].1 };
        let (rank, torsion) = &by_degree[n - k];
        if by_degree[k].0 != *rank || cohomology_torsion != torsion.as_slice() {
            problems.push(format!("H^{k} and H_{} differ", n - k));
        }
    }
    if problems.is_empty() {
        done(
            true,
            "consistent with Poincaré duality: H^k and H_{n-k} agree".into(),
        )
    } else {
        done(false, problems.join("; "))
    }
}

pub fn verify_poincare_s2() -> PoincareDualityResult {
    let homology = vec![
        HomologyGroup {
            dimension: 0,
            free_rank: 1,
            torsion: vec![],
        },
        HomologyGroup {
            dimension: 1,
            free_rank: 0,
            torsion: vec![],
        },
        HomologyGroup {
            dimension: 2,
            free_rank: 1,
            torsion: vec![],
        },
    ];
    check_poincare_duality(&homology, 2)
}

/// Verify Poincaré duality for T^2 (torus).
/// H_0 = Z, H_1 = Z², H_2 = Z.
pub fn verify_poincare_torus() -> PoincareDualityResult {
    let homology = vec![
        HomologyGroup {
            dimension: 0,
            free_rank: 1,
            torsion: vec![],
        },
        HomologyGroup {
            dimension: 1,
            free_rank: 2,
            torsion: vec![],
        },
        HomologyGroup {
            dimension: 2,
            free_rank: 1,
            torsion: vec![],
        },
    ];
    check_poincare_duality(&homology, 2)
}

/// Verify Poincaré duality for S^3.
pub fn verify_poincare_s3() -> PoincareDualityResult {
    let homology = vec![
        HomologyGroup {
            dimension: 0,
            free_rank: 1,
            torsion: vec![],
        },
        HomologyGroup {
            dimension: 1,
            free_rank: 0,
            torsion: vec![],
        },
        HomologyGroup {
            dimension: 2,
            free_rank: 0,
            torsion: vec![],
        },
        HomologyGroup {
            dimension: 3,
            free_rank: 1,
            torsion: vec![],
        },
    ];
    check_poincare_duality(&homology, 3)
}

/// Verify Poincaré duality for S^n for arbitrary n.
pub fn verify_poincare_sn(n: usize) -> PoincareDualityResult {
    let homology: Vec<HomologyGroup> = (0..=n.min(MAX_SIDE))
        .map(|k| HomologyGroup {
            dimension: k,
            free_rank: i64::from(k == 0) + i64::from(k == n),
            torsion: vec![],
        })
        .collect();
    check_poincare_duality(&homology, n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_poincare_s2() {
        let result = verify_poincare_s2();
        assert!(result.holds);
    }

    #[test]
    fn test_poincare_torus() {
        let result = verify_poincare_torus();
        assert!(result.holds);
    }

    #[test]
    fn test_poincare_s3() {
        let result = verify_poincare_s3();
        assert!(result.holds);
    }

    #[test]
    fn test_poincare_s4() {
        let result = verify_poincare_sn(4);
        assert!(result.holds);
    }

    #[test]
    fn test_poincare_s5() {
        let result = verify_poincare_sn(5);
        assert!(result.holds);
    }

    #[test]
    fn test_poincare_fails_for_non_manifold() {
        // A wedge of circles doesn't satisfy Poincaré duality
        let homology = vec![
            HomologyGroup {
                dimension: 0,
                free_rank: 1,
                torsion: vec![],
            },
            HomologyGroup {
                dimension: 1,
                free_rank: 3,
                torsion: vec![],
            },
        ];
        let result = check_poincare_duality(&homology, 1);
        // For 1-manifold: H^0 should ≅ H_1 = Z^3, H^1 should ≅ H_0 = Z^1
        // But H^0 = Z^1 ≠ Z^3, so it fails
        // Wait, cohomology H^0 = Hom(H_0, Z) = Z, H^1 = Hom(H_1, Z) ⊕ Ext(H_0, Z) = Z^3
        // So H^0 = Z^1 and H_1 = Z^3... they don't match
        assert!(!result.holds);
    }
}
