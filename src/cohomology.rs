//! Cohomology with coefficients, cup product, and Künneth formula.

use crate::chain_complex::{ChainComplex, HomologyGroup, MAX_SIDE};
use nalgebra::DMatrix;
use serde::{Deserialize, Serialize};

/// Cohomology group H^n(X; Z).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CohomologyGroup {
    /// Dimension n.
    pub dimension: usize,
    /// Free rank.
    pub free_rank: i64,
    /// Torsion coefficients.
    pub torsion: Vec<i64>,
}

impl CohomologyGroup {
    /// Check if trivial.
    pub fn is_trivial(&self) -> bool {
        self.free_rank == 0 && self.torsion.is_empty()
    }
}

/// Compute cohomology from homology using universal coefficient theorem:
/// H^n(X; Z) ≅ Hom(H_n(X), Z) ⊕ Ext(H_{n-1}(X), Z)
/// For free H_n: H^n ≅ Z^{rank(H_n)} ⊕ torsion from H_{n-1}.
pub fn cohomology_from_homology(
    hom_n: &HomologyGroup,
    hom_n_minus_1: &HomologyGroup,
) -> CohomologyGroup {
    let free_rank = hom_n.free_rank;
    // Torsion of H_{n-1} becomes torsion in H^n via Ext
    let torsion = hom_n_minus_1.torsion.clone();
    CohomologyGroup {
        dimension: hom_n.dimension,
        free_rank,
        torsion,
    }
}

/// Compute all cohomology groups from homology groups.
pub fn all_cohomology(homology: &[HomologyGroup]) -> Vec<CohomologyGroup> {
    let mut result = Vec::new();
    for (i, h) in homology.iter().enumerate() {
        let h_prev = if i > 0 {
            &homology[i - 1]
        } else {
            &HomologyGroup {
                dimension: 0,
                free_rank: 0,
                torsion: vec![],
            }
        };
        result.push(cohomology_from_homology(h, h_prev));
    }
    result
}

/// Cup product structure.
/// For a space X, the cup product ⌣: H^p × H^q → H^{p+q}.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CupProduct {
    /// Source dimension p.
    pub p: usize,
    /// Source dimension q.
    pub q: usize,
    /// Target dimension p+q.
    pub target_dim: usize,
    /// The product matrix: maps H^p ⊗ H^q → H^{p+q}.
    pub product_matrix: DMatrix<i64>,
}

impl CupProduct {
    /// Create a new cup product.
    pub fn new(p: usize, q: usize, matrix: DMatrix<i64>) -> Self {
        CupProduct {
            p,
            q,
            target_dim: p + q,
            product_matrix: matrix,
        }
    }

    /// Compute the cup product of two cohomology classes.
    /// `a^T M b`, or an error if the lengths do not match the matrix or the
    /// result leaves `i64`.
    pub fn compute(&self, a: &[i64], b: &[i64]) -> Result<Vec<i64>, String> {
        let m = &self.product_matrix;
        if (a.len(), b.len()) != m.shape() {
            return Err(format!(
                "lengths {}, {} do not match {:?}",
                a.len(),
                b.len(),
                m.shape()
            ));
        }
        let mut sum = 0i128;
        for (i, &x) in a.iter().enumerate() {
            for (j, &y) in b.iter().enumerate() {
                sum = (x as i128 * m[(i, j)] as i128)
                    .checked_mul(y as i128)
                    .and_then(|t| sum.checked_add(t))
                    .ok_or("overflow")?;
            }
        }
        Ok(vec![i64::try_from(sum).map_err(|_| "overflow")?])
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CohomologyRing {
    /// Cohomology groups.
    pub groups: Vec<CohomologyGroup>,
    /// Cup products.
    pub cup_products: Vec<CupProduct>,
}

impl CohomologyRing {
    /// Compute the cup product ring of RP².
    /// H*(RP²; Z/2) = Z/2\[a\]/(a³) where a ∈ H^1.
    pub fn ring_rp2_z2() -> Self {
        let groups = vec![
            CohomologyGroup {
                dimension: 0,
                free_rank: 0,
                torsion: vec![2],
            },
            CohomologyGroup {
                dimension: 1,
                free_rank: 0,
                torsion: vec![2],
            },
            CohomologyGroup {
                dimension: 2,
                free_rank: 0,
                torsion: vec![2],
            },
        ];
        CohomologyRing {
            groups,
            // H^1 x H^1 -> H^2 is non-zero; read entries mod 2.
            cup_products: vec![CupProduct::new(1, 1, DMatrix::from_row_slice(1, 1, &[1]))],
        }
    }
}

/// Künneth formula: H_n(X × Y) in terms of H_*(X) and H_*(Y).
/// H_n(X × Y) ≅ ⊕_{p+q=n} H_p(X) ⊗ H_q(Y) ⊕ ⊕_{p+q=n-1} Tor(H_p(X), H_q(Y))
/// Kunneth theorem for H_n of a product. Degrees absent from an input are
/// taken to be zero groups.
pub fn kunneth(
    hom_x: &[HomologyGroup],
    hom_y: &[HomologyGroup],
    n: usize,
) -> Result<HomologyGroup, String> {
    if n > MAX_SIDE || hom_x.len() > MAX_SIDE || hom_y.len() > MAX_SIDE {
        return Err(format!("degrees are limited to {MAX_SIDE}"));
    }
    let too_big = || "result is too large".to_string();
    let mut free_rank = 0i64;
    let mut torsion = Vec::new();
    let find = |h: &[HomologyGroup], d: usize| h.iter().find(|g| g.dimension == d).cloned();
    // `copies` summands Z/t for each t in `list`.
    let repeat = |out: &mut Vec<i64>, list: &[i64], copies: i64| -> Result<(), String> {
        for &t in list {
            let copies = usize::try_from(copies).map_err(|_| "negative rank")?;
            if copies > MAX_SIDE || out.len() + copies > MAX_SIDE {
                return Err(too_big());
            }
            out.extend(std::iter::repeat_n(t, copies));
        }
        Ok(())
    };
    for p in 0..=n {
        // Tensor terms have p + q = n; Tor terms have p + q = n - 1.
        for (q, tensor) in [(Some(n - p), true), ((n - p).checked_sub(1), false)] {
            let (Some(q), Some(hp)) = (q, find(hom_x, p)) else {
                continue;
            };
            let Some(hq) = find(hom_y, q) else { continue };
            if tensor {
                free_rank = hp
                    .free_rank
                    .checked_mul(hq.free_rank)
                    .and_then(|r| free_rank.checked_add(r))
                    .ok_or_else(too_big)?;
                repeat(&mut torsion, &hq.torsion, hp.free_rank)?;
                repeat(&mut torsion, &hp.torsion, hq.free_rank)?;
            }
            for &t1 in &hp.torsion {
                for &t2 in &hq.torsion {
                    let g = gcd(t1, t2);
                    if g > 1 {
                        repeat(&mut torsion, &[g], 1)?;
                    }
                }
            }
        }
    }
    torsion.sort_unstable();

    Ok(HomologyGroup {
        dimension: n,
        free_rank,
        torsion,
    })
}

pub fn kunneth_all(
    hom_x: &[HomologyGroup],
    hom_y: &[HomologyGroup],
    max_n: usize,
) -> Result<Vec<HomologyGroup>, String> {
    if max_n > MAX_SIDE {
        return Err(format!("degrees are limited to {MAX_SIDE}"));
    }
    (0..=max_n).map(|n| kunneth(hom_x, hom_y, n)).collect()
}

fn gcd(a: i64, b: i64) -> i64 {
    let (mut a, mut b) = (a.unsigned_abs(), b.unsigned_abs());
    while b != 0 {
        let t = b;
        b = a % b;
        a = t;
    }
    i64::try_from(a).unwrap_or(0)
}

/// Compute cohomology with Z/2 coefficients from a chain complex.
/// H^n with Z/2 coefficients. By the universal coefficient theorem its rank is
/// the free rank of H_n plus the even torsion summands of H_n and H_{n-1}.
pub fn cohomology_z2(complex: &ChainComplex, n: usize) -> Result<CohomologyGroup, String> {
    let even = |h: &HomologyGroup| h.torsion.iter().filter(|&&t| t % 2 == 0).count() as i64;
    let hom = complex.homology(n)?;
    let below = match n {
        0 => 0,
        _ => even(&complex.homology(n - 1)?),
    };
    Ok(CohomologyGroup {
        dimension: n,
        free_rank: hom.free_rank + even(&hom) + below,
        torsion: vec![],
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cw_complex;
    use crate::simplicial;

    #[test]
    fn test_cohomology_s1() {
        let s1 = simplicial::circle();
        let cc = s1.chain_complex();
        let h0 = cc.homology(0).unwrap();
        let h1 = cc.homology(1).unwrap();
        let coh0 = cohomology_from_homology(
            &h0,
            &HomologyGroup {
                dimension: 0,
                free_rank: 0,
                torsion: vec![],
            },
        );
        assert_eq!(coh0.free_rank, 1);
        let coh1 = cohomology_from_homology(&h1, &h0);
        assert_eq!(coh1.free_rank, 1);
    }

    #[test]
    fn test_cohomology_s2() {
        let s2 = simplicial::sphere_2();
        let cc = s2.chain_complex();
        let h2 = cc.homology(2).unwrap();
        let h1 = cc.homology(1).unwrap();
        let coh2 = cohomology_from_homology(&h2, &h1);
        assert_eq!(coh2.free_rank, 1);
    }

    #[test]
    fn test_kunneth_s1_s1() {
        // S^1 × S^1 = T^2
        let hom_s1 = vec![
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
        let result = kunneth_all(&hom_s1, &hom_s1, 2).unwrap();
        assert_eq!(result[0].free_rank, 1); // H_0 = Z
        assert_eq!(result[1].free_rank, 2); // H_1 = Z²
        assert_eq!(result[2].free_rank, 1); // H_2 = Z
    }

    #[test]
    fn test_kunneth_s1_s2() {
        // S^1 × S^2
        let hom_s1 = vec![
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
        let hom_s2 = vec![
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
        let result = kunneth_all(&hom_s1, &hom_s2, 3).unwrap();
        assert_eq!(result[0].free_rank, 1);
        assert_eq!(result[1].free_rank, 1);
        assert_eq!(result[2].free_rank, 1);
        assert_eq!(result[3].free_rank, 1);
    }

    #[test]
    fn test_cup_product_creation() {
        let cp = CupProduct::new(1, 1, DMatrix::from_row_slice(1, 1, &[1]));
        assert_eq!(cp.target_dim, 2);
        let result = cp.compute(&[1], &[1]).unwrap();
        assert_eq!(result, vec![1]);
    }

    #[test]
    fn test_cohomology_z2() {
        let s1 = simplicial::circle();
        let cc = s1.chain_complex();
        let coh0 = cohomology_z2(&cc, 0).unwrap();
        assert_eq!(coh0.free_rank, 1);
    }

    #[test]
    fn test_cohomology_rp2() {
        let rp2 = cw_complex::cw_rp2();
        let cc = rp2.chain_complex();
        let h1 = cc.homology(1).unwrap();
        // H_1(RP²) = Z/2, so H^1(RP²;Z) = Hom(Z/2, Z) ⊕ Ext(Z, Z) = 0 + 0 = 0
        // Actually by UCT: H^1 = Hom(H_1, Z) ⊕ Ext(H_0, Z) = Hom(Z/2, Z) ⊕ Ext(Z, Z) = 0
        // H^2 = Hom(H_2, Z) ⊕ Ext(H_1, Z) = 0 ⊕ Ext(Z/2, Z) = Z/2
        let coh2 = cohomology_from_homology(&cc.homology(2).unwrap(), &h1);
        assert!(coh2.torsion.contains(&2));
    }
}
