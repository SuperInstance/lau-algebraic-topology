//! Singular homology: singular simplices and chain maps.

use crate::chain_complex::{ChainComplex, HomologyGroup, MAX_SIDE};
use nalgebra::DMatrix;
use serde::{Deserialize, Serialize};

/// A singular n-simplex is a continuous map σ: Δ^n → X.
/// We represent it abstractly by its label and the space it maps into.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SingularSimplex {
    /// Dimension of the simplex.
    pub dimension: usize,
    /// Label/identifier.
    pub label: String,
    /// Vertices (as indices into the space).
    pub vertices: Vec<usize>,
}

impl SingularSimplex {
    /// Create a new singular simplex.
    pub fn new(dimension: usize, label: &str, vertices: Vec<usize>) -> Self {
        SingularSimplex {
            dimension,
            label: label.to_string(),
            vertices,
        }
    }

    /// The i-th face map: returns the face with vertex i removed.
    /// `None` if there is no vertex `i`.
    pub fn face(&self, i: usize) -> Option<SingularSimplex> {
        if i >= self.vertices.len() {
            return None;
        }
        let mut verts = self.vertices.clone();
        verts.remove(i);
        Some(SingularSimplex::new(
            self.dimension.saturating_sub(1),
            &format!("∂_{}({})", i, self.label),
            verts,
        ))
    }
}

/// A singular chain: a formal linear combination of singular simplices.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SingularChain {
    /// Dimension.
    pub dimension: usize,
    /// Coefficients indexed by simplex index.
    pub coefficients: Vec<i64>,
}

impl SingularChain {
    /// Create a zero chain of given dimension with n generators.
    /// `None` if `n` is over the size limit.
    pub fn zero(dimension: usize, n: usize) -> Option<Self> {
        (n <= MAX_SIDE).then(|| SingularChain {
            dimension,
            coefficients: vec![0; n],
        })
    }

    /// Add two chains.
    /// `None` if the chains differ in degree or length, or on overflow.
    pub fn add(&self, other: &SingularChain) -> Option<SingularChain> {
        if self.dimension != other.dimension || self.coefficients.len() != other.coefficients.len()
        {
            return None;
        }
        let coefficients = self
            .coefficients
            .iter()
            .zip(&other.coefficients)
            .map(|(&a, &b)| a.checked_add(b))
            .collect::<Option<_>>()?;
        Some(SingularChain {
            dimension: self.dimension,
            coefficients,
        })
    }

    /// `None` on overflow.
    pub fn scale(&self, n: i64) -> Option<SingularChain> {
        let coefficients = self
            .coefficients
            .iter()
            .map(|&c| c.checked_mul(n))
            .collect::<Option<_>>()?;
        Some(SingularChain {
            dimension: self.dimension,
            coefficients,
        })
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SingularChainComplex {
    /// The underlying chain complex.
    pub complex: ChainComplex,
    /// Labels for simplices at each dimension.
    pub labels: Vec<Vec<String>>,
}

impl SingularChainComplex {
    /// Create from a pre-built chain complex.
    pub fn from_chain_complex(complex: ChainComplex, labels: Vec<Vec<String>>) -> Self {
        SingularChainComplex { complex, labels }
    }

    /// Compute H_n.
    pub fn homology(&self, n: usize) -> Result<HomologyGroup, String> {
        self.complex.homology(n)
    }

    /// Compute all homology groups.
    pub fn all_homology(&self, max_n: usize) -> Result<Vec<HomologyGroup>, String> {
        self.complex.all_homology(max_n)
    }
}

/// A chain map between singular chain complexes.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ChainMap {
    /// Maps at each dimension: matrix representing the linear map.
    pub maps: Vec<DMatrix<i64>>,
}

impl ChainMap {
    /// Create a new chain map.
    pub fn new(maps: Vec<DMatrix<i64>>) -> Self {
        ChainMap { maps }
    }
}

/// Build a singular chain complex equivalent to a simplicial one.
/// For testing, we just delegate to the simplicial computation.
pub fn singular_homology_of_space(
    complex: &ChainComplex,
    n: usize,
) -> Result<HomologyGroup, String> {
    complex.homology(n)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::simplicial;

    #[test]
    fn test_singular_simplex_face() {
        let sigma = SingularSimplex::new(2, "σ", vec![0, 1, 2]);
        let f0 = sigma.face(0).unwrap();
        assert_eq!(f0.vertices, vec![1, 2]);
        let f1 = sigma.face(1).unwrap();
        assert_eq!(f1.vertices, vec![0, 2]);
    }

    #[test]
    fn test_singular_chain_add() {
        let a = SingularChain {
            dimension: 1,
            coefficients: vec![1, 2, 3],
        };
        let b = SingularChain {
            dimension: 1,
            coefficients: vec![4, 5, 6],
        };
        let c = a.add(&b).unwrap();
        assert_eq!(c.coefficients, vec![5, 7, 9]);
    }

    #[test]
    fn test_singular_homology_circle() {
        let s1 = simplicial::circle();
        let cc = s1.chain_complex();
        let h0 = singular_homology_of_space(&cc, 0).unwrap();
        assert_eq!(h0.free_rank, 1);
        let h1 = singular_homology_of_space(&cc, 1).unwrap();
        assert_eq!(h1.free_rank, 1);
    }

    #[test]
    fn test_singular_chain_complex() {
        let s2 = simplicial::sphere_2();
        let cc = s2.chain_complex();
        let scc = SingularChainComplex::from_chain_complex(
            cc,
            vec![
                vec!["v0".into(), "v1".into(), "v2".into(), "v3".into()],
                vec![],
                vec![],
            ],
        );
        let h0 = scc.homology(0).unwrap();
        assert_eq!(h0.free_rank, 1);
    }
}
