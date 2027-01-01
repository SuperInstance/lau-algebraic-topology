//! Simplicial complexes and simplicial homology.

use crate::chain_complex::{ChainComplex, HomologyGroup, MAX_SIDE};
use nalgebra::DMatrix;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeSet, HashMap, HashSet};

/// A vertex index.
pub type Vertex = usize;

/// A simplex represented as a sorted set of vertices.
pub type Simplex = BTreeSet<Vertex>;

/// A simplicial complex.
/// Most vertices one simplex may have (a 12-vertex simplex has 4095 faces).
pub const MAX_SIMPLEX_VERTICES: usize = 12;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(try_from = "Saved")]
pub struct SimplicialComplex {
    /// All simplices, indexed by dimension.
    simplices: Vec<HashSet<BTreeSet<Vertex>>>,
    /// All vertices.
    vertices: HashSet<Vertex>,
    /// Name for display.
    pub name: String,
}

/// The stored form, checked on loading.
#[derive(Deserialize)]
struct Saved {
    simplices: Vec<HashSet<BTreeSet<Vertex>>>,
    vertices: HashSet<Vertex>,
    name: String,
}

impl TryFrom<Saved> for SimplicialComplex {
    type Error = String;

    fn try_from(saved: Saved) -> Result<Self, String> {
        let mut out = SimplicialComplex::new(&saved.name);
        for (dim, set) in saved.simplices.iter().enumerate() {
            for s in set {
                if s.len() != dim + 1 {
                    return Err(format!(
                        "a {}-vertex simplex is filed under dimension {dim}",
                        s.len()
                    ));
                }
                out.add_simplex(&s.iter().copied().collect::<Vec<_>>())?;
            }
        }
        if out.vertices != saved.vertices {
            return Err("vertex list does not match the simplices".into());
        }
        Ok(out)
    }
}

impl SimplicialComplex {
    /// Create a new empty simplicial complex.
    pub fn new(name: &str) -> Self {
        SimplicialComplex {
            simplices: Vec::new(),
            vertices: HashSet::new(),
            name: name.to_string(),
        }
    }

    /// Add a simplex and all its faces.
    /// Add a simplex and all its faces. Refused, leaving the complex unchanged,
    /// if it is empty, has more than [`MAX_SIMPLEX_VERTICES`] vertices, or would
    /// put more than [`MAX_SIDE`] simplices in one dimension.
    pub fn add_simplex(&mut self, vertices: &[Vertex]) -> Result<(), String> {
        let simplex: BTreeSet<Vertex> = vertices.iter().take(MAX_SIDE).copied().collect();
        if simplex.is_empty() {
            return Err("a simplex needs at least one vertex".into());
        }
        if simplex.len() > MAX_SIMPLEX_VERTICES || vertices.len() > MAX_SIDE {
            return Err(format!(
                "over {MAX_SIMPLEX_VERTICES} vertices in one simplex"
            ));
        }
        let list: Vec<Vertex> = simplex.iter().copied().collect();
        let mut new: Vec<BTreeSet<Vertex>> = Vec::new();
        let mut added = vec![0usize; list.len()];
        for mask in 1u32..(1 << list.len()) {
            let face: BTreeSet<Vertex> = (0..list.len())
                .filter(|i| mask & (1 << i) != 0)
                .map(|i| list[i])
                .collect();
            let dim = face.len() - 1;
            if !self.simplices.get(dim).is_some_and(|s| s.contains(&face)) {
                added[dim] += 1;
                if self.num_simplices(dim) + added[dim] > MAX_SIDE {
                    return Err(format!("over {MAX_SIDE} simplices of dimension {dim}"));
                }
                new.push(face);
            }
        }
        while self.simplices.len() < list.len() {
            self.simplices.push(HashSet::new());
        }
        for face in new {
            self.simplices[face.len() - 1].insert(face);
        }
        self.vertices.extend(list);
        Ok(())
    }

    pub fn num_simplices(&self, dim: usize) -> usize {
        self.simplices.get(dim).map(|s| s.len()).unwrap_or(0)
    }

    /// Get the dimension (highest dimension of any simplex).
    pub fn dimension(&self) -> usize {
        self.simplices.len().saturating_sub(1)
    }

    /// Get all simplices of given dimension, sorted.
    pub fn simplices_of_dim(&self, dim: usize) -> Vec<BTreeSet<Vertex>> {
        let mut result: Vec<_> = self
            .simplices
            .get(dim)
            .map(|s| s.iter().cloned().collect())
            .unwrap_or_default();
        result.sort();
        result
    }

    /// Build the boundary matrix for dimension n+1 -> n.
    /// boundary_maps\[n\] represents d_{n+1}: C_{n+1} -> C_n.
    fn boundary_matrix(&self, dim: usize) -> DMatrix<i64> {
        // Boundary map d_{dim+1}: C_{dim+1} -> C_{dim}
        let targets = self.simplices_of_dim(dim);
        let sources = self.simplices_of_dim(dim + 1);

        if sources.is_empty() || targets.is_empty() {
            return DMatrix::zeros(targets.len(), sources.len());
        }

        // Build index maps
        let target_idx: HashMap<BTreeSet<Vertex>, usize> = targets
            .iter()
            .enumerate()
            .map(|(i, s)| (s.clone(), i))
            .collect();

        let mut mat = DMatrix::zeros(targets.len(), sources.len());

        for (j, simplex) in sources.iter().enumerate() {
            let vertices: Vec<_> = simplex.iter().copied().collect();
            // Boundary = sum over faces with sign (-1)^i
            for (i, _) in vertices.iter().enumerate() {
                let mut face = simplex.clone();
                face.remove(&vertices[i]);
                if let Some(&row) = target_idx.get(&face) {
                    mat[(row, j)] += if i % 2 == 0 { 1 } else { -1 };
                }
            }
        }

        mat
    }

    /// Build the chain complex for this simplicial complex.
    pub fn chain_complex(&self) -> ChainComplex {
        let max_dim = self.dimension();
        let mut boundary_maps = Vec::new();

        let mut ranks = Vec::new();
        for d in 0..=max_dim {
            ranks.push(self.num_simplices(d));
        }

        for d in 0..max_dim {
            boundary_maps.push(self.boundary_matrix(d));
        }

        ChainComplex::from_ranks_and_maps(ranks, boundary_maps)
    }

    /// Compute homology group H_n.
    pub fn homology(&self, n: usize) -> Result<HomologyGroup, String> {
        self.chain_complex().homology(n)
    }

    /// Compute all homology groups up to the dimension of the complex.
    pub fn all_homology(&self) -> Result<Vec<HomologyGroup>, String> {
        self.chain_complex().all_homology(self.dimension())
    }

    /// Compute Betti numbers.
    pub fn betti_numbers(&self) -> Result<Vec<usize>, String> {
        self.chain_complex().betti_numbers(self.dimension())
    }

    /// Euler characteristic: χ = Σ (-1)^n * (number of n-simplices).
    pub fn euler_characteristic(&self) -> i64 {
        let mut chi = 0i64;
        for d in 0..=self.dimension() {
            chi += if d % 2 == 0 { 1 } else { -1 } * self.num_simplices(d) as i64;
        }
        chi
    }

    /// Number of vertices.
    pub fn num_vertices(&self) -> usize {
        self.vertices.len()
    }

    /// Number of edges.
    pub fn num_edges(&self) -> usize {
        self.num_simplices(1)
    }
}

// ============ Construction helpers for well-known spaces ============

/// Build a simplicial complex homeomorphic to S^1 (circle).
fn built(name: &str, facets: impl IntoIterator<Item = Vec<Vertex>>) -> SimplicialComplex {
    let mut k = SimplicialComplex::new(name);
    for f in facets {
        k.add_simplex(&f).expect("built-in complexes are small");
    }
    k
}

pub fn circle() -> SimplicialComplex {
    built("S^1", [vec![0, 1], vec![1, 2], vec![0, 2]])
}

/// Boundary of a tetrahedron.
pub fn sphere_2() -> SimplicialComplex {
    built(
        "S^2",
        [vec![0, 1, 2], vec![0, 1, 3], vec![0, 2, 3], vec![1, 2, 3]],
    )
}

/// Boundary of an (n+1)-simplex. Refused for `n` of 11 or more, which is over
/// the size limits.
pub fn sphere_n(n: usize) -> Result<SimplicialComplex, String> {
    if n >= MAX_SIMPLEX_VERTICES - 1 {
        return Err(format!(
            "sphere_n supports n below {}",
            MAX_SIMPLEX_VERTICES - 1
        ));
    }
    let mut k = SimplicialComplex::new(&format!("S^{n}"));
    for i in 0..=n + 1 {
        let face: Vec<usize> = (0..=n + 1).filter(|&v| v != i).collect();
        k.add_simplex(&face)?;
    }
    Ok(k)
}

/// The 7-vertex (Moebius) triangulation of the torus.
pub fn torus() -> SimplicialComplex {
    built(
        "T^2",
        (0..7).flat_map(|i| {
            [
                vec![i, (i + 1) % 7, (i + 3) % 7],
                vec![i, (i + 2) % 7, (i + 3) % 7],
            ]
        }),
    )
}

/// The 6-vertex triangulation of the projective plane.
pub fn rp2() -> SimplicialComplex {
    let t = [
        [0, 1, 3],
        [0, 1, 5],
        [0, 2, 3],
        [0, 2, 4],
        [0, 4, 5],
        [1, 2, 4],
        [1, 2, 5],
        [1, 3, 4],
        [2, 3, 5],
        [3, 4, 5],
    ];
    built("RP²", t.map(|t| t.to_vec()))
}

/// A 3 by 3 grid of squares, each cut in two, with one pair of sides glued
/// straight and the other reversed.
pub fn klein_bottle() -> SimplicialComplex {
    let at = |x: usize, y: usize| {
        if y == 3 {
            (3 - x % 3) % 3
        } else {
            y * 3 + x % 3
        }
    };
    built(
        "Klein bottle",
        (0..3).flat_map(move |x| {
            (0..3).flat_map(move |y| {
                [
                    vec![at(x, y), at(x + 1, y), at(x + 1, y + 1)],
                    vec![at(x, y), at(x, y + 1), at(x + 1, y + 1)],
                ]
            })
        }),
    )
}

/// The 5-vertex Moebius strip.
pub fn mobius_strip() -> SimplicialComplex {
    built(
        "Möbius strip",
        (0..5).map(|i| vec![i, (i + 1) % 5, (i + 2) % 5]),
    )
}

pub fn point() -> SimplicialComplex {
    built("pt", [vec![0]])
}

pub fn interval() -> SimplicialComplex {
    built("I", [vec![0, 1]])
}

pub fn disk() -> SimplicialComplex {
    built("D^2", [vec![0, 1, 2]])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_point_homology() {
        let p = point();
        let h0 = p.homology(0).unwrap();
        assert_eq!(h0.free_rank, 1);
        assert!(h0.torsion.is_empty());
        let h1 = p.homology(1).unwrap();
        assert!(h1.is_trivial());
    }

    #[test]
    fn test_circle_homology() {
        let s1 = circle();
        let h0 = s1.homology(0).unwrap();
        assert_eq!(h0.free_rank, 1);
        let h1 = s1.homology(1).unwrap();
        assert_eq!(h1.free_rank, 1);
        let h2 = s1.homology(2).unwrap();
        assert!(h2.is_trivial());
    }

    #[test]
    fn test_s2_homology() {
        let s2 = sphere_2();
        let h0 = s2.homology(0).unwrap();
        assert_eq!(h0.free_rank, 1);
        let h1 = s2.homology(1).unwrap();
        assert!(h1.is_trivial());
        let h2 = s2.homology(2).unwrap();
        assert_eq!(h2.free_rank, 1);
    }

    #[test]
    fn test_sphere_n_homology() {
        // S^3
        let s3 = sphere_n(3).unwrap();
        let h0 = s3.homology(0).unwrap();
        assert_eq!(h0.free_rank, 1);
        let h1 = s3.homology(1).unwrap();
        assert!(h1.is_trivial());
        let h2 = s3.homology(2).unwrap();
        assert!(h2.is_trivial());
        let h3 = s3.homology(3).unwrap();
        assert_eq!(h3.free_rank, 1);
    }

    #[test]
    fn test_disk_contractible() {
        let d = disk();
        let h0 = d.homology(0).unwrap();
        assert_eq!(h0.free_rank, 1);
        let h1 = d.homology(1).unwrap();
        assert!(h1.is_trivial());
    }

    #[test]
    fn test_circle_euler() {
        let s1 = circle();
        // 3 vertices, 3 edges: χ = 3 - 3 = 0
        assert_eq!(s1.euler_characteristic(), 0);
    }

    #[test]
    fn test_s2_euler() {
        let s2 = sphere_2();
        // 4 vertices, 6 edges, 4 triangles: χ = 4 - 6 + 4 = 2
        assert_eq!(s2.euler_characteristic(), 2);
    }

    #[test]
    fn test_interval_contractible() {
        let i = interval();
        let h0 = i.homology(0).unwrap();
        assert_eq!(h0.free_rank, 1);
        let h1 = i.homology(1).unwrap();
        assert!(h1.is_trivial());
    }

    #[test]
    fn test_mobius_strip_homology() {
        let m = mobius_strip();
        let h0 = m.homology(0).unwrap();
        assert_eq!(h0.free_rank, 1);
        let h1 = m.homology(1).unwrap();
        assert_eq!(h1.free_rank, 1); // Z for Möbius strip H_1
    }
}
