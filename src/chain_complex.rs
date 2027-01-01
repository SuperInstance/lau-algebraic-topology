//! Chain complexes, boundary operators, and homology computation.

use nalgebra::DMatrix;
use serde::{Deserialize, Serialize};
use std::fmt;

/// Element of Z (integer ring).
pub type Z = i64;

/// Type alias for dynamic matrix over Z.
pub type ZMatrix = DMatrix<Z>;

/// A chain complex over Z.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ChainComplex {
    /// Boundary matrices: boundary_maps\[k\] is d_{k+1}: C_{k+1} -> C_k.
    pub boundary_maps: Vec<ZMatrix>,
    /// Rank (number of generators) at each dimension.
    pub ranks: Vec<usize>,
}

impl ChainComplex {
    /// Create a chain complex with given ranks and boundary maps.
    pub fn from_ranks_and_maps(ranks: Vec<usize>, boundary_maps: Vec<ZMatrix>) -> Self {
        ChainComplex {
            boundary_maps,
            ranks,
        }
    }

    /// Create a trivial chain complex.
    pub fn trivial() -> Self {
        ChainComplex {
            boundary_maps: vec![],
            ranks: vec![],
        }
    }

    #[allow(dead_code)]
    fn gcd(a: Z, b: Z) -> Z {
        let (mut a, mut b) = (a.abs(), b.abs());
        while b != 0 {
            let t = b;
            b = a % b;
            a = t;
        }
        a
    }

    /// Compute the Smith normal form of a matrix over Z.
    pub fn smith_normal_form(mat: &ZMatrix) -> Result<(ZMatrix, ZMatrix, ZMatrix), String> {
        let m = mat.nrows();
        let n = mat.ncols();
        if m > MAX_SIDE || n > MAX_SIDE {
            return Err(format!("matrix {m}x{n} is over the limit of {MAX_SIDE}"));
        }
        if mat.iter().any(|&x| x == i64::MIN) {
            return Err(OVERFLOW.to_string());
        }
        let mut s = mat.clone();
        let mut u: ZMatrix = DMatrix::identity(m, m);
        let mut v: ZMatrix = DMatrix::identity(n, n);

        let min_dim = m.min(n);

        for k in 0..min_dim {
            // Repeatedly reduce until position (k,k) divides everything in the submatrix
            loop {
                // Find the smallest nonzero entry in the submatrix s[k..m, k..n]
                let mut pivot_row = k;
                let mut pivot_col = k;
                let mut pivot_val = 0i64;

                for i in k..m {
                    for j in k..n {
                        let val = s[(i, j)];
                        if val != 0 && (pivot_val == 0 || val.abs() < pivot_val.abs()) {
                            pivot_val = val;
                            pivot_row = i;
                            pivot_col = j;
                        }
                        if pivot_val.abs() == 1 {
                            break;
                        }
                    }
                }

                if pivot_val == 0 {
                    break; // All zeros in submatrix
                }

                // Move pivot to (k,k)
                if pivot_row != k {
                    for j in 0..n {
                        let tmp = s[(k, j)];
                        s[(k, j)] = s[(pivot_row, j)];
                        s[(pivot_row, j)] = tmp;
                    }
                    for j in 0..m {
                        let tmp = u[(k, j)];
                        u[(k, j)] = u[(pivot_row, j)];
                        u[(pivot_row, j)] = tmp;
                    }
                }
                if pivot_col != k {
                    for i in 0..m {
                        let tmp = s[(i, k)];
                        s[(i, k)] = s[(i, pivot_col)];
                        s[(i, pivot_col)] = tmp;
                    }
                    for i in 0..n {
                        let tmp = v[(i, k)];
                        v[(i, k)] = v[(i, pivot_col)];
                        v[(i, pivot_col)] = tmp;
                    }
                }

                // Make pivot positive
                if s[(k, k)] < 0 {
                    for j in 0..n {
                        s[(k, j)] = neg(s[(k, j)])?;
                    }
                    for j in 0..m {
                        u[(k, j)] = neg(u[(k, j)])?;
                    }
                }

                // Try to eliminate all entries in row k and column k
                let mut all_divide = true;

                // Eliminate column k entries below pivot
                for i in (k + 1)..m {
                    if s[(i, k)] != 0 {
                        let d = s[(k, k)];
                        if d == 0 {
                            continue;
                        }
                        let q = s[(i, k)].checked_div(d).ok_or(OVERFLOW)?;
                        for j in 0..n {
                            s[(i, j)] = sub_mul(s[(i, j)], q, s[(k, j)])?;
                        }
                        for j in 0..m {
                            u[(i, j)] = sub_mul(u[(i, j)], q, u[(k, j)])?;
                        }
                        if s[(i, k)] != 0 {
                            all_divide = false;
                        }
                    }
                }

                // Eliminate row k entries right of pivot
                for j in (k + 1)..n {
                    if s[(k, j)] != 0 {
                        let d = s[(k, k)];
                        if d == 0 {
                            continue;
                        }
                        let q = s[(k, j)].checked_div(d).ok_or(OVERFLOW)?;
                        for i in 0..m {
                            s[(i, j)] = sub_mul(s[(i, j)], q, s[(i, k)])?;
                        }
                        for i in 0..n {
                            v[(i, j)] = sub_mul(v[(i, j)], q, v[(i, k)])?;
                        }
                        if s[(k, j)] != 0 {
                            all_divide = false;
                        }
                    }
                }

                if all_divide {
                    // Check that s[(k,k)] divides every entry in the remaining submatrix
                    let d = s[(k, k)];
                    let mut divides_all = true;
                    for i in (k + 1)..m {
                        for j in (k + 1)..n {
                            if s[(i, j)] != 0 && s[(i, j)].wrapping_rem(d) != 0 {
                                // Add row i to row k to bring a non-divisible entry into row k
                                for jj in 0..n {
                                    s[(k, jj)] = sub_mul(s[(k, jj)], -1, s[(i, jj)])?;
                                }
                                for jj in 0..m {
                                    u[(k, jj)] = sub_mul(u[(k, jj)], -1, u[(i, jj)])?;
                                }
                                divides_all = false;
                                break;
                            }
                        }
                        if !divides_all {
                            break;
                        }
                    }
                    if divides_all {
                        break; // Done with this position
                    }
                }
                // Otherwise loop again to reduce further
            }
        }

        // Normalize: make all diagonal entries positive
        for k in 0..min_dim {
            if s[(k, k)] < 0 {
                for j in 0..n {
                    s[(k, j)] = neg(s[(k, j)])?;
                }
                for j in 0..m {
                    u[(k, j)] = neg(u[(k, j)])?;
                }
            }
        }

        Ok((u, s, v))
    }

    /// Get diagonal entries from a possibly non-square matrix.
    fn diagonal_entries(mat: &ZMatrix) -> Vec<Z> {
        let min_dim = mat.nrows().min(mat.ncols());
        (0..min_dim).map(|i| mat[(i, i)]).collect()
    }

    /// Compute dimension of kernel of a matrix over Z.
    pub fn kernel_dimension(mat: &ZMatrix) -> Result<usize, String> {
        Ok(mat.ncols() - Self::image_rank(mat)?)
    }

    pub fn image_rank(mat: &ZMatrix) -> Result<usize, String> {
        Ok(Self::image_rank_and_torsion(mat)?.0)
    }

    fn image_rank_and_torsion(mat: &ZMatrix) -> Result<(usize, Vec<Z>), String> {
        let (_, s, _) = Self::smith_normal_form(mat)?;
        let diag = Self::diagonal_entries(&s);
        let rank = diag.iter().filter(|&&d| d != 0).count();
        let torsion = diag.into_iter().filter(|&d| d > 1).collect();
        Ok((rank, torsion))
    }

    /// The boundary map out of degree `n + 1`, checked against the ranks.
    fn map(&self, n: usize) -> Result<Option<&ZMatrix>, String> {
        let Some(mat) = self.boundary_maps.get(n) else {
            return Ok(None);
        };
        let want = (
            self.ranks.get(n).copied().unwrap_or(0),
            self.ranks.get(n + 1).copied().unwrap_or(0),
        );
        if mat.shape() != want {
            return Err(format!(
                "boundary map {n} is {:?}, the ranks need {want:?}",
                mat.shape()
            ));
        }
        Ok(Some(mat))
    }

    /// Homology group H_n = ker(d_n) / im(d_{n+1}), where
    /// boundary_maps\[k\] is d_{k+1}: C_{k+1} -> C_k and d_0 = 0.
    /// An error if the maps next to degree `n` have the wrong shape, do not
    /// compose to zero, or the computation leaves `i64`.
    pub fn homology(&self, n: usize) -> Result<HomologyGroup, String> {
        let rank_cn = self.ranks.get(n).copied().unwrap_or(0);
        let zero = HomologyGroup {
            dimension: n,
            free_rank: 0,
            torsion: vec![],
        };
        if rank_cn == 0 {
            return Ok(zero);
        }
        if rank_cn > MAX_SIDE {
            return Err(format!("{rank_cn} chains is over the limit of {MAX_SIDE}"));
        }
        let below = if n == 0 { None } else { self.map(n - 1)? };
        let above = self.map(n)?;
        if let (Some(a), Some(b)) = (below, above) {
            if !composes_to_zero(a, b) {
                return Err(format!("boundary of boundary is not zero at degree {n}"));
            }
        }
        let out_rank = match below {
            Some(m) => Self::image_rank(m)?,
            None => 0,
        };
        let (in_rank, torsion) = match above {
            Some(m) => Self::image_rank_and_torsion(m)?,
            None => (0, vec![]),
        };
        Ok(HomologyGroup {
            free_rank: (rank_cn - out_rank - in_rank) as i64,
            torsion,
            ..zero
        })
    }

    pub fn all_homology(&self, max_n: usize) -> Result<Vec<HomologyGroup>, String> {
        if max_n > MAX_SIDE {
            return Err(format!("degree {max_n} is over the limit of {MAX_SIDE}"));
        }
        (0..=max_n).map(|n| self.homology(n)).collect()
    }

    pub fn betti_numbers(&self, max_n: usize) -> Result<Vec<usize>, String> {
        Ok(self.all_homology(max_n)?.iter().map(|h| h.rank()).collect())
    }

    /// Shapes match the ranks and every boundary of a boundary is zero.
    pub fn is_valid(&self) -> bool {
        (0..self.boundary_maps.len()).all(|k| match self.map(k) {
            Ok(Some(b)) => k == 0 || composes_to_zero(&self.boundary_maps[k - 1], b),
            _ => false,
        })
    }
}

/// Largest side of a matrix that will be reduced.
pub const MAX_SIDE: usize = 2000;

const OVERFLOW: &str = "integer overflow in Smith normal form";

fn sub_mul(a: Z, q: Z, b: Z) -> Result<Z, String> {
    q.checked_mul(b)
        .and_then(|p| a.checked_sub(p))
        .ok_or_else(|| OVERFLOW.to_string())
}

fn neg(a: Z) -> Result<Z, String> {
    a.checked_neg().ok_or_else(|| OVERFLOW.to_string())
}

/// `a * b == 0`, without overflow. Shapes must already agree.
fn composes_to_zero(a: &ZMatrix, b: &ZMatrix) -> bool {
    if a.ncols() != b.nrows() {
        return false;
    }
    (0..b.ncols()).all(|j| {
        let terms: Vec<usize> = (0..b.nrows()).filter(|&k| b[(k, j)] != 0).collect();
        (0..a.nrows()).all(|i| {
            terms.iter().try_fold(0i128, |sum, &k| {
                sum.checked_add(a[(i, k)] as i128 * b[(k, j)] as i128)
            }) == Some(0)
        })
    })
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct HomologyGroup {
    pub dimension: usize,
    pub free_rank: i64,
    pub torsion: Vec<Z>,
}

impl HomologyGroup {
    pub fn is_trivial(&self) -> bool {
        self.free_rank == 0 && self.torsion.is_empty()
    }

    pub fn rank(&self) -> usize {
        self.free_rank.max(0) as usize
    }
}

impl fmt::Display for HomologyGroup {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_trivial() {
            write!(f, "H_{} = 0", self.dimension)
        } else {
            write!(f, "H_{} = Z^{}", self.dimension, self.free_rank)?;
            for t in &self.torsion {
                write!(f, " ⊕ Z/{}", t)?;
            }
            Ok(())
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_trivial_complex() {
        let cc = ChainComplex::trivial();
        assert!(cc.homology(0).unwrap().is_trivial());
    }

    #[test]
    fn test_smith_normal_form_identity() {
        let mat: ZMatrix = DMatrix::from_row_slice(2, 2, &[1, 0, 0, 1]);
        let (_, s, _) = ChainComplex::smith_normal_form(&mat).unwrap();
        let d = ChainComplex::diagonal_entries(&s);
        assert_eq!(d, vec![1, 1]);
    }

    #[test]
    fn test_smith_normal_form_diagonal() {
        let mat: ZMatrix = DMatrix::from_row_slice(2, 2, &[2, 0, 0, 3]);
        let (_, s, _) = ChainComplex::smith_normal_form(&mat).unwrap();
        let d = ChainComplex::diagonal_entries(&s);
        assert_eq!(d, vec![1, 6]);
    }

    #[test]
    fn test_kernel_dimension() {
        let mat: ZMatrix = DMatrix::from_row_slice(1, 2, &[1, -1]);
        assert_eq!(ChainComplex::kernel_dimension(&mat).unwrap(), 1);
    }

    #[test]
    fn test_image_rank() {
        let mat: ZMatrix = DMatrix::from_row_slice(1, 2, &[1, -1]);
        assert_eq!(ChainComplex::image_rank(&mat).unwrap(), 1);
    }
}
