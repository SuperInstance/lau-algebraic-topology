//! Homotopy groups π_n for n=1,2,3.

use serde::{Deserialize, Serialize};

/// A homotopy group result.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct HomotopyGroup {
    /// Space name.
    pub space: String,
    /// Dimension n.
    pub dimension: usize,
    /// Whether the group is abelian (always true for n >= 2).
    /// `None` when this table does not know.
    pub is_abelian: Option<bool>,
    /// Description of the group.
    pub description: String,
}

/// Compute π_1(S^1) = Z.
fn group(
    space: &str,
    dimension: usize,
    is_abelian: Option<bool>,
    description: &str,
) -> HomotopyGroup {
    HomotopyGroup {
        space: space.into(),
        dimension,
        is_abelian,
        description: description.into(),
    }
}

const YES: Option<bool> = Some(true);

pub fn pi1_s1() -> HomotopyGroup {
    group("S^1", 1, YES, "Z (free group on 1 generator)")
}

pub fn pin_s1(n: usize) -> HomotopyGroup {
    match n {
        1 => pi1_s1(),
        _ => group("S^1", n, YES, "0 (trivial)"),
    }
}

/// pi_n(S^n).
pub fn pin_sn(n: usize) -> HomotopyGroup {
    match n {
        0 => group("S^0", 0, None, "two path components (pi_0 is a set)"),
        _ => group(&format!("S^{n}"), n, YES, "Z"),
    }
}

/// pi_k(S^n) from a small table. `is_abelian` is `None` and the description
/// starts with "Unknown" outside it.
pub fn pik_sn(k: usize, n: usize) -> HomotopyGroup {
    if k == n {
        return pin_sn(n);
    }
    let space = format!("S^{n}");
    match (k, n) {
        (0, 0) => pin_sn(0),
        (0, _) => group(&space, 0, None, "one path component"),
        _ if k < n || n == 0 || n == 1 => group(&space, k, YES, "0 (trivial)"),
        (3, 2) => group(&space, k, YES, "Z"),
        (4, 2) | (4, 3) => group(&space, k, YES, "Z/2"),
        _ => group(&space, k, None, "Unknown (not in this table)"),
    }
}

pub fn pi1_space(space: &str) -> HomotopyGroup {
    match space {
        "S^1" => pi1_s1(),
        // "S^n" means n of at least 2 here.
        "S^n" | "S^2" | "S^3" => group(space, 1, YES, "0 (simply connected)"),
        "T^2" | "torus" => group("T^2", 1, YES, "Z × Z (free abelian on 2 generators)"),
        "RP^2" | "RP²" => group("RP²", 1, YES, "Z/2"),
        "Klein" | "Klein bottle" => {
            group("Klein bottle", 1, Some(false), "Z ⋊ Z (semidirect product)")
        }
        "pt" | "point" => group("pt", 1, YES, "0 (trivial)"),
        _ => group(space, 1, None, "Unknown (not in this table)"),
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct FundamentalGroup {
    /// Number of generators (from 1-cells).
    pub num_generators: usize,
    /// Relations from 2-cells.
    pub relations: Vec<String>,
    /// Whether the group is abelian.
    pub is_abelian: bool,
    /// Description.
    pub description: String,
}

impl FundamentalGroup {
    /// Compute π_1 of S^1: one generator, no relations.
    pub fn of_s1() -> Self {
        FundamentalGroup {
            num_generators: 1,
            relations: vec![],
            is_abelian: true,
            description: "Z (free cyclic)".into(),
        }
    }

    /// Compute π_1 of a wedge of k circles: k generators, no relations.
    pub fn of_wedge_circles(k: usize) -> Self {
        FundamentalGroup {
            num_generators: k,
            relations: vec![],
            is_abelian: k <= 1,
            description: format!("Free group F_{}", k),
        }
    }

    /// Compute π_1 of T^2: two generators, one relation aba^{-1}b^{-1}.
    pub fn of_torus() -> Self {
        FundamentalGroup {
            num_generators: 2,
            relations: vec!["aba^{-1}b^{-1}".into()],
            is_abelian: true,
            description: "Z × Z".into(),
        }
    }

    /// Compute π_1 of RP²: one generator, one relation a².
    pub fn of_rp2() -> Self {
        FundamentalGroup {
            num_generators: 1,
            relations: vec!["a^2".into()],
            is_abelian: true,
            description: "Z/2".into(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_pi1_s1() {
        let g = pi1_s1();
        assert_eq!(g.description, "Z (free group on 1 generator)");
    }

    #[test]
    fn test_pin_s1_trivial() {
        let g = pin_s1(2);
        assert_eq!(g.description, "0 (trivial)");
    }

    #[test]
    fn test_pi1_sn() {
        let g = pi1_space("S^2");
        assert!(g.description.contains("0"));
    }

    #[test]
    fn test_pi1_torus() {
        let g = pi1_space("T^2");
        assert!(g.description.contains("Z × Z"));
    }

    #[test]
    fn test_pi1_rp2() {
        let g = pi1_space("RP^2");
        assert!(g.description.contains("Z/2"));
    }

    #[test]
    fn test_fundamental_group_s1() {
        let fg = FundamentalGroup::of_s1();
        assert_eq!(fg.num_generators, 1);
        assert!(fg.relations.is_empty());
    }

    #[test]
    fn test_fundamental_group_torus() {
        let fg = FundamentalGroup::of_torus();
        assert_eq!(fg.num_generators, 2);
        assert!(fg.is_abelian);
    }

    #[test]
    fn test_fundamental_group_rp2() {
        let fg = FundamentalGroup::of_rp2();
        assert_eq!(fg.num_generators, 1);
        assert!(fg.is_abelian);
    }

    #[test]
    fn test_pik_sn_identity() {
        let g = pik_sn(2, 2);
        assert_eq!(g.description, "Z");
    }

    #[test]
    fn test_pik_sn_below() {
        let g = pik_sn(1, 2);
        assert!(g.description.contains("0"));
    }

    #[test]
    fn test_pi1_klein() {
        let g = pi1_space("Klein bottle");
        assert!(g.description.contains("Z"));
    }
}
