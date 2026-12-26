//! # lau-algebraic-topology
//!
//! Fundamental algebraic topology: simplicial/singular homology, cohomology,
//! Mayer-Vietoris sequence, Poincaré duality, homotopy groups, CW complexes,
//! and agent network topology analysis.

pub mod chain_complex;
pub mod cohomology;
pub mod cw_complex;
pub mod euler;
pub mod homotopy;
pub mod mayer_vietoris;
pub mod network;
pub mod poincare;
pub mod simplicial;
pub mod singular;

pub use chain_complex::*;
pub use cohomology::*;
pub use cw_complex::*;
pub use euler::*;
pub use homotopy::*;
pub use mayer_vietoris::*;
pub use network::*;
pub use poincare::*;
pub use simplicial::*;
pub use singular::*;

/// Compiles and runs the examples in the README.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;
