//! Agent network topology analysis using algebraic topology.

use crate::chain_complex::{ChainComplex, HomologyGroup, MAX_SIDE};
use nalgebra::DMatrix;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeSet, HashMap};

/// An agent in the network.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Agent {
    /// Agent identifier.
    pub id: String,
    /// Metadata.
    pub metadata: HashMap<String, String>,
}

/// A connection between agents.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Connection {
    /// Source agent.
    pub from: String,
    /// Target agent.
    pub to: String,
    /// Weight (optional).
    pub weight: f64,
}

/// An agent network topology.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct AgentNetwork {
    /// Agents (vertices).
    pub agents: Vec<Agent>,
    /// Connections (edges).
    pub connections: Vec<Connection>,
    /// Whether connections are bidirectional.
    pub bidirectional: bool,
}

impl Default for AgentNetwork {
    /// Create a new empty network.
    ///
    /// `AgentNetwork::new()` is the canonical constructor; this implementation
    /// exists so that `AgentNetwork::default()` yields the same value.
    fn default() -> Self {
        Self::new()
    }
}

impl AgentNetwork {
    /// Create a new empty network.
    pub fn new() -> Self {
        AgentNetwork {
            agents: Vec::new(),
            connections: Vec::new(),
            bidirectional: true,
        }
    }

    /// Add an agent.
    /// Adding an id twice keeps one agent: every analysis merges equal ids.
    pub fn add_agent(&mut self, id: &str) {
        self.agents.push(Agent {
            id: id.to_string(),
            metadata: HashMap::new(),
        });
    }

    /// Add a connection.
    pub fn connect(&mut self, from: &str, to: &str) {
        self.connections.push(Connection {
            from: from.to_string(),
            to: to.to_string(),
            weight: 1.0,
        });
    }

    /// Build the adjacency matrix.
    /// The distinct ids in the order first added, and their positions.
    fn index(&self) -> (Vec<&str>, HashMap<&str, usize>) {
        let mut ids = Vec::new();
        let mut idx = HashMap::new();
        for a in &self.agents {
            idx.entry(a.id.as_str()).or_insert_with(|| {
                ids.push(a.id.as_str());
                ids.len() - 1
            });
        }
        (ids, idx)
    }

    /// Connections that name an id which is not an agent. They take no part
    /// in components or homology.
    pub fn unknown_endpoints(&self) -> Vec<&Connection> {
        let (_, idx) = self.index();
        self.connections
            .iter()
            .filter(|c| !idx.contains_key(c.from.as_str()) || !idx.contains_key(c.to.as_str()))
            .collect()
    }

    pub fn adjacency_matrix(&self) -> Result<DMatrix<f64>, String> {
        let (ids, idx) = self.index();
        let n = ids.len();
        if n > MAX_SIDE {
            return Err(format!("{n} agents is over the limit of {MAX_SIDE}"));
        }
        let mut mat = DMatrix::zeros(n, n);

        for conn in &self.connections {
            if let (Some(&i), Some(&j)) = (idx.get(conn.from.as_str()), idx.get(conn.to.as_str())) {
                mat[(i, j)] += conn.weight;
                if self.bidirectional {
                    mat[(j, i)] += conn.weight;
                }
            }
        }
        Ok(mat)
    }

    /// Compute connected components.
    /// Components, ignoring the direction of connections.
    pub fn connected_components(&self) -> Vec<Vec<String>> {
        let (ids, idx) = self.index();
        let mut parent: Vec<usize> = (0..ids.len()).collect();

        // Iterative, with path halving.
        fn find(parent: &mut [usize], mut i: usize) -> usize {
            while parent[i] != i {
                parent[i] = parent[parent[i]];
                i = parent[i];
            }
            i
        }

        for conn in &self.connections {
            if let (Some(&i), Some(&j)) = (idx.get(conn.from.as_str()), idx.get(conn.to.as_str())) {
                let ri = find(&mut parent, i);
                let rj = find(&mut parent, j);
                parent[ri] = rj;
            }
        }

        let mut slot = vec![usize::MAX; ids.len()];
        let mut components: Vec<Vec<String>> = Vec::new();
        for (i, id) in ids.iter().enumerate() {
            let root = find(&mut parent, i);
            if slot[root] == usize::MAX {
                slot[root] = components.len();
                components.push(Vec::new());
            }
            components[slot[root]].push(id.to_string());
        }
        components
    }

    pub fn num_components(&self) -> usize {
        self.connected_components().len()
    }

    /// Check if network is fully connected.
    pub fn is_connected_when_complete(&self) -> bool {
        self.num_components() == 1
    }

    /// Compute the homology of the network (viewed as a simplicial complex).
    /// We build a Vietoris-Rips complex with parameter r.
    /// Every clique of the connection graph, by size, up to `max_size`
    /// vertices. Self-connections are ignored.
    fn cliques(&self, max_size: usize) -> Result<Vec<Vec<Vec<usize>>>, String> {
        let (ids, idx) = self.index();
        let too_big = || format!("over {MAX_SIDE} agents or cliques of one size");
        if ids.len() > MAX_SIDE {
            return Err(too_big());
        }
        let mut later: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); ids.len()];
        for conn in &self.connections {
            if let (Some(&i), Some(&j)) = (idx.get(conn.from.as_str()), idx.get(conn.to.as_str())) {
                if i != j {
                    later[i.min(j)].insert(i.max(j));
                }
            }
        }
        let mut levels = vec![(0..ids.len()).map(|i| vec![i]).collect::<Vec<_>>()];
        while levels.len() < max_size {
            let mut next = Vec::new();
            for clique in &levels[levels.len() - 1] {
                for &v in &later[clique[clique.len() - 1]] {
                    if clique.iter().all(|&u| later[u].contains(&v)) {
                        if next.len() == MAX_SIDE {
                            return Err(too_big());
                        }
                        let mut bigger = clique.clone();
                        bigger.push(v);
                        next.push(bigger);
                    }
                }
            }
            if next.is_empty() {
                break;
            }
            levels.push(next);
        }
        Ok(levels)
    }

    /// Homology of the clique complex in degrees 0 to `max_dim`.
    pub fn network_homology(&self, max_dim: usize) -> Result<Vec<HomologyGroup>, String> {
        if max_dim > MAX_SIDE {
            return Err(format!("degree is limited to {MAX_SIDE}"));
        }
        if self.agents.is_empty() {
            return Ok(vec![]);
        }
        // H_max_dim needs the simplices one dimension higher.
        let levels = self.cliques(max_dim + 2)?;
        let ranks: Vec<usize> = levels.iter().map(Vec::len).collect();
        let mut boundary_maps = Vec::new();
        for pair in levels.windows(2) {
            let target: HashMap<&[usize], usize> = pair[0]
                .iter()
                .enumerate()
                .map(|(i, s)| (s.as_slice(), i))
                .collect();
            let mut mat = DMatrix::zeros(pair[0].len(), pair[1].len());
            for (j, simplex) in pair[1].iter().enumerate() {
                for i in 0..simplex.len() {
                    let mut face = simplex.clone();
                    face.remove(i);
                    mat[(target[face.as_slice()], j)] = if i % 2 == 0 { 1 } else { -1 };
                }
            }
            boundary_maps.push(mat);
        }
        ChainComplex::from_ranks_and_maps(ranks, boundary_maps).all_homology(max_dim)
    }

    /// Betti numbers up to degree 3 and the Euler characteristic of the whole
    /// clique complex. An error if the network is over the size limits.
    pub fn analyze(&self) -> Result<NetworkAnalysis, String> {
        let components = self.connected_components();
        let num_components = components.len();
        let homology = self.network_homology(3)?;
        let betti: Vec<usize> = homology.iter().map(|h| h.rank()).collect();
        // Counted from cliques of every size, so higher degrees are included.
        let euler = self
            .cliques(usize::MAX)?
            .iter()
            .enumerate()
            .map(|(d, s)| {
                if d % 2 == 0 {
                    s.len() as i64
                } else {
                    -(s.len() as i64)
                }
            })
            .sum();

        Ok(NetworkAnalysis {
            num_agents: self.index().0.len(),
            num_connections: self.connections.len(),
            num_components,
            betti_numbers: betti.clone(),
            euler_characteristic: euler,
            homology_groups: homology,
            components,
            is_connected: num_components == 1,
            holes_1d: betti.get(1).copied().unwrap_or(0),
            voids_2d: betti.get(2).copied().unwrap_or(0),
            voids_3d: betti.get(3).copied().unwrap_or(0),
        })
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct NetworkAnalysis {
    /// Number of agents.
    pub num_agents: usize,
    /// Number of connections.
    pub num_connections: usize,
    /// Number of connected components.
    pub num_components: usize,
    /// Betti numbers.
    pub betti_numbers: Vec<usize>,
    /// Euler characteristic.
    pub euler_characteristic: i64,
    /// Homology groups.
    pub homology_groups: Vec<HomologyGroup>,
    /// Connected components.
    pub components: Vec<Vec<String>>,
    /// Whether the network is connected.
    pub is_connected: bool,
    /// Number of 1-dimensional holes (loops).
    pub holes_1d: usize,
    /// Number of 2-dimensional voids.
    pub voids_2d: usize,
    /// Number of 3-dimensional voids.
    pub voids_3d: usize,
}

impl std::fmt::Display for NetworkAnalysis {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "Network Analysis:")?;
        writeln!(f, "  Agents: {}", self.num_agents)?;
        writeln!(f, "  Connections: {}", self.num_connections)?;
        writeln!(
            f,
            "  Connected: {}",
            if self.is_connected { "yes" } else { "no" }
        )?;
        writeln!(f, "  Components: {}", self.num_components)?;
        writeln!(f, "  Betti numbers: {:?}", self.betti_numbers)?;
        writeln!(f, "  Euler characteristic: {}", self.euler_characteristic)?;
        writeln!(f, "  1D holes: {}", self.holes_1d)?;
        writeln!(f, "  2D voids: {}", self.voids_2d)?;
        writeln!(f, "  3D voids: {}", self.voids_3d)?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_empty_network() {
        let net = AgentNetwork::new();
        assert_eq!(net.agents.len(), 0);
    }

    #[test]
    fn test_connected_network() {
        let mut net = AgentNetwork::new();
        net.add_agent("A");
        net.add_agent("B");
        net.add_agent("C");
        net.connect("A", "B");
        net.connect("B", "C");
        assert!(net.is_connected_when_complete());
    }

    #[test]
    fn test_disconnected_network() {
        let mut net = AgentNetwork::new();
        net.add_agent("A");
        net.add_agent("B");
        net.add_agent("C");
        net.connect("A", "B");
        // C is disconnected
        assert_eq!(net.num_components(), 2);
    }

    #[test]
    fn test_triangle_network() {
        let mut net = AgentNetwork::new();
        net.add_agent("A");
        net.add_agent("B");
        net.add_agent("C");
        net.connect("A", "B");
        net.connect("B", "C");
        net.connect("A", "C");
        let analysis = net.analyze().unwrap();
        assert!(analysis.is_connected);
        // Triangle fills the hole, so β_1 = 0
        assert_eq!(analysis.holes_1d, 0);
    }

    #[test]
    fn test_square_network_hole() {
        let mut net = AgentNetwork::new();
        net.add_agent("A");
        net.add_agent("B");
        net.add_agent("C");
        net.add_agent("D");
        net.connect("A", "B");
        net.connect("B", "C");
        net.connect("C", "D");
        net.connect("D", "A");
        // Square has a 1D hole (no diagonal)
        let analysis = net.analyze().unwrap();
        assert!(analysis.is_connected);
        assert_eq!(analysis.holes_1d, 1);
    }

    #[test]
    fn test_two_triangles() {
        let mut net = AgentNetwork::new();
        for c in "ABCDEF".chars() {
            net.add_agent(&c.to_string());
        }
        // Two triangles sharing no vertices
        net.connect("A", "B");
        net.connect("B", "C");
        net.connect("A", "C");
        net.connect("D", "E");
        net.connect("E", "F");
        net.connect("D", "F");
        let analysis = net.analyze().unwrap();
        assert_eq!(analysis.num_components, 2);
    }

    #[test]
    fn test_tetrahedron_network() {
        let mut net = AgentNetwork::new();
        net.add_agent("A");
        net.add_agent("B");
        net.add_agent("C");
        net.add_agent("D");
        // Complete graph K4
        net.connect("A", "B");
        net.connect("A", "C");
        net.connect("A", "D");
        net.connect("B", "C");
        net.connect("B", "D");
        net.connect("C", "D");
        let analysis = net.analyze().unwrap();
        assert!(analysis.is_connected);
        // K4 is a tetrahedron = S^2 boundary filled, so β_1 = 0
        assert_eq!(analysis.holes_1d, 0);
    }

    #[test]
    fn test_network_analysis_display() {
        let mut net = AgentNetwork::new();
        net.add_agent("A");
        net.add_agent("B");
        net.connect("A", "B");
        let analysis = net.analyze().unwrap();
        let display = format!("{}", analysis);
        assert!(display.contains("Agents: 2"));
    }

    #[test]
    fn test_adjacency_matrix() {
        let mut net = AgentNetwork::new();
        net.add_agent("A");
        net.add_agent("B");
        net.connect("A", "B");
        let adj = net.adjacency_matrix().unwrap();
        assert_eq!(adj[(0, 1)], 1.0);
        assert_eq!(adj[(1, 0)], 1.0); // bidirectional
    }
}
