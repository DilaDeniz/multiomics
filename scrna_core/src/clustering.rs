//! Leiden community detection (Traag, Waltman & van Eck 2019, Scientific
//! Reports 9:5233) maximising modularity with a resolution parameter.

use std::collections::VecDeque;

use crate::graph::KnnGraph;

/// Undirected weighted graph. A self-loop's weight counts towards the degree.
struct Network {
    adj: Vec<Vec<(usize, f64)>>,
    degree: Vec<f64>,
    /// Sum of all degrees, i.e. twice the total edge weight.
    total: f64,
}

/// Assign cells to communities using the Leiden algorithm.
///
/// Returns one label per cell; label 0 is the largest community. A higher
/// `resolution` gives more communities. The result is deterministic.
pub fn leiden_cluster(graph: &KnnGraph, resolution: f64) -> Vec<u32> {
    let n = graph.n_cells;
    let mut net = Network::from_knn(graph);
    if n == 0 || net.total == 0.0 {
        return (0..n as u32).collect();
    }

    let mut node_of: Vec<usize> = (0..n).collect();
    let mut part: Vec<usize> = (0..n).collect();
    let mut rng = 0x9e37_79b9_7f4a_7c15u64;
    loop {
        move_nodes(&net, &mut part, resolution, &mut rng);
        let refined = refine(&net, &part, resolution, &mut rng);
        let (refined, k) = compact(&refined);
        if k == net.degree.len() {
            break; // nothing left to merge
        }
        // Aggregate on the refined partition, but start from the coarse one.
        let mut next_part = vec![0; k];
        for (v, &r) in refined.iter().enumerate() {
            next_part[r] = part[v];
        }
        net = net.aggregate(&refined, k);
        part = compact(&next_part).0;
        node_of.iter_mut().for_each(|v| *v = refined[*v]);
    }

    let labels: Vec<usize> = node_of.iter().map(|&v| part[v]).collect();
    by_size(&labels)
}

impl Network {
    /// Edges found from both ends (mutual neighbours) weigh twice as much.
    fn from_knn(graph: &KnnGraph) -> Self {
        let mut adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); graph.n_cells];
        for (i, nbrs) in graph.neighbors.iter().enumerate() {
            for &j in nbrs {
                adj[i].push((j as usize, 1.0));
                adj[j as usize].push((i, 1.0));
            }
        }
        Self::new(adj)
    }

    fn new(mut adj: Vec<Vec<(usize, f64)>>) -> Self {
        for nbrs in &mut adj {
            nbrs.sort_unstable_by_key(|e| e.0);
            nbrs.dedup_by(|a, b| {
                let same = a.0 == b.0;
                if same {
                    b.1 += a.1;
                }
                same
            });
        }
        let degree: Vec<f64> = adj.iter().map(|e| e.iter().map(|x| x.1).sum()).collect();
        let total = degree.iter().sum();
        Self { adj, degree, total }
    }

    fn aggregate(&self, community: &[usize], k: usize) -> Self {
        let mut adj = vec![Vec::new(); k];
        for (v, nbrs) in self.adj.iter().enumerate() {
            adj[community[v]].extend(nbrs.iter().map(|&(u, w)| (community[u], w)));
        }
        Self::new(adj)
    }
}

/// Edge weight from one node to each community, reused between nodes.
struct Links {
    weight: Vec<f64>,
    touched: Vec<usize>,
}

impl Links {
    fn new(n: usize) -> Self {
        Self { weight: vec![0.0; n], touched: Vec::new() }
    }

    fn collect(&mut self, edges: impl Iterator<Item = (usize, f64)>) {
        for c in self.touched.drain(..) {
            self.weight[c] = 0.0;
        }
        for (c, w) in edges {
            if self.weight[c] == 0.0 {
                self.touched.push(c);
            }
            self.weight[c] += w;
        }
    }
}

/// Fast local moving: revisit a node only when a neighbour has moved.
fn move_nodes(net: &Network, part: &mut [usize], resolution: f64, rng: &mut u64) {
    let n = part.len();
    let mut size = vec![0.0; n];
    for (v, &c) in part.iter().enumerate() {
        size[c] += net.degree[v];
    }
    let mut queue: VecDeque<usize> = shuffled(n, rng).into();
    let mut queued = vec![true; n];
    let mut links = Links::new(n);

    while let Some(v) = queue.pop_front() {
        queued[v] = false;
        let from = part[v];
        let k = net.degree[v];
        size[from] -= k;
        links.collect(net.adj[v].iter().filter(|e| e.0 != v).map(|&(u, w)| (part[u], w)));

        let gain = |c: usize| links.weight[c] - resolution * k * size[c] / net.total;
        let (mut best, mut best_gain) = (from, gain(from));
        for &c in &links.touched {
            let g = gain(c);
            if g > best_gain + 1e-10 {
                (best, best_gain) = (c, g);
            }
        }
        size[best] += k;
        if best != from {
            part[v] = best;
            for &(u, _) in &net.adj[v] {
                if part[u] != best && !queued[u] {
                    queued[u] = true;
                    queue.push_back(u);
                }
            }
        }
    }
}

/// Split every community into well-connected parts, merging from singletons.
fn refine(net: &Network, part: &[usize], resolution: f64, rng: &mut u64) -> Vec<usize> {
    let n = part.len();
    let mut community = vec![0.0; n];
    for (v, &c) in part.iter().enumerate() {
        community[c] += net.degree[v];
    }
    let mut refined: Vec<usize> = (0..n).collect();
    let mut size = net.degree.clone();
    let mut single = vec![true; n];
    // Edge weight from each refined part to the rest of its community.
    let mut external: Vec<f64> = (0..n)
        .map(|v| net.adj[v].iter().filter(|e| e.0 != v && part[e.0] == part[v]).map(|e| e.1).sum())
        .collect();
    let connected =
        |cut: f64, size: f64, whole: f64| cut >= resolution * size * (whole - size) / net.total - 1e-10;

    let mut links = Links::new(n);
    for v in shuffled(n, rng) {
        let whole = community[part[v]];
        if !single[v] || !connected(external[v], net.degree[v], whole) {
            continue;
        }
        links.collect(
            net.adj[v]
                .iter()
                .filter(|e| e.0 != v && part[e.0] == part[v])
                .map(|&(u, w)| (refined[u], w)),
        );
        let (mut best, mut best_gain) = (v, 0.0);
        for &c in &links.touched {
            let gain = links.weight[c] - resolution * net.degree[v] * size[c] / net.total;
            if gain > best_gain + 1e-10 && connected(external[c], size[c], whole) {
                (best, best_gain) = (c, gain);
            }
        }
        if best != v {
            external[best] += external[v] - 2.0 * links.weight[best];
            size[best] += net.degree[v];
            size[v] = 0.0;
            refined[v] = best;
            single[best] = false;
        }
    }
    refined
}

fn shuffled(n: usize, rng: &mut u64) -> Vec<usize> {
    let mut order: Vec<usize> = (0..n).collect();
    for i in (1..n).rev() {
        *rng ^= *rng << 13;
        *rng ^= *rng >> 7;
        *rng ^= *rng << 17;
        order.swap(i, (*rng % (i as u64 + 1)) as usize);
    }
    order
}

/// Renumber labels contiguously in order of appearance.
fn compact(labels: &[usize]) -> (Vec<usize>, usize) {
    let mut id = vec![usize::MAX; labels.iter().max().map_or(0, |m| m + 1)];
    let mut next = 0;
    let out = labels
        .iter()
        .map(|&l| {
            if id[l] == usize::MAX {
                id[l] = next;
                next += 1;
            }
            id[l]
        })
        .collect();
    (out, next)
}

fn by_size(labels: &[usize]) -> Vec<u32> {
    let (labels, k) = compact(labels);
    let mut count = vec![0usize; k];
    labels.iter().for_each(|&l| count[l] += 1);
    let mut order: Vec<usize> = (0..k).collect();
    order.sort_by_key(|&c| (std::cmp::Reverse(count[c]), c));
    let mut rank = vec![0u32; k];
    order.iter().enumerate().for_each(|(r, &c)| rank[c] = r as u32);
    labels.iter().map(|&l| rank[l]).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn graph(n: usize, edges: &[(usize, usize)]) -> KnnGraph {
        let mut neighbors = vec![Vec::new(); n];
        for &(a, b) in edges {
            neighbors[a].push(b as u32);
        }
        KnnGraph { n_cells: n, k: 0, neighbors }
    }

    fn modularity(net: &Network, labels: &[u32]) -> f64 {
        let k = *labels.iter().max().unwrap() as usize + 1;
        let (mut inside, mut size) = (0.0, vec![0.0; k]);
        for (v, nbrs) in net.adj.iter().enumerate() {
            size[labels[v] as usize] += net.degree[v];
            inside += nbrs.iter().filter(|e| labels[e.0] == labels[v]).map(|e| e.1).sum::<f64>();
        }
        inside / net.total - size.iter().map(|s| (s / net.total).powi(2)).sum::<f64>()
    }

    #[test]
    fn ring_of_cliques_is_split_into_the_cliques() {
        let mut edges = Vec::new();
        for c in 0..6 {
            for i in 0..5 {
                for j in 0..i {
                    edges.push((c * 5 + i, c * 5 + j));
                }
            }
            edges.push((c * 5, (c * 5 + 6) % 30));
        }
        let labels = leiden_cluster(&graph(30, &edges), 1.0);
        for c in 0..6 {
            assert!(labels[c * 5..c * 5 + 5].iter().all(|l| *l == labels[c * 5]));
        }
        assert_eq!(*labels.iter().max().unwrap(), 5);
    }

    /// Zachary's karate club: the best known modularity is 0.4198.
    #[test]
    fn karate_club_reaches_the_known_optimum() {
        let adj: [&[usize]; 34] = [
            &[1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12, 13, 17, 19, 21, 31],
            &[2, 3, 7, 13, 17, 19, 21, 30],
            &[3, 7, 8, 9, 13, 27, 28, 32],
            &[7, 12, 13],
            &[6, 10],
            &[6, 10, 16],
            &[16],
            &[],
            &[30, 32, 33],
            &[33],
            &[],
            &[],
            &[],
            &[33],
            &[32, 33],
            &[32, 33],
            &[],
            &[],
            &[32, 33],
            &[33],
            &[32, 33],
            &[],
            &[32, 33],
            &[25, 27, 29, 32, 33],
            &[25, 27, 31],
            &[31],
            &[29, 33],
            &[33],
            &[31, 33],
            &[32, 33],
            &[32, 33],
            &[32, 33],
            &[33],
            &[],
        ];
        let edges: Vec<(usize, usize)> =
            adj.iter().enumerate().flat_map(|(a, n)| n.iter().map(move |&b| (a, b))).collect();
        assert_eq!(edges.len(), 78);
        let g = graph(34, &edges);
        let labels = leiden_cluster(&g, 1.0);
        let q = modularity(&Network::from_knn(&g), &labels);
        assert!(q > 0.415, "modularity {q}, labels {labels:?}");
        assert_eq!(labels, leiden_cluster(&g, 1.0));
    }

    #[test]
    fn unconnected_cells_stay_apart() {
        assert_eq!(leiden_cluster(&graph(3, &[]), 1.0), [0, 1, 2]);
        assert!(leiden_cluster(&graph(0, &[]), 1.0).is_empty());
    }
}
