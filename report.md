# Quantum-inspired optimization for wavelength assignment

## Abstract

Boev et al. (2023) study wavelength assignment (WA) in optical networks. Routes are known in advance; the optimization chooses wavelengths so that paths sharing a fiber receive different wavelengths while the total number of wavelengths is minimized. The authors reduce WA to graph coloring and then to a quadratic unconstrained binary optimization (QUBO) problem. Their central contribution is an extended QUBO with wavelength-usage variables `w`, allowing the number of used colors to be minimized in one formulation instead of solving a sequence of fixed-color feasibility problems. The paper evaluates this formulation with the classical, quantum-inspired SimCIM algorithm on synthetic graphs.

This project reproduces the graph mapping, proposed QUBO construction, exact small-instance check, and a transparent simulated-annealing proxy. It should be read as a teaching reproduction, not an exact reimplementation of the authors' SimCIM code or benchmark.

## 1. Problem and graph mapping

In WA, each transmission path is already known. A wavelength is assigned to each path. Two paths that share an optical fiber must use different wavelengths. Construct a conflict graph `G = (V, E)`:

- each vertex represents one known path;
- an edge joins two vertices when their paths share a fiber;
- graph colors represent wavelengths.

Thus WA is graph coloring with the objective of minimizing the number of colors. This is a WA problem, not the full routing-and-wavelength-assignment (RWA) problem, because routes are not optimized.

For the five-path example in Figure 1 of the paper, the conflict graph has 5 vertices and 7 edges. Its chromatic number is 3.

## 2. Why exact methods become expensive

The integer-programming formulation uses binary variables `x_vi` for vertex-color assignments and `w_i` for whether color `i` is used. Each vertex receives one color, and adjacent vertices cannot share a color. The number of edge-color inequalities is approximately `N_E * W`, so graph density and the color bound both increase the formulation quickly.

The paper reports that GLPK is stable up to about 30 nodes and then times out on a substantial fraction of instances. Gurobi is faster for smaller graphs. This does not mean classical solvers simply fail; the claim is that exact methods scale less favorably on the tested instances.

## 3. Standard QUBO

For a fixed upper bound `W`, the standard graph-coloring QUBO is

`H(x) = H1(x) + H2(x)`,

where

`H1(x) = sum_v (1 - sum_i x_vi)^2`,

`H2(x) = sum_(u,v) in E sum_i x_ui x_vi`.

`H1` penalizes assigning zero or multiple colors to a vertex. `H2` penalizes equal colors on adjacent vertices. A zero-energy solution answers the decision question: can the graph be colored with at most `W` colors? To find the minimum number of colors, the standard method must repeat this QUBO solve with different `W`, typically using binary search.

## 4. Proposed QUBO contribution

The paper introduces `w_i`, a binary variable indicating whether wavelength `i` is used, and minimizes

`H0(w) = sum_i w_i`.

The proposed Hamiltonian is

`H(w,x) = c0 H0(w) + c1 [H1(x) + H2(x)] + c2 H3(w,x)`,

with

`H3(w,x) = sum_(u,v) in E sum_i (1 - w_i)(x_ui + x_vi)`.

The `H3` term enforces the relationship `w_i >= x_vi`. The encoding has `N_V(W+1)` variables instead of `N_V W`, but it can reduce the number of QUBO instances that must be solved and is more robust to imperfect subproblem solutions.

The key binary identity is

`a + b <= c` iff `ab = 0` and `(1-c)(a+b) = 0`,

for binary `a`, `b`, and `c`. This converts the three-variable inequality into quadratic terms.

The paper proves equivalence between the IP and QUBO optima when

`c1 > 2 N_E W c2 + W c0`, and `c2 > W c0`.

For its experiments, it uses the hand-tuned values `c0 = 1`, `c1 = 10 + p N_V`, and `c2 = 2.5`, where `p` is the graph edge probability.

## 5. QUBO matrix construction

Variables are ordered as

`s = (w_1, ..., w_W, x_11, ..., x_1W, ..., x_NVW)`.

The matrix is assembled as a block matrix:

`Q = [[Q11, Q12], [Q21, Q22]]`,

with the paper's Kronecker expressions

`Q11 = c0 E_W`,

`Q12 = -(c2/2) D kron E_W`,

`Q22 = c1 E_NV kron (I_W - 2 E_W) + c1 A kron E_W`.

Here `A` is the graph adjacency matrix, `D` contains vertex degrees, `E` denotes an identity matrix, and `I` denotes an all-ones matrix. The implementation in `wa_reproduction.py` assembles the same polynomial directly, making the off-diagonal convention explicit.

The matrix omits additive constants because they do not affect the minimizer. Therefore the exact matrix energy differs from the full Hamiltonian by `c1 N_V`.

## 6. SimCIM and reproduction

SimCIM is a classical algorithm that simulates a coherent Ising machine on a CPU or GPU. It is quantum-inspired, not a quantum computer. The QUBO form is hardware-agnostic: it could in principle be mapped to quantum annealing hardware, but this paper's reported results come from SimCIM.

This project includes:

- the five-path conflict graph;
- the proposed QUBO energy and decoding functions;
- exact brute force for the small validation graph;
- a simple simulated-annealing proxy for transparent experiments.

The exact check finds chromatic number 3 and a valid assignment with 18 QUBO variables. The proxy produced valid assignments for the 10-, 20-, and 30-node demo graphs. At 40 nodes, the short 8,000-step run returned an invalid assignment, so that result is not presented as a successful reproduction of the paper.

## 7. Paper experiments and results

The paper uses 900 connected Erdős–Rényi graphs, with 10 to 100 nodes, edge probabilities from 0.1 to 0.9, and 10 graphs for each `(N_V, p)` pair. Each run has a 300-second limit and results are averaged over 90 runs for each graph size. The common hardware uses a Xeon E-2288G CPU, 128 GB RAM, and a GTX1080 GPU; comparisons are performed in CPU mode on a single core.

Selected averages from the paper:

| Nodes | LDF colors | Gurobi colors | SimCIM colors | Gurobi time (s) | SimCIM time (s) |
|---:|---:|---:|---:|---:|---:|
| 10 | 4.46 | 4.34 | 4.34 | 0.002 | 0.19 |
| 30 | 9.03 | 8.02 | 8.02 | 0.12 | 4.95 |
| 60 | 14.83 | 12.28 | 12.44 | 38.89 | 28.51 |
| 90 | 20.10 | 17.21 | 17.02 | 144.23 | 79.87 |
| 100 | 22.01 | 19.64 | 18.54 | 127.33 | 123.13 |

SimCIM is slower at small sizes, becomes faster than Gurobi at 60 to 90 nodes in the reported setup, and gives better average color counts at 90 and 100 nodes. The proposed QUBO also improves on the original QUBO in Table A1: at 100 nodes it reports 18.54 colors and 123.13 seconds versus 20.65 colors and 140.41 seconds.

## 8. Critical assessment

The evidence supports a promising quantum-inspired heuristic, but not a demonstrated quantum advantage. The study is limited by synthetic random graphs, a maximum of 100 nodes, a single-core comparison, default Gurobi settings, hand-tuned penalties, and SimCIM hyperparameters. An upper bound `W` is still required. The reported advantage may depend on solver implementation and hardware choices. The paper does not establish exactly where the advantage comes from, and it does not test real quantum hardware.

The strongest conclusion is therefore narrow: the proposed QUBO embedding is a useful formulation that reduces repeated fixed-color solves, and SimCIM is competitive with the tested classical solvers on some larger synthetic instances.

## 9. Conclusion

WA maps naturally to graph coloring. The paper's important idea is not merely applying an annealing solver; it is embedding wavelength usage directly into the QUBO objective. This trades a small increase in variables for fewer iterations and better behavior under imperfect subproblem solutions. The reproduction confirms the mapping and the exact small-instance energy structure, while also showing why a transparent proxy should not be presented as identical to the paper's SimCIM implementation.

## Reference

Boev, A. S., Usmanov, S. R., Semenov, A. M., et al. (2023). *Quantum-inspired optimization for wavelength assignment*. Frontiers in Physics, 10, 1092065. DOI: 10.3389/fphy.2022.1092065.
