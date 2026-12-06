"""Small reproduction of the wavelength-assignment QUBO from Boev et al.

This module keeps the paper's distinction between WA and RWA: routes are
already known, so only the wavelength/color assignment is optimized.
"""

from __future__ import annotations

import argparse
import itertools
import time
from dataclasses import dataclass

import networkx as nx
import numpy as np


@dataclass(frozen=True)
class QUBOModel:
    matrix: np.ndarray
    colors: int
    vertices: tuple[int, ...]
    c0: float
    c1: float
    c2: float


def five_path_graph() -> nx.Graph:
    """Return the conflict graph corresponding to the paper's five paths."""
    graph = nx.Graph()
    graph.add_nodes_from(range(1, 6))
    graph.add_edges_from(
        [(1, 2), (1, 3), (2, 3), (2, 4), (3, 4), (3, 5), (4, 5)]
    )
    return graph


def make_qubo(
    graph: nx.Graph,
    colors: int,
    *,
    c0: float = 1.0,
    c1: float | None = None,
    c2: float = 2.5,
) -> QUBOModel:
    """Build the proposed block QUBO for Eq. (11) of the paper.

    Variables are ordered as ``w_1..w_W, x_1,1..x_NV,W``. The matrix is
    assembled directly from the polynomial terms, which is less error-prone
    for a teaching reproduction than relying on an implicit convention for
    off-diagonal QUBO coefficients.
    """
    if colors < 1:
        raise ValueError("colors must be positive")
    vertices = tuple(sorted(graph.nodes()))
    position = {vertex: index for index, vertex in enumerate(vertices)}
    vertex_count = len(vertices)
    edge_count = graph.number_of_edges()
    if c1 is None:
        c1 = 10.0 + 0.1 * vertex_count

    size = (vertex_count + 1) * colors
    matrix = np.zeros((size, size), dtype=float)

    def wavelength_index(wavelength: int) -> int:
        return wavelength

    def assignment_index(vertex: int, wavelength: int) -> int:
        return colors + position[vertex] * colors + wavelength

    def add_linear(index: int, coefficient: float) -> None:
        matrix[index, index] += coefficient

    def add_product(left: int, right: int, coefficient: float) -> None:
        if left == right:
            matrix[left, left] += coefficient
        else:
            matrix[left, right] += coefficient / 2.0
            matrix[right, left] += coefficient / 2.0

    # c0 * sum_i w_i.
    for wavelength in range(colors):
        add_linear(wavelength_index(wavelength), c0)

    # c1 * sum_v (1 - sum_i x_vi)^2. Constants are omitted.
    for vertex in vertices:
        assignment_indices = [assignment_index(vertex, wavelength) for wavelength in range(colors)]
        for index in assignment_indices:
            add_linear(index, -c1)
        for left, right in itertools.combinations(assignment_indices, 2):
            add_product(left, right, 2.0 * c1)

    # c1 * sum_(u,v) sum_i x_ui x_vi.
    for left_vertex, right_vertex in graph.edges():
        for wavelength in range(colors):
            add_product(
                assignment_index(left_vertex, wavelength),
                assignment_index(right_vertex, wavelength),
                c1,
            )

    # c2 * sum_(u,v),i (1 - w_i)(x_ui + x_vi).
    for left_vertex, right_vertex in graph.edges():
        for wavelength in range(colors):
            wavelength_var = wavelength_index(wavelength)
            for vertex in (left_vertex, right_vertex):
                assignment_var = assignment_index(vertex, wavelength)
                add_linear(assignment_var, c2)
                add_product(wavelength_var, assignment_var, -c2)

    return QUBOModel(matrix, colors, vertices, c0, c1, c2)


def energy(model: QUBOModel, state: np.ndarray) -> float:
    return float(state @ model.matrix @ state)


def decode(model: QUBOModel, state: np.ndarray) -> dict[int, int]:
    assignment = {}
    for vertex_index, vertex in enumerate(model.vertices):
        row = state[model.colors + vertex_index * model.colors : model.colors + (vertex_index + 1) * model.colors]
        assignment[vertex] = int(np.argmax(row)) + 1
    return assignment


def valid_coloring(graph: nx.Graph, assignment: dict[int, int]) -> bool:
    return (
        len(assignment) == graph.number_of_nodes()
        and all(left_color != right_color for left, right in graph.edges() for left_color, right_color in [(assignment[left], assignment[right])])
    )


def brute_force(model: QUBOModel) -> tuple[float, np.ndarray]:
    """Find the exact QUBO minimum; intended only for small teaching cases."""
    best_energy = float("inf")
    best_state = None
    for bits in itertools.product((0, 1), repeat=model.matrix.shape[0]):
        state = np.asarray(bits, dtype=float)
        candidate = energy(model, state)
        if candidate < best_energy:
            best_energy, best_state = candidate, state
    assert best_state is not None
    return best_energy, best_state


def simulated_annealing(model: QUBOModel, *, steps: int = 20_000, seed: int = 7) -> np.ndarray:
    """Simple classical annealer used only as a transparent SimCIM proxy."""
    rng = np.random.default_rng(seed)
    state = rng.integers(0, 2, size=model.matrix.shape[0]).astype(float)
    current = energy(model, state)
    best_state, best_energy = state.copy(), current
    for step in range(steps):
        index = int(rng.integers(0, len(state)))
        proposal = state.copy()
        proposal[index] = 1.0 - proposal[index]
        candidate = energy(model, proposal)
        temperature = max(0.01, 4.0 * (1.0 - step / steps))
        if candidate < current or rng.random() < np.exp((current - candidate) / temperature):
            state, current = proposal, candidate
            if current < best_energy:
                best_state, best_energy = state.copy(), current
    return best_state


def minimum_colors(graph: nx.Graph) -> int:
    for colors in range(1, graph.number_of_nodes() + 1):
        for assignment in itertools.product(range(colors), repeat=graph.number_of_nodes()):
            labels = dict(zip(sorted(graph.nodes()), assignment))
            if all(labels[left] != labels[right] for left, right in graph.edges()):
                return colors
    raise RuntimeError("graph coloring search failed")


def run_demo() -> None:
    graph = five_path_graph()
    chromatic = minimum_colors(graph)
    # Three colors are enough for this graph and keep brute force tractable.
    model = make_qubo(graph, chromatic)
    exact_energy, exact_state = brute_force(model)
    decoded = decode(model, exact_state)
    assert valid_coloring(graph, decoded)
    # The Q matrix omits the constant c1 * N_V from H1, so its minimum is offset.
    assert exact_energy == model.c0 * chromatic - model.c1 * graph.number_of_nodes()
    print(f"five-path graph: {graph.number_of_nodes()} vertices, {graph.number_of_edges()} edges")
    print(f"exact chromatic number: {chromatic}")
    print(f"QUBO variables: {model.matrix.shape[0]}, exact minimum energy: {exact_energy:.1f}")
    print(f"decoded assignment: {decoded}")

    for size in (10, 20, 30, 40):
        graph = nx.gnp_random_graph(size, 0.25, seed=size)
        model = make_qubo(graph, size)
        started = time.perf_counter()
        state = simulated_annealing(model, steps=8_000, seed=size)
        elapsed = time.perf_counter() - started
        assignment = decode(model, state)
        print(f"n={size:2d} variables={len(state):4d} valid={valid_coloring(graph, assignment)} time={elapsed:.2f}s")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    run_demo()