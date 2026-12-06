# Wavelength Assignment via Extended QUBO

Python reproduction of **Boev et al. (2023)**, *"Quantum-inspired optimization for wavelength assignment"* (*Frontiers in Physics*, 10, 1092065), reducing optical-network wavelength assignment to graph coloring and solving the resulting extended QUBO formulation with exact brute-force verification and classical simulated annealing.

*IIT Jodhpur — M.Tech Quantum Technology (`QCL7350` Quantum-Inspired Optimization Mini-Project)*

---

## Formulation

Given a conflict graph $G = (V, E)$ and $W$ candidate wavelengths, the extended QUBO uses $N_V(W + 1)$ binary variables ($W$ wavelength-usage bits $w_i$ plus $N_V W$ node-color assignment bits $x_{vi}$):

$$
H(w, x) = c_0 H_0(w) + c_1 \bigl[H_1(x) + H_2(x)\bigr] + c_2 H_3(w, x)
$$

- $H_0(w)$ minimizes total active wavelengths.
- $H_1(x)$ enforces single-wavelength assignment per lightpath vertex.
- $H_2(x)$ penalizes adjacent vertices sharing the same wavelength.
- $H_3(w, x)$ couples node assignments to active wavelength flags via $(1 - w_i)(x_{ui} + x_{vi})$.

---

## Repository Contents

- `wa_reproduction.py` — Typed Python implementation (`make_qubo`, `energy`, `decode`, `valid_coloring`, `brute_force`, `simulated_annealing`, `minimum_colors`, and `run_demo`).
- `report.md` — Technical report detailing the paper reduction, verification, and scaling limits.
- `requirements.txt` — Core dependencies (`networkx`, `numpy`).

---

## Verified Benchmark Output (`python3 wa_reproduction.py`)

- **5-path benchmark (5 vertices, 7 edges, 18 QUBO variables):** matches exact chromatic number $\chi = 3$ and exact minimum energy `-49.5` against brute-force enumeration (`{1: 3, 2: 2, 3: 1, 4: 3, 5: 2}`).
- **Simulated annealing scaling (Erdős–Rényi graphs):** recovers valid solutions on $n = 10$ ($110$ variables), $n = 20$ ($420$ variables), and $n = 30$ ($930$ variables), and documents failure on $n = 40$ ($1640$ variables) under an 8,000-step single-start schedule.

---

## Run

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python3 wa_reproduction.py
```

See [report.md](report.md) for the full analysis.
