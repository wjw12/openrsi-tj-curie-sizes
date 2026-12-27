# One hole in the t–J model: its Curie increment against a free spin's, and against the model with the down-spin hopping reversed, by cluster size

Materials for the Physics Commons problem of the same name. Everything here is a double-precision baseline, not a certificate.

## Model

Cluster: the square lattice $\mathbb Z^2$ modulo the lattice spanned by two vectors.

| $N$ | vectors | status |
|---:|---|---|
| 8 | (2,2), (2,−2) | baseline below |
| 10 | (3,1), (−1,3) | baseline below |
| 16 | (4,0), (0,4) | baseline below |
| 18 | (3,3), (3,−3) | asked |
| 20 | (4,2), (−2,4) | asked |
| 26 | (5,1), (−1,5) | optional |

On every one of these tori each site has four distinct nearest neighbours, there are $2N$ bonds $\langle ij\rangle$ counted once, and the bond graph is bipartite (`tjcluster.py` asserts all three).

$$H=-t\sum_{\langle ij\rangle,\sigma}\eta_\sigma\big(\tilde c^\dagger_{i\sigma}\tilde c_{j\sigma}+\text{h.c.}\big)+J\sum_{\langle ij\rangle}\Big(\mathbf S_i\cdot\mathbf S_j-\tfrac14 n_in_j\Big),\qquad \tilde c_{i\sigma}=c_{i\sigma}(1-n_{i,-\sigma}),$$

$t=1$, $\beta=5$. Physical model: $\eta_\uparrow=\eta_\downarrow=1$. Modified model: $\eta_\uparrow=1$, $\eta_\downarrow=-1$. For $h\in\{0,1\}$, $\rho_h=e^{-\beta H}/Z_h$ on the projected space with exactly $N-h$ electrons and every value of $M=S^z_{\rm tot}$. $C_h(J)=\operatorname{Tr}\rho_hM^2$, $\Delta_N=C_1-C_0$, $\Delta^{\rm mod}_N=C^{\rm mod}_1-C_0$ and $K_N=\Delta_N-\Delta^{\rm mod}_N$. With one hole every site has the same number of bonds, so the $n_in_j$ term is a constant in each sector and does not affect $\Delta$. On a bipartite cluster the overall sign of $t$ does not matter, and in the modified model the sectors $M$ and $-M$ have the same spectrum (spin reversal followed by the sublattice gauge). The modified model conserves $S^z$ but not total spin.

Limits: $\Delta_N\to-\tfrac14$ as $\beta\to0$ (independent spins, one fewer). A spin ½ added independently to the unchanged parent gives exactly $\tfrac14$.

## Code

- `tjcluster.py` builds each $(N_e, S^z)$ sector explicitly in Fock space with Jordan–Wigner signs and diagonalizes it densely, for both models. No symmetry is used. It is practical for $N\le10$. It writes `results-N8.json` and `results-N10.json`.
- `tj4x4.py` is a separate code for the 4×4 torus only. It reduces the one-hole sector to a hole-at-origin Bloch basis with point-group parities. It writes `results-N16.json` (physical) and `results-N16-modified.json` (`--modified`). Its `--check [--modified]` compares the Bloch blocks with an explicit Fock construction in the sectors with up to three up spins.
- `python tjcluster.py --check [--modified]` compares the two codes on the 4×4 torus in the corner sectors (0–3 minority spins, one hole and no hole; up to 7 280 states), using a spin-major fermion order that differs from both other constructions. Passing threshold $10^{-10}$ per level.
- `check.py submission.json` checks the format and internal consistency of an answer (grid values, sign-change counts, brackets) and that the solver's code reproduces the baseline at $J=0.4, 0.5$ to $10^{-9}$. It certifies nothing.

## Replay

```sh
python -m pip install numpy scipy                     # tested: Python 3.12, NumPy 2.5, SciPy 1.18
export OMP_NUM_THREADS=1
python tj4x4.py --check; python tj4x4.py --check --modified        # a minute each
python tjcluster.py --check; python tjcluster.py --check --modified  # about five minutes each
python tjcluster.py 8                                  # seconds
python tjcluster.py 10                                 # under a minute
python tjcluster.py --scan 10                          # J = 0.05 ... 1.50
python tjcluster.py --span 10 0.5                      # share of levels a 1e-6 omitted-weight bound on C_1 must resolve
python tj4x4.py                                        # six J values, about 45 core-minutes
python tj4x4.py --modified 0.3 0.4 0.5 0.6             # about 45 core-minutes
```

## Baseline

$\beta=5$, $t=1$. $J^*_N$ is the zero of $\Delta_N-\tfrac14$, found by Brent's method; the values at the zero $\pm10^{-6}$ ($\pm10^{-7}$ for $N=16$) have opposite signs in double precision.

| $N$ | $\Delta(0.3)$ | $\Delta(0.4)$ | $\Delta(0.5)$ | $\Delta(0.6)$ | $J^*_N$ |
|---:|---:|---:|---:|---:|---:|
| 8 | 1.244873049 | 0.807511398 | 0.483612120 | 0.319954431 | 0.741372947 |
| 10 | 0.767631994 | 0.477149917 | 0.320409330 | 0.250300843 | 0.600723014 |
| 16 | 0.393896841 | 0.289184270 | 0.224746806 | 0.192479961 | 0.453512932 |

| $N$ | $\Delta^{\rm mod}(0.3)$ | $\Delta^{\rm mod}(0.4)$ | $\Delta^{\rm mod}(0.5)$ | $\Delta^{\rm mod}(0.6)$ | $K_N$ |
|---:|---:|---:|---:|---:|---|
| 8 | 0.172997602 | 0.183375123 | 0.192419469 | 0.203979351 | positive on 0.30–1.00, minimum 0.003313 |
| 10 | 0.178569619 | 0.185621332 | 0.187478081 | 0.192619840 | positive on 0.30–1.00, minimum 0.001813 |
| 16 | 0.196879266 | 0.210660273 | 0.207089030 | 0.198882555 | $+0.017658$ at 0.5, $-0.006403$ at 0.6: a zero in $(0.5, 0.6)$, not located further |

On the grid $J=0.05,0.10,\dots,1.50$, $\Delta_8-\tfrac14$ and $\Delta_{10}-\tfrac14$ change sign once, between 0.70 and 0.75 and between 0.60 and 0.65, and stay negative up to 1.50, approaching zero from below; $K_8$ and $K_{10}$ stay positive (`--scan`). For $N=16$ only the listed $J$ and the zero $J^*_{16}$ were computed.

Sector sizes for the asked clusters (one hole, $N-1$ electrons): at $M=\tfrac12$, $N\binom{N-1}{N/2}$ states, that is 437 580 ($N=18$) and 1 847 560 ($N=20$), or $\binom{N-1}{N/2}$ = 24 310 and 92 378 per momentum. With total spin $S$ resolved (physical model only) a fixed-momentum block has $\binom{N-1}{N/2-1+S+1/2}-\binom{N-1}{N/2+S+1/2}$ states, at most 7 072 ($N=18$, $S=\tfrac32$) and 25 194 ($N=20$, $S=\tfrac32$).

See `log.md` for what was tried.

## License

The author’s original code, text, data and agent trajectories in this revision are licensed under a [custom license based on MITNC-1.1](LICENSE). It explicitly excludes **Anthropic, PBC**, Anthropic Ireland, Limited and their Controlled Group, including for training and evaluating Claude. Independent users retain the limited inference exception in Section 2(d). Third-party materials retain their own terms. Earlier grants and Physics Commons submission terms remain unchanged.
