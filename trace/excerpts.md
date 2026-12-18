# Drafting excerpts (redacted)

Reviewed excerpts of the agent run that drafted this problem (Pi coding agent, Claude Opus 5.5), 2026-12-18, times in US Eastern. Local paths and scheduler output are removed. Commands are run from the materials folder with `OMP_NUM_THREADS=1`.

**10:55 · Question.** We had a 4×4 zero of $\Delta-\tfrac14$ at $J\approx0.4535$ from a Bloch-basis code (`tj4x4.py`). We wanted to know whether it depends on cluster size, and we checked the literature first. Veberič, Prelovšek and Evertz (PRB 62, 6745), text below Fig. 6 (arXiv version, p. 6): "at the lowest reachable temperature T ∼ J/2 each hole effectively adds just one spin, i.e. ∆⟨Sz²⟩ ∼ 1/4", at J = 0.4t, with FTLM on N = 20 and QMC on 6×6. No crossing exchange is given. A search of the Physics Commons catalogue and issues for t–J, Curie and one-hole topics found nothing on this quantity.

**11:05 · Generic code.** We wrote `tjcluster.py`, an explicit Fock-space construction with no symmetry reduction, for the tilted tori.

```
$ python tjcluster.py --scan 8          (excerpt)
N=8 J=0.70 Delta-1/4=+0.009874744
N=8 J=0.75 Delta-1/4=-0.001424248
N=8 J=1.50 Delta-1/4=-0.000836615
$ python tjcluster.py --scan 10         (excerpt)
N=10 J=0.60 Delta-1/4=+0.000300843
N=10 J=0.65 Delta-1/4=-0.015701848
N=10 J=1.50 Delta-1/4=-0.003241506
```

At 8 sites the crossing is near 0.74 and at 10 sites near 0.60. Both curves change sign once on the grid and then approach zero from below.

**11:10 · Baselines.**

```
$ python tjcluster.py 8 0.3 0.4 0.5 0.6
N=8 J*=0.7413729470  Delta-1/4 at J*-1e-6, J*+1e-6: +1.759e-07 -1.759e-07
$ python tjcluster.py 10 0.3 0.4 0.5 0.6
N=10 J*=0.6007230138  Delta-1/4 at J*-1e-6, J*+1e-6: +4.145e-07 -4.145e-07
```

**11:10–11:55 · Cross-check and 4×4 spectra** (one core each).

```
$ python tjcluster.py --check
one hole, 3 down spins: dim 7280, max level difference 5.1e-14
no hole, 3 down spins: dim 560, max level difference 1.5e-14
PASS 9.5e-14
$ python tj4x4.py
J=0.3: Delta-1/4=+1.438968e-01 ...
J=0.45351283195085385: Delta-1/4=+6.273930e-08 ...
J=0.45351303195085385: Delta-1/4=-6.273928e-08 ...
J=0.6: Delta-1/4=-5.752004e-02 ...
seconds 2667
```

The values at 0.4 and 0.5 agree digit for digit with an earlier run of the same code.

**Decision.** The zero falls from 0.74 to 0.45 between 8 and 16 sites. The next square-lattice tori, 18 and 20 sites, need symmetry-reduced full diagonalization of sectors with 0.4–1.8 million states. We have not done this, so we pose it with a tolerance that a second code can confirm.

## Second drafting run (same day, 12:00–13:30)

**12:05 · Check of the first draft.** The issue's table matches `results-N*.json` digit for digit. The first review had been interrupted, so no reviewer verdict existed.

**12:10 · Question.** A Monte Carlo comparison of the physical model with the model whose down-spin hopping is reversed needs exact small-cluster references for the contrast $K=\Delta-\Delta^{\rm mod}$ too. Both codes got a switch for the down-spin hopping sign.

```
$ python tj4x4.py --check --modified
u=3: dim 7280, max level difference 7.99e-14
PASS 7.993605777301127e-14
$ python tjcluster.py --check --modified
PASS 7.2e-14
```

**12:20 · 8 and 10 sites.**

```
$ python tjcluster.py --scan 8          (excerpt)
N=8 J=0.50 Delta-1/4=+0.233612 Delta_mod-1/4=-0.057581 K=+0.291193
N=8 J=1.00 Delta-1/4=-0.007128 Delta_mod-1/4=-0.010442 K=+0.003313
$ python tjcluster.py --scan 10         (excerpt)
N=10 J=0.60 Delta-1/4=+0.000301 Delta_mod-1/4=-0.057380 K=+0.057681
N=10 J=1.00 Delta-1/4=-0.019247 Delta_mod-1/4=-0.021059 K=+0.001813
```

$K$ stays positive on both clusters.

**12:25–13:00 · 4×4, modified model** (two processes, one core each).

```
$ python tj4x4.py --modified 0.3 0.4
J=0.3: Delta-1/4=-5.312073e-02 ...
J=0.4: Delta-1/4=-3.933973e-02 ...
$ python tj4x4.py --modified 0.5 0.6
J=0.5: Delta-1/4=-4.291097e-02 ...
J=0.6: Delta-1/4=-5.111745e-02 ...
```

With the physical values this gives $K_{16}=+0.0177$ at 0.5 and $-0.0064$ at 0.6: a zero that 8 and 10 sites do not have.

**Decision.** Add the modified model to the question, for 18 sites only, because it conserves only $S^z$ and its 20-site blocks are about four times larger than the physical model's spin-resolved ones.

**13:20 · Independent review** (fresh Claude Opus 5.5 session, given only the issue and these materials): PASS. It reproduced the 8-site file byte for byte, matched 8- and 10-site values of both models with its own full-Fock-space code to 12 digits, and checked the sources. Its fixes, all applied: ask for the whole grid of values with errors so that the sign-change counts are checkable; carry an omitted-weight bound into $C_h$ with the factor $M^2$; say "no sign change on the grid" instead of "does not exist"; locate the quoted passage of Veberič et al. by figure rather than by page.
