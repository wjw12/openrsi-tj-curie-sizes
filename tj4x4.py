"""Thermal magnetization laws of the periodic 4x4 t-J model with zero and one hole.

Floating-point baseline (not a certificate). Full spectra by exact diagonalization:
  parent (16 electrons): Heisenberg model, dense per S_z sector, once at J = 1 (spectrum is linear in J);
  one hole (15 electrons): hole-at-origin Bloch basis per momentum k and S_z, one k per C4v orbit.
Usage: python tj4x4.py [J ...]      (default: the six J values quoted in README.md)
       python tj4x4.py --modified [J ...]   the same with the down-spin hopping reversed (t_dn = -t)
       python tj4x4.py --check [--modified] (Fock-space cross-check of the one-hole blocks, small S_z sectors)
Writes results-N16.json, or results-N16-modified.json (one record per J). Units t = 1, beta = 5.
"""
import itertools, json, math, sys, time
from math import comb
from pathlib import Path
import numpy as np
from scipy.linalg import eigvalsh

L, N, BETA = 4, 16, 5.0
SDN = 1.0          # sign of the down-spin hopping relative to the up-spin hopping (-1: modified model)
HERE = Path(__file__).resolve().parent
site = lambda x, y: (x % L) + L * (y % L)
xy = [(s % L, s // L) for s in range(N)]
BONDS = sorted({tuple(sorted((s, site(x + dx, y + dy)))) for s, (x, y) in enumerate(xy) for dx, dy in ((1, 0), (0, 1))})
assert len(BONDS) == 32
NEIGH = [sorted({b[1] if b[0] == s else b[0] for b in BONDS if s in b}) for s in range(N)]

def permute(cfg, perm):
    """Spin bit-string with site s moved to perm[s]."""
    out = 0
    for s in range(N):
        if cfg >> s & 1:
            out |= 1 << perm[s]
    return out

MIRROR_X = [site(-x, y) for x, y in xy]          # x -> -x, fixes site 0
MIRROR_Y = [site(x, -y) for x, y in xy]          # y -> -y
MIRROR_D = [site(y, x) for x, y in xy]           # x <-> y

def split(H, cfgs, perms):
    """Eigenvalues of H, which commutes with the commuting involutive site permutations `perms`
    acting on basis configurations `cfgs`; block-diagonalized by their joint parities."""
    idx = {c: i for i, c in enumerate(cfgs)}
    images = [np.array([idx[permute(c, P)] for c in cfgs]) for P in perms]
    n = len(cfgs); out = []
    for signs in itertools.product((1, -1), repeat=len(perms)):
        # projector onto this parity: average of group elements with characters
        cols = {}
        for i in range(n):
            orbit = {}
            for g in itertools.product((0, 1), repeat=len(perms)):
                j, ch = i, 1
                for use, im, sg in zip(g, images, signs):
                    if use:
                        j = im[j]; ch *= sg
                orbit[j] = orbit.get(j, 0) + ch
            key = min(orbit)
            if key in cols or all(v == 0 for v in orbit.values()):
                continue
            v = np.zeros(n); 
            for j, c in orbit.items():
                v[j] = c
            cols[key] = v / np.linalg.norm(v)
        if not cols:
            continue
        U = np.array(list(cols.values())).T
        out.append(eigvalsh(U.T.dot(H).dot(U)))
    ev = np.concatenate(out)
    assert len(ev) == n, (len(ev), n)
    return ev

def translate(cfg, dx, dy):
    """Spin bit-string (bit s = up at site s) translated by (dx, dy)."""
    out = 0
    for s, (x, y) in enumerate(xy):
        if cfg >> s & 1:
            out |= 1 << site(x + dx, y + dy)
    return out

# ---------- parent: Heisenberg J * sum_b (S_i.S_j - 1/4), 16 spins ----------
def parent_levels():
    """{2M: eigenvalues at J = 1} for M >= 0 (M < 0 by spin reversal)."""
    out = {}
    for u in range(N // 2, N + 1):          # up count u >= 8 -> M = u - 8 >= 0
        cfgs = [sum(1 << s for s in c) for c in itertools.combinations(range(N), u)]
        idx = {c: i for i, c in enumerate(cfgs)}
        H = np.zeros((len(cfgs), len(cfgs)))
        for i, c in enumerate(cfgs):
            for a, b in BONDS:
                if (c >> a & 1) != (c >> b & 1):
                    H[i, i] -= 0.5
                    H[idx[c ^ (1 << a) ^ (1 << b)], i] += 0.5
        out[2 * u - N] = split(H, cfgs, [MIRROR_X, MIRROR_Y])
    return out

# ---------- one hole: hole fixed at site 0 by translation; spins on sites 1..15 ----------
KREP = [((0, 0), 1), ((2, 2), 1), ((2, 0), 2), ((1, 0), 4), ((1, 1), 4), ((1, 2), 4)]  # k = 2*pi*(n)/4, C4v orbit size

def hole_blocks(u):
    """Hopping and exchange matrices on the hole-at-origin basis with u up spins.
    Returns basis size, exchange matrix X (k independent) and hop list [(row, col, d)]
    meaning <row| H |col> gets t * exp(i k.d) in the Bloch basis."""
    cfgs = [sum(1 << s for s in c) for c in itertools.combinations(range(1, N), u)]
    idx = {c: i for i, c in enumerate(cfgs)}
    X = np.zeros((len(cfgs), len(cfgs)))
    hops = []
    for i, c in enumerate(cfgs):
        for a, b in BONDS:
            if 0 in (a, b):
                continue
            if (c >> a & 1) != (c >> b & 1):
                X[i, i] -= 0.5
                X[idx[c ^ (1 << a) ^ (1 << b)], i] += 0.5
        for j in NEIGH[0]:
            # electron at j moves into the hole at 0: spin of j goes to 0, hole now at j.
            moved = (c & ~(1 << j)) | ((c >> j & 1) << 0)
            dx, dy = xy[j]
            back = translate(moved, -dx, -dy)          # hole back at origin
            hops.append((idx[back], i, (dx, dy)))
    return cfgs, X, hops

def hop_sign(cfg, dx, dy):
    """SDN if the electron that moves into the hole (at site (dx, dy) of configuration cfg) is down, else 1."""
    return 1.0 if cfg >> site(dx, dy) & 1 else SDN

def hole_levels(J, t=1.0, blocks=None):
    """{2M: [(eigenvalues, multiplicity)]} for M > 0; one-hole sector, electrons 15."""
    out = {}
    for u in range(8, 16):                       # M = u - 7.5 > 0
        cfgs, X, hops = blocks[u] if blocks else hole_blocks(u)
        out[2 * u - 15] = []
        for (kx, ky), mult in KREP:
            k = (2 * math.pi * kx / L, 2 * math.pi * ky / L)
            real = kx % 2 == 0 and ky % 2 == 0          # k components in {0, pi}
            H = J * X.astype(complex)
            for r, c, (dx, dy) in hops:
                H[r, c] += t * hop_sign(cfgs[c], dx, dy) * np.exp(1j * (k[0] * dx + k[1] * dy))
            if real:
                assert np.abs(H.imag).max() < 1e-12
                H = H.real
            assert np.abs(H - H.conj().T).max() < 1e-12
            # one mirror through the origin that fixes this k
            mirror = MIRROR_D if kx == ky else MIRROR_Y
            out[2 * u - 15].append((split(H, cfgs, [mirror]), mult))
    return out

# ---------- thermal laws ----------
def law(levels):
    """levels: {2M>=0: list of (eigs, mult)} -> (dict |M| -> probability, logZ)."""
    emin = min(e.min() for v in levels.values() for e, _ in v)
    w = {}
    for twoM, v in levels.items():
        s = sum(m * np.exp(-BETA * (e - emin)).sum() for e, m in v)
        w[twoM / 2] = s * (1 if twoM == 0 else 2)        # spin reversal gives -M
    Z = sum(w.values())
    return {m: x / Z for m, x in w.items()}, math.log(Z) - BETA * emin

def moments(p):
    C = sum(m * m * x for m, x in p.items())            # <S_z^2>, p over |M|
    A = sum(math.cos(m) * x for m, x in p.items())       # <cos S_z>
    return C, A

def compare(p0, p1):
    C0, A0 = moments(p0); C1, A1 = moments(p1)
    # reference: signed parent law P0(M) = p0(|M|)/2 for M != 0, shifted by +-1/2, folded to |M|
    q = {}
    for m, x in p0.items():
        for M in ((m, -m) if m > 0 else (0.0,)):
            PM = x / 2 if m > 0 else x
            for s in (0.5, -0.5):
                q[abs(M + s)] = q.get(abs(M + s), 0.0) + PM / 2
    S_half = lambda p: p.get(0.5, 0) - p.get(1.5, 0)    # probability of total spin 1/2
    tv = 0.5 * sum(abs(p1.get(m, 0) - q.get(m, 0)) for m in set(p1) | set(q))
    return dict(C0=C0, C1=C1, A0=A0, A1=A1, Delta=C1 - C0, Delta_minus_quarter=C1 - C0 - 0.25,
                B=A1 - math.cos(0.5) * A0, S_half_excess=S_half(p1) - S_half(q), TV=tv,
                ref_check=dict(var_shift=sum(m * m * x for m, x in q.items()) - C0))

def run(Js):
    t0 = time.time()
    P = parent_levels()
    par = lambda J: {k: [(J * v, 1)] for k, v in P.items()}
    dim0 = sum(len(v) * (1 if k == 0 else 2) for k, v in P.items())
    assert dim0 == 2 ** 16
    blocks = {u: hole_blocks(u) for u in range(8, 16)}
    recs = []
    for J in Js:
        H1 = hole_levels(J, blocks=blocks)
        dim1 = sum(m * len(e) * 2 for v in H1.values() for e, m in v)
        assert dim1 == 16 * 2 ** 15, dim1
        p0, lz0 = law(par(J)); p1, lz1 = law(H1)
        r = dict(J=J, beta=BETA, logZ0=lz0, logZ1=lz1, **compare(p0, p1),
                 Emin0=float(J * min(v.min() for v in P.values())),
                 Emin1=float(min(e.min() for v in H1.values() for e, _ in v)),
                 p0={str(m): x for m, x in sorted(p0.items())}, p1={str(m): x for m, x in sorted(p1.items())})
        recs.append(r)
        print(f"J={J!r}: Delta-1/4={r['Delta_minus_quarter']:+.6e} B={r['B']:.10f} "
              f"S1/2 excess={r['S_half_excess']:.10f} C0={r['C0']:.9f} C1={r['C1']:.9f}", flush=True)
    print(f"seconds {time.time() - t0:.0f}")
    return recs

# ---------- Fock-space cross-check of the one-hole sector (independent fermion signs) ----------
def fock_check(umax=3, J=0.45):
    worst = 0.0
    for u in range(0, umax + 1):                 # up count among 15 electrons, M = u - 7.5 < 0
        states = []                              # (hole, up-bits)
        for h in range(N):
            others = [s for s in range(N) if s != h]
            for c in itertools.combinations(others, u):
                states.append((h, sum(1 << s for s in c)))
        idx = {s: i for i, s in enumerate(states)}
        H = np.zeros((len(states),) * 2)
        for i, (h, up) in enumerate(states):
            occ = [s for s in range(N) if s != h]
            for a, b in BONDS:                   # exchange between occupied sites
                if h in (a, b):
                    continue
                if (up >> a & 1) != (up >> b & 1):
                    H[i, i] -= 0.5 * J
                    H[idx[(h, up ^ (1 << a) ^ (1 << b))], i] += 0.5 * J
            for j in NEIGH[h]:                   # -t c^dag_{h s} c_{j s}: electron j -> h
                spin = up >> j & 1
                lo, hi = min(h, j), max(h, j)
                between = sum(1 for s in range(lo + 1, hi) if s != h)   # all occupied
                # annihilate at j then create at h, both in site order: standard JW sign
                sign = (-1) ** between
                new_up = (up & ~(1 << j)) | (spin << h)
                H[idx[(j, new_up)], i] += -1.0 * sign * (1.0 if spin else SDN)
        ref = np.sort(eigvalsh(H))
        cfgs, X, hops = hole_blocks(15 - u)      # spin reversal: u ups <-> 15-u ups
        mine = []
        for (kx, ky), mult in KREP:
            k = (2 * math.pi * kx / L, 2 * math.pi * ky / L)
            Hk = J * X.astype(complex)
            for r, c, (dx, dy) in hops:
                Hk[r, c] += hop_sign(cfgs[c], dx, dy) * np.exp(1j * (k[0] * dx + k[1] * dy))
            mirror = MIRROR_D if kx == ky else MIRROR_Y
            mine += list(np.repeat(split(Hk, cfgs, [mirror]), mult))
        mine = np.sort(mine)
        err = np.abs(mine - ref).max()
        worst = max(worst, err)
        print(f"u={u}: dim {len(states)}, max level difference {err:.2e}")
    return worst

if __name__ == "__main__":
    if "--modified" in sys.argv:
        sys.argv.remove("--modified")
        SDN = -1.0
    if sys.argv[1:] == ["--check"]:
        w = fock_check()
        print("PASS" if w < 1e-10 else "FAIL", w)
        sys.exit(0 if w < 1e-10 else 1)
    Js = [float(a) for a in sys.argv[1:]] or [0.3, 0.4, 0.45351283195085385, 0.45351303195085385, 0.5, 0.6]
    recs = run(Js)
    (HERE / ("results-N16.json" if SDN == 1.0 else "results-N16-modified.json")).write_text(json.dumps(recs, indent=1))
