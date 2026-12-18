"""Curie increment of one hole in the t-J model on small periodic square-lattice clusters, for the
physical model and for the modified model with the down-spin hopping reversed.

Floating-point baseline. Explicit Fock-space construction with Jordan-Wigner signs, no symmetry
reduction, dense diagonalization of every (electron number, S^z) sector. Practical for N <= 10
(and for the small-|S^z| corner sectors of larger clusters, used by --check).

H = -t sum_<ij>,s (c~+_is c~_js + h.c.) + J sum_<ij> (S_i.S_j - n_i n_j / 4),  t = 1, no double occupancy.
C_h = Tr rho_h M^2 with rho_h = exp(-beta H)/Z_h on N - h electrons, all M = S^z_tot.
Delta(J) = C_1 - C_0. Modified model: the down-spin hopping is -t instead of t (t_dn = -t), the rest
unchanged; Delta_mod(J) = C_1^mod - C_0 (the parent has no hopping), and K(J) = Delta(J) - Delta_mod(J).

Usage: python tjcluster.py N [J ...]        Delta, Delta_mod, K at the listed J (default 0.3 0.4 0.5 0.6), the
                                            roots of Delta - 1/4 and of K bracketed on the grid 0.30, 0.35, ..., 1.00
       python tjcluster.py --scan N         the same three on J = 0.05, 0.10, ..., 1.50
       python tjcluster.py --check [--modified]   cross-check against tj4x4.py on the 4x4 torus (small sectors)
       python tjcluster.py --span N J       share of the one-hole spectrum a 1e-6 omitted-weight bound must resolve
Writes results-N<N>.json.
"""
import itertools, json, math, sys
from pathlib import Path
import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import brentq

BETA = 5.0
SDN = 1.0          # sign of the down-spin hopping relative to the up-spin hopping (-1: modified model)
HERE = Path(__file__).resolve().parent

# Torus lattice vectors; the cluster is Z^2 modulo the lattice they span.
CLUSTERS = {8: ((2, 2), (2, -2)), 10: ((3, 1), (-1, 3)), 16: ((4, 0), (0, 4)),
            18: ((3, 3), (3, -3)), 20: ((4, 2), (-2, 4)), 26: ((5, 1), (-1, 5))}


def cluster(N):
    (a, b), (c, d) = CLUSTERS[N]
    D = a * d - b * c
    assert abs(D) == N

    def reduce(x, y):
        # coefficients of (x, y) in the lattice basis, floored -> canonical representative
        u = (d * x - c * y) * np.sign(D)
        v = (-b * x + a * y) * np.sign(D)
        n1, n2 = u // abs(D), v // abs(D)
        return (x - n1 * a - n2 * c, y - n1 * b - n2 * d)

    sites, frontier = {reduce(0, 0): 0}, [(0, 0)]
    while frontier:
        x, y = frontier.pop()
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            r = reduce(x + dx, y + dy)
            if r not in sites:
                sites[r] = len(sites)
                frontier.append(r)
    assert len(sites) == N
    bonds = set()
    for (x, y), s in sites.items():
        for dx, dy in ((1, 0), (0, 1)):
            t = sites[reduce(x + dx, y + dy)]
            assert t != s
            bonds.add((min(s, t), max(s, t)))
    bonds = sorted(bonds)
    assert len(bonds) == 2 * N, "two bonds coincide on this torus"
    parity = {s: (x + y) % 2 for (x, y), s in sites.items()}
    assert all(parity[i] != parity[j] for i, j in bonds), "not bipartite"
    return bonds


def hop(mask, a, b):
    """c+_a c_b |mask> in ascending-mode Jordan-Wigner order -> (sign, new mask) or None."""
    if not mask >> b & 1:
        return None
    if a == b:
        return 1, mask
    if mask >> a & 1:
        return None
    lo, hi = min(a, b), max(a, b)
    between = bin(mask & ((1 << hi) - 1) & ~((1 << (lo + 1)) - 1)).count("1")
    return (-1) ** between, (mask & ~(1 << b)) | (1 << a)


def sector(N, bonds, n_up, n_dn, J, t=1.0, mode=lambda s, sp: 2 * s + sp):
    """Dense H on the projected sector. Mode of (site s, spin sp) is mode(s, sp); sp = 0 up, 1 down."""
    states = []
    for ups in itertools.combinations(range(N), n_up):
        rest = [s for s in range(N) if s not in ups]
        for dns in itertools.combinations(rest, n_dn):
            states.append(sum(1 << mode(s, 0) for s in ups) | sum(1 << mode(s, 1) for s in dns))
    idx = {m: i for i, m in enumerate(states)}
    H = np.zeros((len(states), len(states)))
    occ = lambda m, s, sp: m >> mode(s, sp) & 1
    for i, m in enumerate(states):
        for p, q in bonds:
            # hopping, both directions, both spins; target site must be empty
            for (x, y) in ((p, q), (q, p)):
                if occ(m, x, 0) or occ(m, x, 1):
                    continue
                for sp in (0, 1):
                    r = hop(m, mode(x, sp), mode(y, sp))
                    if r:
                        H[idx[r[1]], i] += -t * r[0] * (SDN if sp == 1 else 1.0)
            # exchange on singly occupied neighbours
            np_, nq = occ(m, p, 0) + occ(m, p, 1), occ(m, q, 0) + occ(m, q, 1)
            if np_ == 1 and nq == 1:
                szp = 0.5 if occ(m, p, 0) else -0.5
                szq = 0.5 if occ(m, q, 0) else -0.5
                H[i, i] += J * (szp * szq - 0.25)
                # 1/2 (S+_p S-_q + S-_p S+_q), S+ = c+_up c_dn, each applied with its Jordan-Wigner sign
                for (u, v) in ((p, q), (q, p)):
                    r1 = hop(m, mode(v, 1), mode(v, 0))          # S-_v
                    if not r1:
                        continue
                    r2 = hop(r1[1], mode(u, 0), mode(u, 1))      # S+_u
                    if r2:
                        H[idx[r2[1]], i] += 0.5 * J * r1[0] * r2[0]
    assert np.abs(H - H.T).max() < 1e-12
    return H


def levels(N, bonds, ne, J):
    """{2M: eigenvalues} for M >= 0 of the ne-electron projected space."""
    out = {}
    for n_up in range((ne + 1) // 2, ne + 1):
        out[2 * n_up - ne] = eigvalsh(sector(N, bonds, n_up, ne - n_up, J))
    return out


def curie(lv):
    emin = min(e.min() for e in lv.values())
    Z = C = 0.0
    for twoM, e in lv.items():
        w = np.exp(-BETA * (e - emin)).sum() * (1 if twoM == 0 else 2)
        Z += w
        C += w * (twoM / 2) ** 2
    return C / Z


def delta(N, J, bonds=None):
    """(Delta, Delta_mod, K) at exchange J."""
    global SDN
    bonds = bonds or cluster(N)
    c0 = curie(levels(N, bonds, N, J))
    SDN = 1.0
    c1 = curie(levels(N, bonds, N - 1, J))
    SDN = -1.0
    c1m = curie(levels(N, bonds, N - 1, J))
    SDN = 1.0
    return c1 - c0, c1m - c0, c1 - c1m


def check():
    """Corner sectors of the 4x4 torus against tj4x4.py (different construction and fermion order)."""
    sys.path.insert(0, str(HERE))
    import tj4x4
    tj4x4.SDN = SDN
    bonds, N, J, worst = cluster(16), 16, 0.45, 0.0
    spin_major = lambda s, sp: s + 16 * sp
    for n_dn in range(0, 4):
        mine = np.sort(eigvalsh(sector(N, bonds, 15 - n_dn, n_dn, J, mode=spin_major)))
        cfgs, X, hops = tj4x4.hole_blocks(15 - n_dn)
        ref = []
        for (kx, ky), mult in tj4x4.KREP:
            k = (2 * math.pi * kx / 4, 2 * math.pi * ky / 4)
            Hk = J * X.astype(complex)
            for r, c, (dx, dy) in hops:
                Hk[r, c] += tj4x4.hop_sign(cfgs[c], dx, dy) * np.exp(1j * (k[0] * dx + k[1] * dy))
            ref += list(np.repeat(np.linalg.eigvalsh(Hk), mult))
        err = np.abs(mine - np.sort(ref)).max()
        worst = max(worst, err)
        print(f"one hole, {n_dn} down spins: dim {len(mine)}, max level difference {err:.1e}")
    P = tj4x4.parent_levels()
    for n_dn in range(0, 4):
        mine = np.sort(eigvalsh(sector(N, bonds, 16 - n_dn, n_dn, J, mode=spin_major)))
        err = np.abs(mine - np.sort(J * P[16 - 2 * n_dn])).max()
        worst = max(worst, err)
        print(f"no hole, {n_dn} down spins: dim {len(mine)}, max level difference {err:.1e}")
    return worst


def roots(f, grid, vals):
    """Brent roots of f bracketed by sign changes of vals on grid, with the signs at root -+ 1e-6."""
    out = []
    for lo, hi, flo, fhi in zip(grid, grid[1:], vals, vals[1:]):
        if flo * fhi < 0:
            r = brentq(f, lo, hi, xtol=1e-13, rtol=1e-15)
            out.append(dict(root=r, bracket=[r - 1e-6, r + 1e-6], values_at_bracket=[f(r - 1e-6), f(r + 1e-6)]))
    return out


if __name__ == "__main__":
    args = sys.argv[1:]
    if args and args[0] == "--check":
        SDN = -1.0 if "--modified" in args else 1.0
        w = check()
        print("PASS" if w < 1e-10 else "FAIL", f"{w:.1e}")
        sys.exit(0 if w < 1e-10 else 1)
    if args and args[0] == "--span":
        # share of the one-hole spectrum within ln(1e6 D Mmax^2)/beta of the ground state
        # (D = one-hole dimension, Mmax = (N-1)/2): a level-count bound on the omitted weight, carried into C_1, below 1e-6
        N, J = int(args[1]), float(args[2]); bonds = cluster(N)
        lv = levels(N, bonds, N - 1, J)
        e = np.concatenate([v if k == 0 else np.concatenate([v, v]) for k, v in lv.items()])
        cut = math.log(1e6 * len(e) * ((N - 1) / 2) ** 2) / BETA
        print(f"N={N} J={J} D={len(e)} cut={cut:.2f} share within cut={np.mean(e - e.min() < cut):.3f}")
        sys.exit(0)
    if args and args[0] == "--scan":
        N = int(args[1]); bonds = cluster(N)
        for J in np.round(np.arange(0.05, 1.5001, 0.05), 2):
            d, dm, k = delta(N, J, bonds)
            print(f"N={N} J={J:.2f} Delta-1/4={d - 0.25:+.9f} Delta_mod-1/4={dm - 0.25:+.9f} K={k:+.9f}", flush=True)
        sys.exit(0)
    N = int(args[0]); bonds = cluster(N)
    Js = [float(a) for a in args[1:]] or [0.3, 0.4, 0.5, 0.6]
    rec = {"N": N, "beta": BETA, "lattice_vectors": CLUSTERS[N], "Delta": {}, "Delta_mod": {}, "K": {}}
    for J in Js:
        d, dm, k = delta(N, J, bonds)
        rec["Delta"][repr(J)], rec["Delta_mod"][repr(J)], rec["K"][repr(J)] = d, dm, k
        print(f"N={N} J={J!r} Delta={d:.12f} Delta_mod={dm:.12f} K={k:+.12f}", flush=True)
    grid = np.round(np.arange(0.3, 1.0001, 0.05), 2)
    vals = [delta(N, J, bonds) for J in grid]
    fD = lambda J: delta(N, J, bonds)[0] - 0.25
    fK = lambda J: delta(N, J, bonds)[2]
    rec["Delta_minus_quarter_roots"] = roots(fD, grid, [v[0] - 0.25 for v in vals])
    rec["K_roots"] = roots(fK, grid, [v[2] for v in vals])
    rec["sign_changes_on_grid_0.30_to_1.00_step_0.05"] = {
        "Delta_minus_quarter": int(sum(a[0] - 0.25 < 0 < b[0] - 0.25 or b[0] - 0.25 < 0 < a[0] - 0.25 for a, b in zip(vals, vals[1:]))),
        "K": int(sum(a[2] * b[2] < 0 for a, b in zip(vals, vals[1:])))}
    rec["K_min_on_grid"] = min(v[2] for v in vals)
    for name in ("Delta_minus_quarter_roots", "K_roots"):
        for r in rec[name]:
            print(f"N={N} {name}: {r['root']:.10f}  values at root -+ 1e-6: "
                  f"{r['values_at_bracket'][0]:+.3e} {r['values_at_bracket'][1]:+.3e}")
    print(f"N={N} sign changes on the grid: {rec['sign_changes_on_grid_0.30_to_1.00_step_0.05']}, min K {rec['K_min_on_grid']:+.6e}")
    (HERE / f"results-N{N}.json").write_text(json.dumps(rec, indent=1))
