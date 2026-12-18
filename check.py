"""Format and consistency checks for a submission (see README.md). It certifies nothing.

python check.py submission.json

submission.json:
{
 "baseline": {"8":  {"Delta": {"0.4": D, "0.5": D}, "Delta_mod": {"0.4": D, "0.5": D}},
              "10": {...}, "16": {...}},            # solver's own code, plain floats
 "clusters": {
  "18": {"Delta": {"0.30": [value, error], "0.35": [...], ..., "1.00": [...]},   # all 15 grid points
         "bracket": [J_minus, J_plus],
         "Delta_minus_quarter_at_ends": [[value, error], [value, error]],
         "sign_changes_on_grid": k,                 # Delta - 1/4 on J = 0.30, 0.35, ..., 1.00
         "Delta_mod": {"0.30": [value, error], ...}, # item 3, all 15 grid points (optional for N = 20)
         "K_sign_changes_on_grid": k,
         "K_bracket": [J_minus, J_plus],             # only if K changes sign on the grid
         "K_at_ends": [[value, error], [value, error]],
         "method": "..."},
  "20": {...}
 }
}
Errors are claimed absolute error bounds. Any cluster or item may be missing (partial answer).
"""
import json, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = ["%.2f" % (0.30 + 0.05 * i) for i in range(15)]


def ours(N):
    if N == 16:
        phys = {repr(r["J"]): r["Delta"] for r in json.loads((HERE / "results-N16.json").read_text())}
        mod = {repr(r["J"]): r["Delta"] for r in json.loads((HERE / "results-N16-modified.json").read_text())}
        return {"Delta": phys, "Delta_mod": mod}
    rec = json.loads((HERE / f"results-N{N}.json").read_text())
    return {"Delta": rec["Delta"], "Delta_mod": rec["Delta_mod"]}


def main(path):
    sub = json.loads(Path(path).read_text())
    ok = True

    def fail(msg):
        nonlocal ok
        ok = False
        print("FAIL", msg)

    def number(x):
        return isinstance(x, (int, float)) and not isinstance(x, bool)

    def bracket(N, lo, hi, ends, name, grid=None):
        (a, ea), (b, eb) = ends
        if not all(number(x) for x in (lo, hi, a, ea, b, eb)) or ea < 0 or eb < 0:
            fail(f"N={N} {name} bracket entries must be numbers with nonnegative errors")
            return
        if grid:                                   # must sit in a grid step whose resolved end values change sign
            steps = [(float(J1), float(J2)) for (J1, (v1, e1)), (J2, (v2, e2)) in zip(grid, grid[1:])
                     if v1 * v2 < 0 and abs(v1) > e1 and abs(v2) > e2]
            if not any(x1 <= lo and hi <= x2 for x1, x2 in steps):
                fail(f"N={N} {name} bracket {lo, hi} is not inside a grid step where the submitted values change sign")
        if not (0.3 <= lo < hi <= 1.0 and hi - lo <= 1e-4 * (1 + 1e-9)):
            fail(f"N={N} {name} bracket {lo, hi} not inside [0.3, 1.0] or wider than 1e-4")
        if not (abs(a) > ea and abs(b) > eb and a * b < 0):
            fail(f"N={N} {name} end signs not opposite beyond their errors")

    for N in (8, 10, 16):
        ref = ours(N)
        for q in ("Delta", "Delta_mod"):
            got = sub.get("baseline", {}).get(str(N), {}).get(q, {})
            for J in ("0.4", "0.5"):
                if J not in got:
                    fail(f"baseline N={N} {q}({J}) missing")
                elif abs(got[J] - ref[q][J]) > 1e-9:
                    fail(f"baseline N={N} {q}({J}): {got[J]} vs {ref[q][J]}")
    def grid_values(N, c, name):
        vals = c.get(name, {})
        out = []
        for J in GRID:
            v = vals.get(J)
            if (not isinstance(v, list) or len(v) != 2 or not all(number(x) for x in v)
                    or not 0 <= v[1] <= 1e-6):
                fail(f"N={N} {name}({J}) missing, malformed or error outside [0, 1e-6]")
                return None
            out.append(v)
        return out

    def count(N, f, claimed, name):
        """Sign changes of the grid values f = [(value, error)]; checked when every value is resolved."""
        if not isinstance(claimed, int) or isinstance(claimed, bool) or claimed < 0:
            fail(f"N={N} {name}: sign-change count must be a nonnegative integer")
            return
        if not all(abs(v) > e for v, e in f):
            print(f"N={N} {name}: some grid values are not resolved from zero; count not checked")
            return
        n = sum(a[0] * b[0] < 0 for a, b in zip(f, f[1:]))
        if n != claimed:
            fail(f"N={N} {name}: {n} sign changes in the submitted grid values, {claimed} claimed")

    for N, c in sub.get("clusters", {}).items():
        D = grid_values(N, c, "Delta") if "Delta" in c else None
        if D:
            count(N, [(v - 0.25, e) for v, e in D], c.get("sign_changes_on_grid"), "Delta - 1/4")
        if "bracket" in c:
            lo, hi = c["bracket"]
            if c.get("sign_changes_on_grid") == 0:
                fail(f"N={N} a Delta - 1/4 bracket is given but 0 sign changes are claimed")
            g = list(zip(GRID, [(v - 0.25, e) for v, e in D])) if D else None
            bracket(N, lo, hi, c["Delta_minus_quarter_at_ends"], "Delta - 1/4", g)
            print(f"N={N}: Delta - 1/4 bracket [{lo}, {hi}], {c.get('sign_changes_on_grid')} sign change(s) on the grid")
        if "Delta_mod" in c:
            Dm = grid_values(N, c, "Delta_mod")
            nK = c.get("K_sign_changes_on_grid")
            if not isinstance(nK, int):
                fail(f"N={N} K_sign_changes_on_grid missing")
            elif nK > 0:
                if "K_bracket" not in c:
                    fail(f"N={N} K changes sign but no K_bracket")
                else:
                    g = list(zip(GRID, [(a[0] - b[0], a[1] + b[1]) for a, b in zip(D, Dm)])) if D and Dm else None
                    bracket(N, *c["K_bracket"], c["K_at_ends"], "K", g)
            if not D:
                print(f"N={N}: no Delta grid, so the K count is not checked")
            if D and Dm and isinstance(nK, int):
                count(N, [(a[0] - b[0], a[1] + b[1]) for a, b in zip(D, Dm)], nK, "K")
            print(f"N={N}: K has {nK} sign change(s) on the grid" + (f", first in {c.get('K_bracket')}" if nK else ""))
    print("consistent" if ok else "inconsistent")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main(sys.argv[1]) else 1)
