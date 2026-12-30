"""shells.py: windows at gates of depth 8-10 (p = 13) and 6-8 (p = 29), and generic windows at k up to 10^11
(DECOUPLING.md section 17).

The gates n = c p^r of depth r >= 8 at p = 13 are the shells left by Durfee's exact-vanishing reduction
(his Theorem 10.18, k >= 67,977,552). sisfrom.c starts the factorial loop just below the window, so these
windows cost seconds. Each window has depth 24 (p = 13) or 18 (p = 29), the largest with p^J < 2^90 (sis.c); its top j0 levels lie above the gate.

Ratios use the model of section 15 (deep_gates.py): precision 1 = exact full-block value, precision 2 =
p (3/4)^p g2, higher precision = p (3/4)^p, missing level = p. "top" is the product of the per-level
constants over the j0 levels above the gate and the r - 1 missing levels; by the lemma of section 15 it must
equal R_start(j0). "below" = (W/model) / top is the part contributed by the levels below the gate.

Usage: python3 shells.py /path/to/sisfrom /path/to/outfile     (needs numpy; about 10 minutes on 2 cores)
"""
import math, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from deep_gates import start_windows, g2, model_ratio, vfact  # noqa: E402

PATHS, SEED, JD = {13: "100000", 29: "50000"}, "11", {13: 24, 29: 18}   # p^J < 2^90 (sis.c mulmod)


def run(sisfrom, p, k, n0):
    out = subprocess.run([sisfrom, str(p), str(k), str(JD[p]), PATHS[p], SEED, "0", str(n0)],
                         capture_output=True, text=True)
    rows = [(int(a), int(b), float(c), float(d)) for a, b, c, d in
            re.findall(r"j=(\d+) nfac=(\d+) W=([\d.e+-]+) se=[\d.e+-]+ rel=([\d.]+)", out.stdout)]
    if not rows:
        raise RuntimeError(out.stderr)
    return rows


def jobs():
    js = []
    for p, rs, cs in ((13, (8, 9, 10), (1, 2, 7)), (29, (6, 7, 8), (1, 2, 17))):
        for r in rs:
            for c in cs:
                n = c * p ** r
                P = vfact(n, p)
                for j0 in (1, 2, 3, 5):
                    js.append(("gate", p, r, c, j0, P + j0, n - 60 * p))
        for e in (8, 9, 10, 11):
            for off in (0, 7777):
                k = 10 ** e + off
                js.append(("generic", p, 0, 0, 0, k, (p - 1) * (k - JD[p] - 60)))
    return js


def main(sisfrom, outfile):
    consts = {p: (start_windows(p, 1)[0], g2(p)) for p in (13, 29)}
    rstart = {13: [1.0, 1.1175, 1.3763, 0.9623, 1.0138, 1.0488], 29: [1.0, 0.9209, 1.0168, 1.1904, 1.4303]}
    js = jobs()
    with ThreadPoolExecutor(2) as ex:
        res = list(ex.map(lambda j: run(sisfrom, j[1], j[5], j[6]), js))
    with open(outfile, "w") as f:
        f.write(f"# sisfrom, paths {PATHS}, seed {SEED}, depth {JD}, majorant windows\n")
        for (kind, p, r, c, j0, k, n0), rows in zip(js, res):
            W1, G2 = consts[p]
            ratio, cs_ = model_ratio(p, [(a, b, w) for a, b, w, _ in rows], W1, G2)
            rel = rows[-1][3]
            if kind == "gate":
                top = math.prod(cs_[:j0 + r - 1])
                rs_ = rstart[p][j0 - 1] if j0 <= len(rstart[p]) else float("nan")
                f.write(f"p={p} gate {c}*{p}^{r} k={k} j0={j0}: W/model={ratio:.4f} (rel.se {rel:.4f}) "
                        f"top={top:.4f} (R_start {rs_:.4f}) below={ratio / top:.4f} W={rows[-1][2]:.4e}\n")
            else:
                f.write(f"p={p} generic k={k}: W/model={ratio:.4f} (rel.se {rel:.4f}) W={rows[-1][2]:.4e}\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
