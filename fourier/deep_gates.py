"""deep_gates.py: windows across deep gates and the start windows they reproduce (DECOUPLING.md section 15).

1. Exact start windows: the levels of 0!, 1!, 2!, ... (level t = j! for p t <= j < p t + p), level t at
   precision j0 - t, majorant M = (1 + cos^2)/2, summed over units mod p^j.
2. Sampled windows across the gates n = 13^6, 2*13^6, 13^7 (p = 13) and 29^4, 29^5 (p = 29) with sis.c.
3. Ratios to the model: precision 1 = exact full-block value, precision 2 = p (3/4)^p g2 with g2 the
   average precision-2 block mean over block positions, precision >= 3 = p (3/4)^p, missing level = p.

Usage: python3 deep_gates.py /path/to/sis /path/to/outdir      (needs numpy; about 15 minutes on 2 cores)
"""
import math, os, re, subprocess, sys
import numpy as np


def unit_part(x, p):
    while x % p == 0:
        x //= p
    return x


def vfact(n, p):
    s, q = 0, p
    while q <= n:
        s += n // q
        q *= p
    return s


def level_vec(units, p, d):
    q = p ** d
    w = np.arange(q, dtype=np.float64)
    prod = np.ones(q)
    for u in units:
        prod *= 0.5 + 0.5 * np.cos(np.pi * ((w * (u % q)) % q) / q) ** 2
    return prod


def start_windows(p, j0):
    levels = []
    for t in range(j0):
        d = j0 - t
        us = [unit_part(math.factorial(j), p) % p ** d for j in range(p * t, p * t + p)]
        levels.append((d, level_vec(us, p, d)))
    Ws = []
    for j in range(1, j0 + 1):
        q = p ** j
        prod = np.ones(q)
        for d, vec in levels:
            if d <= j:
                prod *= np.tile(vec, p ** (j - d))
        Ws.append(prod[np.arange(q) % p != 0].sum())
    return Ws


def g2(p):
    q = p * p
    w = np.array([x for x in range(q) if x % p], dtype=np.float64)
    out = []
    for m in range(p):
        prod, P = np.ones_like(w), 1
        for s in range(p):
            if s:
                P = (P * (p * m + s)) % q
            prod *= 0.5 + 0.5 * np.cos(np.pi * w * P / q) ** 2
        out.append(prod.mean() / 0.75 ** p)
    return float(np.mean(out))


def model_ratio(p, rows, W1, G2):
    """rows: (j, nfac, W_j); returns W_J/model and the per-level constants."""
    f, model, prev, cs = p * 0.75 ** p, 1.0, None, []
    for j, nf, Wj in rows:
        fac = (W1 if nf else p - 1) if j == 1 else ((f * (G2 if j == 2 else 1.0)) if nf else p)
        model *= fac
        cs.append(Wj / prev / fac if prev else Wj / fac)
        prev = Wj
    return rows[-1][2] / model, cs


def main(sis, outdir):
    os.makedirs(outdir, exist_ok=True)
    for p, jmax in ((13, 6), (29, 5)):
        W1, G2, f = start_windows(p, 1)[0], g2(p), p * 0.75 ** p
        for j0 in range(1, jmax + 1):
            W = start_windows(p, j0)[-1]
            model = W1 * (f * G2 if j0 >= 2 else 1) * f ** max(0, j0 - 2)
            print(f"start window p={p} depth {j0}: W/model = {W / model:.4f}")
        gates = [(p ** r, r) for r in ((6, 7) if p == 13 else (4, 5))] + ([(2 * 13 ** 6, 6)] if p == 13 else [])
        for n, r in gates:
            P = vfact(n - 1, p) + r
            for k in range(vfact(n - 1, p) + 2, P + 25 if p == 13 else P + int(4 * math.log(P, 29)) + 1):
                J = min(24, int(6 * math.log(k, 13))) if p == 13 else min(18, int(4 * math.log(k, 29)))
                out = subprocess.run([sis, str(p), str(k), str(J), "100000", "7", "0"],
                                     capture_output=True, text=True).stdout
                rows = [(int(a), int(b), float(c)) for a, b, c in
                        re.findall(r"j=(\d+) nfac=(\d+) W=([\d.e+-]+)", out)]
                ratio, cs = model_ratio(p, rows, W1, G2)
                j0 = k - P
                top = float(np.prod(cs[:j0 + r - 1])) if 1 <= j0 <= min(r, p) else float("nan")
                print(f"p={p} gate n={n} k={k} j0={j0} depth {J}: W/model={ratio:.3f} top={top:.4f}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
