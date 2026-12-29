"""Route 1, Lemmas 2 and 3: the extra block and the fibre-counting absorption criterion.

Lemma 2: the window of length H+p below D = p^t K' is  B + Q * W_H, where B = subset sums of the p new bottom
elements (all units) and Q = prod_{k=H}^{H+p-1} (D - k), of valuation exactly 1 when H = p w with p not dividing w.
Lemma 3: if the holes of W_H at K' lie in fewer distinct classes mod p^t than the smallest residue class of B
(counted mod p^(t+1)), the window H+p covers at K'.  This script checks Lemma 2 exactly and tabulates Lemma 3.
"""
import numpy as np


def vfact(n, p):
    s = 0
    while n:
        n //= p
        s += n
    return s


def window(p, t, H, K, mod):
    X = p**t * K
    y, out = 1, []
    for i in range(H):
        if i > 0:
            y = y * (X - (H - i)) % mod
        out.append(y % mod)
    return out


def cover(elems, mod):
    S = np.zeros(mod, dtype=bool)
    S[0] = True
    for e in elems:
        S |= np.roll(S, e % mod)
    return S


def analyse(p, t, H):
    c = vfact(H - 1, p)
    M, M2 = p ** (t + c), p ** (t + c + 1)
    rows = []
    for K in range(p**c):
        if K % p == 0:
            continue
        holes = np.flatnonzero(~cover(window(p, t, H, K, M), M))
        fibres = len({int(x) % p**t for x in holes})
        X = p**t * K
        b, y = [], 1
        for j in range(p):
            if j > 0:
                y = y * (X - (H + p - j)) % M2
            b.append(y)
        Q = 1
        for k in range(H, H + p):
            Q = Q * (X - k) % (M2 * p**3)
        big, small = window(p, t, H + p, K, M2), window(p, t, H, K, M2)
        assert big[:p] == b and all(big[p + i] == Q * small[i] % M2 for i in range(H))   # Lemma 2
        sums = {0}
        for v in b:
            sums |= {(s + v) % M2 for s in sums}
        m = min(len({s % p ** (t + 1) for s in sums if s % p == r}) for r in range(p))
        rows.append((K, len(holes), fibres, m, fibres < m, bool(cover(big, M2).all())))
    return rows


if __name__ == "__main__":
    for p, t, H in [(5, 3, 15), (7, 4, 21)]:
        print(f"p={p} t={t} H={H}  (K', holes, holed fibres, smallest new-block class, Lemma 3 applies, H+p covers)")
        for r in analyse(p, t, H):
            if r[1]:
                print("  ", r)
