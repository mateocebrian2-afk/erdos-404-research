"""Route 1, Lemma 1: deep-gate windows are exactly affine in the gate position.

For D = p^t K', a window of length H below D and c = v_p((H-1)!) <= t:
    (D-H+i)!/(D-H)!  =  sigma_i + D*tau_i   (mod p^(t+c)),   0 <= i < H,
    sigma_i = (-1)^i (H-1)!/(H-1-i)!,   tau_i = -sigma_i * (H_{H-1} - H_{H-1-i})   (harmonic numbers).
This script checks the harmonic identity exactly over Q and the truncation for random K'.
"""
import random
from fractions import Fraction


def vfact(n, p):
    s = 0
    while n:
        n //= p
        s += n
    return s


def sigma_tau(H):
    """Constant and linear coefficients of prod_{s=1}^{i} (X - (H-s)), i = 0..H-1."""
    sig, tau = [1], [0]
    s0, s1 = 1, 0
    for i in range(1, H):
        k = H - i
        s0, s1 = -k * s0, s0 - k * s1
        sig.append(s0)
        tau.append(s1)
    return sig, tau


def harmonic_check(H):
    sig, tau = sigma_tau(H)
    for i in range(H):
        tail = sum(Fraction(1, m) for m in range(H - i, H))
        if Fraction(tau[i]) != -sig[i] * tail:
            return False
    return True


def truncation_mismatches(p, t, H, trials=20, seed=0):
    rng = random.Random(seed)
    c = vfact(H - 1, p)
    M = p ** (t + c)
    sig, tau = sigma_tau(H)
    bad = 0
    for _ in range(trials):
        K = rng.randrange(1, 10**6)
        if K % p == 0:
            K += 1
        X = p**t * K
        y = 1
        for i in range(H):
            if i > 0:
                y *= X - (H - i)
            if (y - sig[i] - X * tau[i]) % M:
                bad += 1
    return c, bad


if __name__ == "__main__":
    p = 13
    print("harmonic identity:", all(harmonic_check(H) for H in (13, 26, 39, 52, 65)))
    for t, H in [(3, 26), (4, 26), (5, 39), (6, 39), (7, 39), (8, 52), (9, 52), (10, 65), (12, 65)]:
        c, bad = truncation_mismatches(p, t, H)
        print(f"t={t} H={H} c={c}: mismatches {bad}")
