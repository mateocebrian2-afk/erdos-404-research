# Erdős #404: what the literature says about the missing lemma

**Mateo Cebrián Fraile** · 29 December 2026 · Literature search for results on independence or equidistribution of the higher $p$-adic digits of products of consecutive integers. This is the input that Conjecture V1 ([VIA1.md](VIA1.md)), Durfee's Missing Lemma and Conjecture B ([OBSTRUCTION.md](OBSTRUCTION.md)) need. A fuller review, in Spanish, is in the conversation log of this date.

**Summary.** No published result supplies the decorrelation lemma. The relevant work falls into four groups.

1. **Exact structure.** At fixed precision the digits are automatic, not random.
   * For a prime-power base the last $k$ nonzero digits of $n!$ form a $p$-automatic sequence. In base $p$ every unit string has frequency $1/((p-1)p^{k-1})$ (Sobolewski, arXiv:1809.06947; Lipka, JTNB 31 (2019), doi:10.5802/jtnb.1080).
   * Lucas-type theorems modulo $p^k$ (Granville; Davis–Webb) and automata for congruences modulo $p^\alpha$ (Rowland–Yassawi, JTNB 27 (2015), doi:10.5802/jtnb.901) make every fixed-depth instance of ML or V1 decidable. They give nothing uniform in the depth.
   * Pineda Montoya (arXiv:2612.14385, Dec 2026) interpolates the unit part of $(pk)!$ by a restricted power series whose first derivative is $pH^{(p)}_{pk}$. This is the same affine-with-harmonic-coefficient structure as Lemma 1 of [VIA1.md](VIA1.md).
2. **Averaged equidistribution.**
   * Binomial coefficients modulo prime powers: Barat–Grabner, J. London Math. Soc. 64 (2001), doi:10.1112/s0024610701002630; Unif. Distrib. Theory 11 (2016), doi:10.1515/udt-2016-0017.
   * $n!$ modulo a large prime: Garaev–Luca–Shparlinski (arXiv:math/0403422, math/0403424); Klurman–Munsch (arXiv:1505.01198).
   * All of these average over $n$ or let $p\to\infty$. Our problem fixes $p$ and needs specific constants to unbounded precision.
3. **Open problems of the same kind.**
   * Wilson quotients: only 5, 13 and 563 are known Wilson primes, with searches up to $2\cdot10^{13}$ (Costa–Gerbicz–Harvey, Math. Comp. 83 (2014), doi:10.1090/S0025-5718-2014-02800-7). Note that $13$ is a Wilson prime.
   * Kurepa's left-factorial conjecture: the 2004 proof of Barsky–Benzaghou (doi:10.5802/jtnb.432) was withdrawn, according to Andrejić–Tatarevic (Math. Comp. 85 (2016), doi:10.1090/mcom/3098). The authors published an erratum in JTNB 23 (2011). Crossref's record of the 2004 paper carries no retraction mark.
   * Harmonic numbers, which are our $\tau_i$: Boyd's conjecture that $J_p$ is finite is open (Boyd, Exp. Math. 3 (1994), doi:10.1080/10586458.1994.10504298). Carofiglio–Cherubini–Gambini (Bull. Aust. Math. Soc. 2025, doi:10.1017/S0004972725100154) verify it for $p\le16843$ with at most one exception.
4. **Additive combinatorics.**
   * Completeness for $|A|>1+2\sqrt{n-4}$ (Hamidoune–Lladó–Serra, JCTA 115 (2008), doi:10.1016/j.jcta.2007.12.007).
   * $|\Sigma(A)|\ge|H|+|A\setminus H|^2/64$ with $H$ the stabiliser (DeVos–Goddyn–Mohar–Šámal, Acta Arith. 129 (2007), doi:10.4064/aa129-2-4).
   * Inverse Littlewood–Offord theory (Tao–Vu, Ann. of Math. 169 (2009), doi:10.4007/annals.2009.169.595).
   * The bounds are polynomial in $|A|$, so they cannot cover $\mathbb Z/p^{t+c}$ with $O(pt)$ elements; compare §5 of [OBSTRUCTION.md](OBSTRUCTION.md). Their use is to recast the target as an anti-concentration statement, level by level in the valuation.

**Direct prior work.** Bado (Int. J. Adv. Math. Sci. 12(2) (2026), doi:10.14419/n7vecj22) is already credited in [README.md](README.md) and [REDUCTION.md](REDUCTION.md). He does not cite Durfee or Kitamura.

**Consequence.** The generic form of the decorrelation lemma is of the same type as the Wilson, Kurepa and Boyd problems. A proof of V1 or of the Fourier target will have to use the specific structure of factorial unit parts rather than generic pseudo-randomness. The following experiment, [DEPTH.md](DEPTH.md), measures how far the different $p$-adic depths behave independently in the Fourier sums of [FOURIER.md](FOURIER.md).
