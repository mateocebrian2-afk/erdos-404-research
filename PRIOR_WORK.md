# Prior and parallel work, and the tools on the table

*Written 29 December 2026, after a literature search that we should have done before the work of 28–29 December.* Several other groups, all AI-assisted and none refereed by a human, have worked on problem 404 in 2026. Much of what this repository reported on 28–29 December had been found before. This page gives their credit and lists the tools now known to bear on the open question.

## 1. What was already known

| Result in this repository | Earlier source |
|---|---|
| The runway method: crossing a gate by covering all residues with a block of factorials just below it ([RUNWAY.md](RUNWAY.md), Theorem 2) | T. Tao, block lemma and finite-computation programme on the [problem forum](https://www.erdosproblems.com/forum/thread/404) (29 Sep 2025). Formalised as $\mathrm{Cov}/\mathrm{UC}(p)$ by N. Durfee, [AstroCat93/erdos-404-research](https://github.com/AstroCat93/erdos-404-research), Theorem 3.12 (8 Oct 2026). |
| Every gate of depth $\le7$ transparent for $p=13$ | Durfee, §4.2 (Oct 2026): $\mathrm{Cov}$ certified for all depths $t\le7$ at $p=13$, and $f(1,13)\ge67\,977\,552$. His round 2 has $f(1,13)\ge883\,708\,272$, larger than our $67\,977\,559$. |
| Lower bounds for $f(1,p)$, $p=7,\dots,23$ | Durfee (Oct 2026) has larger certified bounds for every one of these primes, e.g. $f(1,17)\ge7\,411\,742\,272$ and $f(1,19)\ge17\,927\,094\,312$. |
| $f(34,2)=18\,444$ | K. Kitamura (July 2026), cited by Durfee. |
| $f(594,2)\ge47\,997$ | Kitamura has the stronger $f(594,2)\ge66\,126$. |
| Local constancy of $f(a,2)-v_2(a!)$ ([P2.md](P2.md), Lemma 2) | Kitamura's determinacy and sibling-pairing statements (July 2026). Durfee proved them for every $p$. |
| Critical-branching tail at $p=2$ | Kitamura reported a decay of about $11.5/G$. This agrees with our $5.5/n$, since $G\approx2n$. |
| Odd $a$ give $f(a,2)=v_2(a!)$ | Kitamura (parity argument). |
| The Fourier criterion ([FOURIER.md](FOURIER.md)) | Durfee (Proposition 3.13) and E. C. Wang, [Ethan-prog-netizen/erdos-404-progress](https://github.com/Ethan-prog-netizen/erdos-404-progress), Part III-B, which reports $\sum_k S_k\approx1.256$ for $p=5$, $0.538$ for $p=7$ and $0.114$ for $p=11$; our $0.1141$ for $p=11$ agrees. |

What still seems to be new here is narrow:

* the exhaustive table of $f(a,2)$ for all $a\le20000$, with three independent programs;
* the in-runway classification for $p=13$ and its density $0.2455$ of small values;
* the observation that runways with at most $p$ blocks cannot cross every depth-2 gate for $p=3$, or every depth-5 gate for $p=5$.

We have not checked whether even these appear in the other notes.

## 2. Results proved elsewhere that change the picture

These are as stated by their authors. Some are formalised in Lean; none are human-refereed.

* **$p=2$, almost every start is finite.** $\mu(K_2)=0$, so $f(a,2)<\infty$ for a set of $a$ of natural density 1. Durfee, Theorem 10.1. Wang gives a Lean proof with power-saving decay $M^{-1/5000}$.
* **Odd $p$, positive measure.** For large odd $p$, $1-p^{-1+\varepsilon}\le d_p(m)\le1-1/p$, where $d_p(m)$ is the fraction of starts mod $p^m$ with gain at least $m$. There are explicit positive bounds for $p=7,11,13,17,19$ and every prime from 23 to 127. Credited to J. Branch, formalised by Wang.
* **Structure of $K_p$.** $K_p$ is closed and nowhere dense, it is uncountable with a perfect kernel, and there are Hausdorff-dimension bounds, e.g. $\dim_H K_{13}\ge0.9996$. (Durfee; Wang.)
* **Fixed starts.** For large $p$ and $1\le a\le p-p^{9/10}-1$, $f(a,p)\ge\exp\!\big(\tfrac1{100}(\log p)^2/\log\log p\big)$. The proof uses Hankel determinants. (C. Davis / Codex, merged 13 Dec 2026, formalised by Wang.)

## 3. The precise gap

Question 3 asks for a prime $p$ and a start $a$ with $f(a,p)=\infty$. By compactness this is the same as $K_p\cap\mathbb Z_{>0}\neq\emptyset$ for some $p$. We know that $K_p$ has positive Haar measure for many odd $p$. A positive-measure set with empty interior can still miss every integer. Durfee and Wang both say that measure alone cannot settle a fixed start.

Durfee reduces the problem to one statement for $p=13$:

> **Missing Lemma (ML).** For every $t\ge8$ there is $H<13^t-1$ such that, for every unit $K' \bmod 13^{c}$ with $c=v_{13}((H-1)!)$, the subset sums of $y_i=\prod_{s=1}^{i}(13^tK'-(H-s))$, $0\le i<H$, cover $\mathbb Z/13^{t+c}$.

Write $y_i=\sigma_i+X\tau_i+O(X^2)$ with $X=13^tK'$. The leading term $\sigma_i=(-1)^i(H-1)!/(H-1-i)!$ does not depend on $K'$. The first-order term $\tau_i$ is an elementary symmetric function of $H-1,\dots,H-i$; equivalently, harmonic-type sums appear. This is the "universal linear configuration $A+cp^gB$" of [OBSTRUCTION.md](OBSTRUCTION.md) §5.

Both notes list constraints that any proof must respect:

* no residue-class criterion on $a$;
* no supremum over phases (the transfer constant is then $\ge1$);
* "lead-only" covering information cannot propagate from gate to gate.

## 4. Tools, ranked by how directly they address the gap

1. **Renormalisation through harmonic numbers** (Durfee's target T3). The claim to prove: if the states reachable at a level-$(j-1)$ gate fill a residue class mod $p^j$, then those at a level-$j$ gate fill one mod $p^{j+1}$. The step has to use the first-order term $N\sum_{u\in S}(-1)^uH_u/u!$.
   * *Relevant tools:* the $p$-adic theory of harmonic numbers. Boyd (1994) studied the sets $J_p=\{n:p\mid H_n\}$, which are finite for many $p$. Also Wolstenholme-type congruences, and recent work on $p$-adic valuations of harmonic sums (arXiv 2303.15010).
   * *Why it fits:* this is the only route that uses the information the constraints say is needed, namely the dependence on $K'$ through $\tau$.
2. **Uniform exponential-sum bound.** Prove $\sum_{\xi\ne0}\prod_i|\cos(\pi\xi y_i)|<1$ uniformly in $K'$, without a supremum over phases.
   * *Relevant tools:* Riesz products; the Fourier theory of digital functions with a carry property (Mauduit–Rivat type). The unit parts of $n!$ mod $p^k$ are $p$-automatic (Lipka, JTNB 2019; Sobolewski, Acta Arith. 2019).
   * *Why it is hard:* the known bounds for sums with factorials (Garaev–Luca–Shparlinski 2004–05) work modulo a prime and only on average. Nothing comparable is known modulo $p^k$ with $k$ growing.
3. **Self-similar induction carrying Fourier or multiplicity information** (Durfee's target T2). Show that one tail is full, e.g. $E_{13}=13\mathbb Z_{13}$, by an induction over scales.
   * *Relevant tools:* graph-directed self-similar sets in $\mathbb Z_p$, and transfer operators (Ruelle).
4. **Branching processes in a varying environment** (Kersting 2020; Kesten–Stigum; size-biasing).
   * *What they give:* the measure statements of §2.
   * *Limit:* by construction they cannot single out an integer start.
5. **Automata and decision procedures (Walnut).** These would settle "is there an integer in $K_p$" if $K_p$, or a large subset of it, were described by a Büchi automaton. Nothing suggests that it is.
6. **Hankel determinants and small values of Lagrange interpolants** (Davis/Codex).
   * *What they give:* elementary coverage modulo $p$ with very few elements, hence the fixed-start bounds of §2.
   * *Open question:* whether the method lifts to coverage modulo $p^{t+c}$ uniformly in $t$, as ML needs.

## 5. Sources

* Erdős problem 404 page and forum: https://www.erdosproblems.com/404, https://www.erdosproblems.com/forum/thread/404
* N. Durfee, AstroCat93/erdos-404-research (rounds 1–3, Oct 2026), `note.md`.
* E. C. Wang, Ethan-prog-netizen/erdos-404-progress (Lean, Parts I–XXII, last commit 28 Dec 2026).
* K. Kitamura, KitaKen1/erdos-404-odd-prime-landscape (July 2026), plus the $p=2$ material cited by Durfee.
* J. Branch, oakplank/mathematics, `erdos/404`. We could not read it: the fetch service was refused by the site.
* I. O. Bado, *Automatic p-adic lifting and exact values for factorial subsums*, Int. J. Adv. Math. Sci. 12(2) (2026), 127–136, doi:10.14419/n7vecj22.
* E. Lipka, *Automaticity of the sequence of the last nonzero digits of n! in a fixed base*, JTNB 31 (2019).
* M. Z. Garaev, F. Luca, I. E. Shparlinski, *Exponential sums and congruences with factorials*, J. reine angew. Math. (2005).
* D. W. Boyd, *A p-adic study of the partial sums of the harmonic series*, Experiment. Math. 3 (1994).
