# Erdős #404: what is missing for a proof

**Mateo Cebrián Fraile** · 28 December 2026 · Analysis of the gap. No claim of a solution.

By [REDUCTION.md](REDUCTION.md), part 2 holds for a prime $p$ as soon as one starting point $a$ can be steered through every gate. The data in [EVIDENCE.md](EVIDENCE.md) show that this happens easily for $p=3,5,7$. This note explains why the known tools nonetheless stop at the first deep gate, and states the missing input.

## 1. Robust arguments only control attained levels

Bado's lifting theorem uses one fact: the $p$ unit parts of a layer are nonzero modulo $p$, and any $p-1$ nonzero elements of $\mathbb F_p$ have subset sums covering $\mathbb F_p$. The same robustness underlies Cauchy–Davenport, Chowla and Kneser. Each layer then fixes the digit at its own level.

A gate of depth $s\ge2$ has $s-1$ skipped levels, at which no factorial has its leading digit. Those digits can only come from carries out of lower layers. The following toy example shows that the robust hypotheses say nothing about such carries.

**Toy example.** Replace every normalised element of a runway of $w$ layers by an integer in $[1,B]$ that is prime to $p$. Each layer still covers $\mathbb F_p$ at its own level. The total of any subset is an integer of size at most $Bpw\,p^{\Lambda}$, where $\Lambda$ is the level of the last layer. For $s>\log_p(Bpw)+O(1)$ these totals cannot meet every residue class modulo $p^{\Lambda+s}$ required at the gate.

So any proof must use arithmetic information about the higher $p$-adic digits of the unit parts of $n!$. Robust additive combinatorics cannot supply it. Chowla and Kneser give linear growth of the sumset, which would need a runway of about $p^s$ layers, while gates of depth $s$ recur every $p^{s-1}$ layers.

## 2. What the data say the truth is

Let $F_{N,D}$ be the set of subset sums of $\{n!/p^{v(N!)}:N\le n<D\}$ modulo $p^{v(D!)-v(N!)}$. For $p=3$ and $N=81$ the proportion of residues covered is exactly $79/81$ at $D=90$. It stays exactly $79/81$ at every block boundary up to $D=117$, through the gates of depth $2,2,3,2$ at $90,99,108,117$. Equal proportions mean that $F_{N,D}$ is the full preimage of the same $79$ classes modulo $3^4$. In other words, after the first deep gate no further residue is ever lost. Similar plateaus appear for every starting point we tried ([logs/coverage_p3.log](logs/coverage_p3.log)).

This is what independent, uniformly distributed carries would give. After a few layers each residue class has an exponentially large number of representatives, so the fibres over present classes are full to far more digits than any later gate requires.

## 3. Statements that would finish the proof

Either of the following, for a single odd prime, would answer part 2 in the affirmative. Each is supported by the data and neither is proved.

**Conjecture A (plateau).** There are $N$, $c$ and a nonempty $A\subset\mathbb Z/p^c$ such that, for every block boundary $D$ beyond some $D_0$, $F_{N,D}$ is the full preimage of $A$. Then $M(a,p)=\infty$ for every $a<N$ whose normalised residue at $N$ lies in $A$. That condition is a finite check.

**Conjecture B (equidistribution of carries).** For the layers in a runway of length $Cs$ below any gate of depth $s$, the joint distribution modulo $p^s$ of the skipped digits, over the choices that fix the attained digits, is close to uniform.

Conjecture B would follow from a power saving in exponential sums of the shape $\sum_{X}e\big(h\sum_{n\in X}n!/p^k\big)$ over subsets of a runway. Because the problem fixes $p$ and lets $k$ grow, $p$-adic analytic properties of Morita's $\Gamma_p$ are the natural tool. We have not found such an estimate.

A rough count of the needed saving. The factor of an element is $|1+e(\theta)|=2|\cos\pi\theta|$. About $(p-1)k$ factorials have valuation below $k$, and there are $p^k$ characters of level $k$.
* For a single typical character the relevant average is the geometric mean of $2|\cos\pi\theta|$, which is $1$. The saving $2^{(p-1)k}$ beats $p^k$ exactly when $(p-1)\log2>\log p$, the threshold of the branching heuristic: every odd $p$, with equality for $p=2$.
* The simplest rigorous route adds absolute values over all characters (the $L^1$ bound). There the relevant average is the arithmetic mean of $|\cos\pi\theta|$, which is $2/\pi$. This needs $(p-1)\log(\pi/2)>\log p$, so $p\ge5$.

[FOURIER.md](FOURIER.md) turns the $L^1$ route into a proved criterion. Its hypothesis holds numerically with a wide margin for $p\ge11$. The saving has to come from the phases at the deep levels, which is where nothing is proved.

## 4. Barriers found while trying to prove the target bound (28 December 2026)

The following routes were tried and fail for identifiable reasons. They are recorded so that future attempts can avoid them.

**Greedy rules.** Choosing in each block the first admissible subset in a fixed order, with no backtracking, fails every time just below a deep gate. For $p=3$ it gets stuck at $n=15$ or $n=24$. For $p=5$ it reaches $n=245$ at best. For $p=11$ it gets stuck at $n=1320$, one block below $11^3$ ([greedy/greedy.py](greedy/greedy.py)). Some lookahead is therefore necessary, so there is no simple invariant of a greedy rule to prove.

**Finite checks.** Before a gate of depth $s$, about $s/(p\log_p2-1)$ blocks of runway are needed. Their configuration modulo the required precision depends on about that many further digits of the cofactor $D/p^s$. The frozen structure of Lemma 4 in [REDUCTION.md](REDUCTION.md) covers only the last block to full precision. So no finite list of configurations handles all depths.

**Independence budget.** Exact independence is available. Conditionally on the base-$p$ digits of a character below position $d$, the digits in $[d',d)$ of $w\,u_n \bmod p^{d}$ are uniform for every unit $u_n$. Phases of elements whose digit windows are disjoint are therefore independent. But each element then consumes at least one full $p$-adic digit, worth $\log p$, and returns a saving of at most $\log(\pi/2)\approx0.45$. Independence of disjoint windows can therefore never give $S_k\to0$. The observed decay uses the $p$ elements of a block sharing a single fresh digit, with offsets fixed by lower digits that behave randomly. Some pseudo-randomness statement for the higher digits of factorial unit parts is unavoidable.

**Positive measure is not enough.** With $\cos^2$ in place of $|\cos|$, the same expansion bounds the proportion of residues modulo $p^H$ missed by the sums from $n>a$ by $\sum_kS^{(2)}_k(a,p)$. For $a=1$ the computed values ([logs/sk2.log](logs/sk2.log)) give $\sum_{k\le13}\approx0.99$ for $p=3$, $0.12$ for $p=5$ and $0.0031$ for $p=11$. If such a series converges, the set of all infinite sums has positive Haar measure. But a positive-measure set need not contain the specific point $-a!$. A pigeonhole over starting points only gives $M(a,p)\ge v_p(N!)+O(N)$ for some $a<N$, not an infinite value.

**Fourier mass of digit products.** Up to an error of order $1/n$, $|\cos\pi\{n!\Omega\}|$ depends only on one factorial-base digit of $\Omega$. The sum over the $p^k$-torsion points then becomes a sum over a subgroup of $\mathbb Z/N!$ of a product of one-digit functions. Its Fourier transform factorises over the digits. But a nonnegative majorant $g\ge|\cos\pi t|$ has Fourier mass at least $\max g/\operatorname{mean}g\ge\pi/2$ per digit. Bounding the non-principal terms in absolute value therefore costs about $(\pi/2)^{(p-1)k}/p^k$ relative to the main term, which grows for every $p\ge5$. Meanwhile the main term $p^k(2/\pi)^{(p-1)k}$ grows for $p=3$. No prime makes both small, so any proof must exploit cancellation among the non-principal terms.

**Exact toggles.** Swapping $jp$ for $jp+1$ inside a block changes the sum by exactly $(jp)!\,jp$, one level above the block, or $1+v_p(j)$ levels above. The last block below a gate at $D$ therefore controls exactly the first skipped digit. A toggle landing on the $i$-th skipped digit would need a block $D/p-\delta$ with $v_p(D/p-\delta)\ge\delta p/(p-1)$, which is impossible. Within the last block, the frozen values $Q_r=\prod_{i\le r}(i-p)$ are integers, so differences of subset sums give exact control of skipped digits up to about $\log_p((p-1)!)\approx p$ levels. But there are only $2^p$ of them, so gates deeper than $p\log_p2$ still need carries from below.

**Pointwise data.** The bound $S_k\le p^k\max_w\prod_n|\cos(\pi wn!/p^k)|$ would suffice if the maximum were small enough. For $a=1$ ([logs/linf.log](logs/linf.log)), $p^k\max_w$ is at most $0.41$ for $p=11$ and $k\le9$, and at most $0.10$ for $p=13$ and $k\le7$, falling to about $10^{-3}$ for $p=13$, $k=4,\dots,7$. In the worst characters for $p=11$, $k=6$, every block contributes a factor between $0.03$ and $0.43$. No block is close to aligned. A proof that no character is aligned on a positive proportion of blocks would give Theorem 1 of [FOURIER.md](FOURIER.md) for $p\ge13$.

## 5. Why the deep gates are as hard as the problem itself (28 December 2026, late)

**A cap on robust methods.** Iterating Kneser's theorem fibre by fibre along the $p$-adic digits gives an exact limit. Let the last block below a gate of depth $g$ have $c$ distinct subset sums modulo $p^g$. Then any runway, however long, crosses from every incoming state when $c+2^p/(p-1)\ge p^g$, and the additive growth that Kneser provides never does better. So robust arguments handle gates of depth up to about $h_0(p)\approx p\log_p2$ and no further. Examples: $h_0=3$ for $p=13$, and $h_0\approx 7$ for $p=31$. The difficulty is therefore concentrated at multiples of $p^{h_0+1}$, which are rare but of unbounded depth.

**The configuration before a deep gate is universal and linear in the cofactor.** Let $D=cp^g$ with $p\nmid c$, and take a runway of $w\le g$ blocks below $D$. Modulo $p^{g+w}$ every runway element has the form $A+cp^gB$. Here $A=\prod_{t\le r}(t-(i+1)p)$ is an integer and $B$ is a $p$-adic number, and both are independent of $g$ and $c$. The second-order terms vanish because $2g\ge g+w$. So crossing every deep gate amounts to a covering property of one universal family: subset sums of the frozen values, which after normalisation are the reciprocal factorials $(-1)^{m-1}/(m-1)!$, perturbed linearly in $cp^g$.

**Reflection is an involution.** After multiplying by $(pw-1)!$, that universal family is the sequence of falling products $(pw-1)!/(m-1)!$. Its covering requirement is exactly $g$ digits beyond its highest-valuation element, that is a gate of depth $g$ at the top of the mirrored sequence. The reflection $n\mapsto D-1-n$ therefore maps the depth-$g$ crossing problem to a depth-$g$ crossing problem. Only the internal gates get shallower, of depth about $\log_p g$. No induction on depth is available.

**Consequence.** Any proof of part 2 must contain a non-robust statement about the higher $p$-adic digits of subset sums of factorials, or equivalently of reciprocal factorials. Such a statement is at least as strong as the plateau of Conjecture A for one prime. The numerical evidence for it is strong ([EVIDENCE.md](EVIDENCE.md), [FOURIER.md](FOURIER.md)). We found no route to it with existing tools. A large-deviation count shows that the pointwise form needs $p\ge13$. The rate function of $\log|\cos\pi\theta|$ at $\log p/(p-1)$ is $\approx0.227<0.240$ for $p=11$ but $\approx0.268>0.214$ for $p=13$. The summed form of [FOURIER.md](FOURIER.md) needs $p\ge5$.

## 6. What exact finite checks add (28 December 2026, night)

Robust methods stop at depth $h_0(13)=3$ (Section 5). Exact coverage computations go further. For $p=13$, every gate of depth at most 7 is passed from every incoming state by a runway of at most three blocks ([RUNWAY.md](RUNWAY.md)). This is a non-robust statement of the kind Section 5 asks for, but only up to a fixed depth. The runway must grow like $0.4(g-1)$ blocks, the memory like $13^{w-1+g}$ bits, and the limiting configuration is the reflected problem. So the gap for $p=13$ is now exactly this: crossing gates of depth at least 8. That is the same as the reflected covering problem for signed sums of reciprocal factorials, at precision $13^8$ and beyond.
