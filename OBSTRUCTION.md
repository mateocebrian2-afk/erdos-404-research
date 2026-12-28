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

A rough count of the needed saving: the factor of an element is $|1+e(\theta)|=2|\cos\pi\theta|$, whose geometric mean over uniform $\theta$ is $1$. About $(p-1)k$ factorials have valuation below $k$, so equidistributed phases would save $2^{(p-1)k}$ against $p^k$ characters of level $k$. This works exactly when $(p-1)\log2>\log p$, that is for every odd $p$, with equality for $p=2$. It is the same threshold as the branching heuristic. The saving has to come from the phases at the deep levels, which is where nothing is known.
