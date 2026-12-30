# Erdős #404, part 2: reduction to one decoupling inequality

**Mateo Cebrián Fraile** · 29 December 2026 · A self-contained summary of [FOURIER.md](FOURIER.md), [DEPTH.md](DEPTH.md) and [LITERATURE.md](LITERATURE.md). Everything marked *proved* is proved, with computer verification in floating point where stated. Part 2 remains open.

## 1. Setting

For a prime $p$, let $E_k=\{n\ge2:\ v_p(n!)<k\}$ and
$$S_k(p)=\sum_{w\in(\mathbb Z/p^k)^\times}\ \prod_{n\in E_k}\Big|\cos\frac{\pi\,w\,n!}{p^k}\Big|.$$

**Fourier criterion** ([FOURIER.md](FOURIER.md), Theorem 1; *proved*). If $\sum_{k\ge1}S_k(p)<1$, then every $p$-adic integer is a sum of distinct factorials $n!$ with $n\ge2$. In particular part 2 holds for $p$.

**Levels.** Group the factors by $v=v_p(n!)$. Each level is a block of $p$ consecutive $n$ starting at a multiple of $p$; the first block, $n=2,\dots,p-1$, is the only partial one. A block's product $\beta_v$ depends only on $w \bmod p^{k-v}$. The precision $j=k-v$ is the number of $p$-adic digits of $w$ that the level sees. A gate is a level with no factorial; for the levels relevant here there is one every $p+1$ levels. Write $m(v)$ for the mean of $\beta_v$ over the units, and $S_k=\varphi(p^k)\,\mathbb E[\prod_v\beta_v]$.

## 2. What is proved

**Lemma B (block means; *proved* for $p=13,17,19$).** For every block start $n_0\equiv0\pmod p$ and every precision $j$, we have $m_j(n_0)\le A_j(2/\pi)^p$, with

| $p$ | $A_1$ | $A_2$ | $A_3$ | $A_4$ | $A_5$ | $A_6$ | $A_{\ge7}$ |
|---|---|---|---|---|---|---|---|
| 13 | 0.2303 | 1.7497 | 1.3983 | 1.3090 | 1.3168 | 1.5956 | 1.5956 |
| 17 | 0.2008 | 1.8156 | 1.6777 | 1.3352 | 3.1702 | 3.1702 | 3.1702 |
| 19 | 0.1801 | 2.4958 | 1.6743 | 1.5654 | 1.5323 | 1.5365 | 1.7400 |

How the constants were obtained:

* **Small $j$.** These constants are exact maxima over every block start; the mean depends only on $n_0 \bmod p^j$.
* **Large $j$.** These follow from a monotone bound. All Fourier coefficients involved are positive, and the relation sets are nested. So $R_j(n_0)=p^{-(j-1)}\sum_{t\bmod p^{j-1}}\prod_r\big(2-\tfrac\pi2|\sin(\pi tP_r/p^{j-1})|\big)$ bounds $m_j(n_0)/(2/\pi)^p$ and does not increase with $j$.
* **$p=19$.** A branch-and-bound over block starts was used ([DEPTH.md §7](DEPTH.md)).

**Theorem (conditional on decoupling alone; *proved*).** Suppose that for every $k\ge k_0$
$$\textbf{D}(C):\qquad \mathbb E\Big[\prod_v\beta_v\Big]\le\prod_v C\,m(v).$$
Then $\sum_kS_k(p)<1$, and part 2 holds, whenever $C\le C^{**}(p)$:

| $p$ | 13 | 17 | 19 |
|---|---|---|---|
| $k_0$ | 8 | 7 | 7 |
| $C^{**}(p)$ | 10.9 | 27.3 | 102.7 |
| observed $\max_k S_k/(\varphi(p^k)\prod_vm(v))$, all levels together | 5.8 | 24.3 | 1.8 |
| observed largest per-level constant $c_j$ (§5) | 3.0 | 2.9 | 1.9 |

The observed values cover $k\le8$ ($p=13$) and $k\le7$ ($p=17,19$), where every $S_k$ is now computed exactly. The first observed row is a total over all levels; the second is the per-level quantity that D($C$) bounds. For $p=19$ the ceiling of the method, even if every block mean were exactly $(2/\pi)^{19}$, is 164.

**Counting form** ([DEPTH.md §6](DEPTH.md); the inequality is *proved*). For any $\tau$, $S_k\le\sum_T\tau^{L-|T|}N_T$. Here $L$ is the number of levels and $N_T$ is the number of characters with $\beta_v>\tau$ at every level $v\in T$. Superlevel events that are sub-independent up to a constant $K$ per level would suffice, with $K\approx2.3$ for $p=13$, $6.3$ for $p=17$ and $10$ for $p=19$ (independent-phase model).

**Rigorous level-by-level bound** ([DEPTH.md §3](DEPTH.md)). Summing out one digit at a time with the worst fibre sum of each level proves $S_8(1,13)\le9.8\cdot10^{-6}$. The exact value, $5.65\cdot10^{-13}$, is now known (§5); §3 below explains why this route cannot go further.

## 3. A barrier (*proved*)

Write $S_k=\varphi(p^k)\,\mathbb E[\prod_v\beta_v]$ and remove the digits of $w$ from the finest. Removing digit $j$ multiplies the running mean by the conditional mean, given the coarser digits, of the level of precision $j$; at a gate the factor is exactly $1$. Call a bound **prefix-uniform** at a level if it replaces that conditional mean by its supremum over prefixes. After Hölder's inequality over $G$ interleaved classes of levels, the analogue replaces $\mathbb E[\beta_v^G\mid\text{prefix}]^{1/G}$, over the $G$ digits that no other level of the class uses, by its supremum. The chaining of [DEPTH.md §3](DEPTH.md) and Hölder over classes are of this kind, whatever bound (Lemma B or another) is then used inside the fibre. Let $F_v$ be the factor such a bound charges to level $v$.

**Proposition.** Let a level have block start $n_0$ (for the first block $n_0=0$), $P_{\max}=\prod_{s=1}^{p-1}(n_0+s)$ and precision $j$, and put $\delta_v=P_{\max}/p^j$. If $\delta_v\le\frac12$, then in both schemes $F_v\ge\cos(\pi\delta_v)^p/p$.

*Proof.* Let $u$ be the unit part of $n_0!$. The factorials of the block are $n_0!\,P_r$ with $P_r=\prod_{s\le r}(n_0+s)\le P_{\max}$, so their phases are $w\,u\,P_r/p^j$. Take $w$ with $w\,u\equiv1\pmod{p^j}$: every phase lies in $[0,\delta_v]$ mod 1, so $\beta_v(w)\ge\cos(\pi\delta_v)^p$. The prefix class of $w$ has $p$ elements (chaining) or $p^G$ elements (Hölder), all with $\beta_v\ge0$. So the class mean of $\beta_v$, or of $\beta_v^G$ after taking the $G$-th root, is at least $\cos(\pi\delta_v)^p/p$. ∎

**Corollary 1 (per level).** Lemma B gives $m(v)\le A_{\ge7}(2/\pi)^p$ for the full blocks concerned, since $\delta_v\le0.05$ forces $j\ge9$. So a full block with $\delta_v\le0.05$ receives a constant $F_v/m(v)$ of at least $\cos(\pi/20)^p(\pi/2)^p/(p\,A_{\ge7})$. That is $14.5$ for $p=13$, $32.4$ for $p=17$ and $127.3$ for $p=19$, each above $C^{**}=10.9$, $27.3$, $102.7$. As $\delta_v\to0$ the forced constant tends to $(\pi/2)^p/(p\,A_{\ge7})$, which is $17.1$, $40.0$ and $161$. Going from a level to the next finer one divides $\delta_v$ by at least $p$, so every level except the coarsest $(p-1)\log_p(p(k+1))+2$ has $\delta_v\le0.05$.

**Corollary 2 (the bound diverges).** Suppose a bound for $S_k$ is prefix-uniform at every level with $\delta_v\le0.05$ and treats the coarser levels in any valid way. Then it is at least
$$(1-1/p)\;c_p\;p^{\,g_k}\;(p\,2^{-p})^{L_k},$$
where:

* $c_p=\exp\!\big(-\pi^2p^3/(400(p^2-1))\big)$ bounds $\prod\cos(\pi\delta_v)^p$ from below, because the $\delta_v$ decrease geometrically;
* $g_k$, the number of gates among the fine levels, grows linearly in $k$ (about one gate per $p$ to $p+1$ levels);
* $L_k=O(p\log k)$ is the number of coarse levels.

The factor $2^{-p}$ per coarse level comes from Jensen's inequality: for odd $q$, the mean of $\log|\cos(\pi aw/q)|$ over units $w$ equals $-\log2$ exactly. The bound therefore grows exponentially in $k$, and no prefix-uniform argument (Hölder over classes included) can give $\sum_kS_k<1$.

**Corollary 3 (groups of levels).** Chaining several consecutive levels at once does lower the cost, but bounded groups still diverge. Partition the fine digits into groups of at most $g$ consecutive digits, and take for each group the supremum over prefixes of its conditional mean. Let the group's finest level be $f$, and choose $w^*$ with $w^*u_f\equiv1\pmod{p^{j_f}}$.

* **Joint alignment.** For a coarser level $v$ of the group, $w^*u_v\equiv Q_v\pmod{p^{j_v}}$, where $Q_v$ is the unit part of $\prod_{n_0(f)<n\le n_0(v)}n$, an integer. So all the group's phases are at most $\delta_G=\max_v Q_vP_{\max}(v)/p^{j_v}$ at once.
* **Neighbours.** The $p-1$ points that differ from $w^*$ only in the group's finest digit leave every coarser level of the group unchanged. They shift the finest level's phases by $d\,u_fP_r/p$ plus at most $\delta_G$, and $P_r\equiv r!\pmod p$.

The group's fibre sum is therefore at least $\cos(\pi\delta_G)^{pg}\,(1+\kappa_p(\delta_G))$. Here
$$\kappa_p(\epsilon)=\sum_{e=1}^{p-1}\prod_{r=0}^{p-1}\big(|\cos(\pi e\,r!/p)|-\pi\epsilon\big)_+,\qquad \kappa_p(0)=\kappa_p .$$
The values are $\kappa_{13}=0.0078$, $\kappa_{17}=0.0015$, $\kappa_{19}=0.00061$, $\kappa_{23}=1.7\cdot10^{-4}$, $\kappa_{29}=1.7\cdot10^{-5}$ and $\kappa_{41}=3.6\cdot10^{-10}$. This is the limiting worst-fibre excess of [DEPTH.md §3](DEPTH.md). If the finest level is the first block, $\kappa_p$ is replaced by the larger $S_1(p)$; if the group's finest digit is a gate, the fibre sum is at least $p$ times as large. All but $O(gp\log k)$ fine digits lie in groups with $\delta_G\le\epsilon$. As in Corollary 2, the bound is then at least a constant times $(1+\kappa_p-o(1))^{(k-O(gp\log k))/g}\,(p\,2^{-p})^{O(gp\log k)}$, which grows exponentially in $k$.

A check with exact integer residues ($p=13$, $k=45$; [logs/group_fibre_p13.log](logs/group_fibre_p13.log)) confirms the mechanism. At the jointly aligned character, the fibre sum of a group is $1$ plus about the excess of its finest level alone:

| levels in the group | 0 | 1 | 2, 1 | 1, 0 | 2, 1, 0 |
|---|---|---|---|---|---|
| fibre sum | 1.01455 | 1.00780 | 1.00930 | 1.01513 | 1.01541 |
| product of the single-level values | 1.01455 | 1.00780 | 1.01565 | 1.02246 | 1.03043 |

So grouping divides the exponential rate by the group size, from $\kappa_p$ per level to about $\kappa_p/g$, but does not remove it. To get $\sum_kS_k<1$ this way, groups would need about $\kappa_pk/\log k$ levels: a proof has to treat a growing number of levels jointly.

The characters responsible are rare. At level $v$, those whose phases all lie within $\epsilon$ of an integer make up a proportion of about $2\epsilon/P_{\max}$, roughly $((p-1)v)^{-(p-1)}$. A proof must use that rarity, which is a statement about a measure and not about a supremum.

## 4. The open step, stated as Fourier decay (heuristic)

This section is a reformulation that guides the search for a proof; it is not used anywhere above.

Order the levels from coarse to fine. Let $\Phi_j(w)$ be the product over the levels of precision at most $j$; it is a function of $w \bmod p^j$, with total mass $M_j$. Then
$$\frac{M_{j+1}}{M_j}=\frac{\sum_{w'}\Phi_j(w')\,\Psi_{j+1}(w')}{\sum_{w'}\Phi_j(w')},$$
where $\Psi_{j+1}$ is the fibre sum of the next level. Its largest values come from near-aligned prefixes (§3), which form the dilated interval $\{w':\ w'u\equiv m\ (\mathrm{mod}\ p^j),\ |m|\le H\}$. So, heuristically, D($C$) asks that the measure $\Phi_j/M_j$ give that dilated interval at most $C$ times its share of the units. In Fourier terms, this says that the twisted sums $\sum_w\Phi_j(w)\,e(-\xi w/p^j)$ are small compared with $M_j$ at the frequencies $\xi=u\,t$ with $|t|\lesssim p^j/H$. It is a Fourier-decay property of a multiplicative cascade on the $p$-adic tree, whose multipliers are the unit parts of factorials.

Possible tools, none tried yet:

1. Sum-product and multiplicative exponential-sum estimates in $\mathbb Z/p^n\mathbb Z$ with $p$ fixed (Bourgain and successors).
2. Erdős–Kahane-type arguments for the Fourier decay of Riesz products and self-similar measures.
3. **Averaging over primes.** Part 2 needs a single prime, the residues of $n! \bmod p^k$ for different $p$ are unrelated, and the tolerated constant grows like $1/(p(2/\pi)^p)$. An average of $\sum_kS_k(p)$ over $p$ in a dyadic range would suffice.

## 5. Measured per-level constants

Order the levels by precision. Let $M_j$ be the sum over units mod $p^j$ of the product of the levels of precision at most $j$, so that $M_k=S_k$. The exact per-level constant is $c_j=M_j/(p\,m_j\,M_{j-1})$, with $c_1=1$. Then $\prod_jc_j=S_k/(\varphi(p^k)\prod_vm(v))$, and $c_j\le C$ for every $j$ implies D($C$) at that $k$. All of these were computed exactly, in about five minutes ([fourier/percond.c](fourier/percond.c); [logs/per_level_constants.log](logs/per_level_constants.log)):

| $p$ | $k$ | levels with $j\ge2$ | largest $c_j$ | largest $c_j$ at the finest level | total ratio |
|---|---|---|---|---|---|
| 13 | 1–8 | 28 | 3.00 ($k=3$, $j=2$) | 1.93 | 0.31–5.79 |
| 17 | 1–7 | 21 | 2.88 ($k=7$, $j=4$) | 1.39 | 0.22–24.3 |
| 19 | 1–7 | 21 | 1.87 ($k=5$, $j=2$) | 1.82 | 0.24–1.82 |

**New exact sums.**

* $S_8(1,13)=5.6549\cdot10^{-13}$, against the earlier rigorous bound $9.8\cdot10^{-6}$.
* $S_7(1,17)=4.5981\cdot10^{-14}$, checked in double precision.
* $S_7(1,19)=6.3663\cdot10^{-19}$.

The partial sums are $0.0154084$, $0.0020967$ and $0.0011594$. $C^{**}$ does not change, because it is set by the tail.

**An outlier.** $S_7(1,17)$ exceeds $S_6(1,17)$, and its ratio to the independent model jumps to 24.3. The cause is a handful of characters:

* The pair $\pm w_0$, with $w_0=137\,926\,191$, carries 27% of the sum.
* The 24 largest terms carry 75% ([logs/top_terms_p17_k7.log](logs/top_terms_p17_k7.log)).
* These characters are above average at all seven levels at once, with $\beta_v/m(v)$ between 5.8 and 69.

So the excess is not one aligned level. It is a mild coincidence at every level simultaneously, which is exactly what D($C$) must control. Spread over the levels, it never pushes a per-level constant above 2.9.

**Reading.** All 70 levels computed have $c_j\le3.0$. So D(3) holds at every $k$ computed, while the conditional theorem needs only 10.9, 27.3 and 102.7. At the finest level, the first block, the constant stays below 2. This is evidence, not proof: by §3, no argument through suprema over prefixes can establish it.

## 6. A route that survives the barrier: the joint worst case

**Identity (*proved*).** Fix $J<k$. The levels of precision at most $J$ (the coarse levels) depend only on $w\bmod p^J$. So
$$S_k=\sum_{x\in(\mathbb Z/p^J)^\times}\Big(\prod_{\text{coarse}}\beta_v(x)\Big)F_{k,J}(x)\;\le\;T_J(k)\cdot\sup_xF_{k,J}(x).$$
Here:

* $F_{k,J}(x)$ is the sum over all extensions $w\equiv x$ of the product of the fine levels;
* $T_J(k)$ is the coarse sum, over $p^J$ characters and the top $J$ levels only.

The supremum is taken once, over the fine levels together, not level by level. §3 does not apply to it. In the fine regime the jointly aligned character still forces $\sup F\ge\prod\cos(\pi\delta_v)^p\approx1$. But that is a constant, not something growing with $k$.

**Data (exact).** For $p=5$ and $p=7$, the joint worst case over all unit prefixes is computable exhaustively up to 5 or 6 levels ([fourier/nestsup.c](fourier/nestsup.c); [logs/joint_worst_case.log](logs/joint_worst_case.log)). It falls as levels are added, and it falls through a gate as well. Chaining instead grows:

| $p$, $k$ | levels together | joint worst case | product of single-level worst cases |
|---|---|---|---|
| 7, 10 | 1, 2, 3, 4, 5 | 1.41, 1.50, 0.80, 0.31, 0.074 | 1.41, 1.79, 2.24, 2.84, 3.16 |
| 5, 12 | 1, …, 5, then a gate | 1.68, 2.06, 1.98, 1.28, 0.77, 1.31 | 1.68, 2.19, 3.03, 4.18, 5.74, 28.7 |

These primes do not reach the regime that matters, where several fine levels can be aligned together. For $p\ge11$ that regime needs precisions beyond exhaustive computation.

**Conjecture G.** For each $p\ge11$ there is $M_p$ such that $\sup_xF_{k,J}(x)\le M_p$ for all $k$ and $J$. A polynomial bound $C_pk^{c_p}$ would suffice equally well.

An earlier version of this file called G false. That was a mistake. The counterexamples of §7 are runs that do not contain the finest level. In $F_{k,J}$, the finer levels below such a run are summed as well, at characters where they are not aligned. What §7 does refute is the analogous bound uniform over all starts. §8 gives a rigorous upper bound for $\sup F$.

**Consequence.** Choose $J(k)\approx(1-\varepsilon)(p-1)\log_p(pk)$, so that the coarse levels, whose blocks start near $pk$, generically cannot align at their precisions. Then $S_k\le M_p\,T_{J(k)}(k)$. Heuristically $T_{J}\approx(p\,(2/\pi)^p)^{J}$, which decays like $k^{-c}$ with $c\approx15$ for $p=13$. Conjecture G plus a bound of that kind for $T_J$ would give $\sum_kS_k<\infty$. §11 shows that G itself follows from bounds of the same kind for majorant windows, so only the window bounds are needed. With explicit constants and the exact sums for small $k$ (§5), it would give $\sum_kS_k<1$, which is part 2.

**Why G is plausible (the mechanism, *proved* in this form).** Let $w^*$ be jointly aligned for a run of levels $f\le v\le a$, with $|w^*u_v \bmod p^{j_a}|<p^{j_a-1}/2$. A sibling $w'$ agrees with $w^*$ below digit $j_a$ and differs at digit $j_a$. Then $w'u_v\equiv w^*u_v+d\,u_vp^{j_a-1}\pmod{p^{j_a}}$ with $d\not\equiv0$. So no descendant of the sibling is aligned, at that threshold, for any level of the run: at most one branch of the tree stays aligned along a run. The siblings' subtrees carry only partial alignments, which is what the computed group fibre sums show (§3, Corollary 3). Turning this into a bound uniform in the number of levels is the open step. It is a statement about one prefix's tree rather than about the global sum, and that is why it might be within reach.

## 7. Self-similarity: at the aligned character, the fine part is a partial Fourier sum

For a start $a$, write $T_L(a)=1+\sum_{i\le L}S_i(a,p)$, where $S_i(a,p)$ is built from the factorials $n!/(a+1)!$ with $n>a$, units and valuations taken relative to $(a+1)!$. Summing over all characters mod $p^L$, units or not, gives exactly $T_L$: the character $0$ contributes $1$, and those of valuation $L-i$ contribute $S_i$.

**Alignment identity (*proved*).** Let a run of consecutive levels $f\le v\le a$ (gates allowed) be jointly aligned at $w^*$, with every phase at most $\delta$, and let $L$ be the number of its digits. Then the fibre sum over the run's digits satisfies
$$\big|F(w^*)-T_L\big(n_0(f)-1\big)\big|\le\pi\,\delta\,N\,p^L ,$$
where $N$ is the number of factorials in the run.

*Proof.* Write $w=w^*+p^{j_a-1}t$ with $t$ mod $p^L$. The phase of the factor $n=n_0(v)+r$ is $w^*u_vP_r/p^{j_v}+t\,u_vP_r/p^{m_v}$, with $m_v=j_v-j_a+1$, and the first term is at most $\delta$. Replace $t$ by $t\,u_f^{-1}$. Then $u_vP_r/u_f$ is the unit part of $n!/n_0(f)!$, and $L-m_v$ is its relative valuation. So the $\delta$-free product, summed over all $t$, is $T_L(n_0(f)-1)$, and each factor moves by at most $\pi\delta$. ∎

**Check.** With exact integer residues ($p=13$; [logs/group_fibre_p13.log](logs/group_fibre_p13.log)) and independent Fourier sums ([fourier/tsum.c](fourier/tsum.c)):

| run (finest block start) | aligned fibre sum | $T_L$ of the shifted start |
|---|---|---|
| levels 1 ($n_0=13$) | 1.007795 | $T_1(12)=1.007795$ |
| levels 2, 1 | 1.009295 | $T_2(12)=1.009295$ |
| levels 3, 2, 1 | 1.009299 | $T_3(12)=1.009299$ |
| levels 3, 2 ($n_0=26$) | 1.008046 | $T_2(25)=1.008046$ |
| levels 1, 0 (first block) | 1.015131 | $T_2(1)=1+S_1+S_2=1.015131$ |
| levels 2, 1, 0 | 1.015408 | $T_3(1)=1.015408$ |

**Consequences.**

1. **The barrier's excess is a Fourier sum.** $\kappa_p=S_1(a,p)$ for every $a\equiv-1\pmod p$, and the group values of §3 are the partial sums $T_L$ of shifted starts.
2. **Renormalization inequality.** The coarse sum of §6 is exactly $S_J(a')$, where $a'+1$ is the block start of the top $J$ levels, because a common unit factor can be absorbed into the character. Hence
$$S_k(a,p)\le S_J(a',p)\cdot\sup_xF_{k,J}(x),\qquad \sup_xF_{k,J}(x)\ge T_L\big(n_0(f)-1\big)-o(1)$$
for every jointly alignable run inside the fine part. The problem at depth $k$ is bounded by the same problem at depth $J$ for another start, times a worst case that is itself a partial Fourier sum of a third start. This is the Fourier-side form of the "reflected problem" that limits the runway method.
3. **No bound uniform over starts.** A run whose finest block sits just below a gate of depth $g$ gives $T\approx(2/\pi)^pp^g$. Computed for $p=13$ ([logs/partial_sums_shifted_starts_p13.log](logs/partial_sums_shifted_starts_p13.log)):

| depth $g$ of the gate right after the first block | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| $T_L$ (range over the starts computed) | 1.0079–1.25, up to 46 just below a deeper gate (item 4) | 1.507–1.510 | 7.37 | 97.7 | 1237 | 15972 |

So the partial sums $T_L(a)$ are not bounded uniformly over starts $a\equiv-1\pmod p$. This does not refute Conjecture G for the fine part of $S_k(1)$. There, a run just below a deep gate is not the finest part of the fine levels, and the finer levels below it are summed at characters where they are not aligned. An earlier version of this section drew the wrong conclusion here.

4. **Which starts are bad.** Across the 400 block starts $n_0=13m$, $m\le400$, $T_5$ stays below $1.25$ unless a deep gate lies within a few blocks above $n_0$. The excess then decays by about $(2/\pi)^{13}$ per intervening block: for example $46$ two blocks below a depth-6 gate. These are exactly the starts whose own Fourier criterion fails, consistent with the published fact that $K_p$ is nowhere dense ([PRIOR_WORK.md](PRIOR_WORK.md)).

## 8. Twist control by a positive-definite majorant, and a probabilistic form

Let
$$M(\theta)=\tfrac12\big(1+\cos^2\pi\theta\big)=\tfrac34+\tfrac18\big(e(\theta)+e(-\theta)\big).$$
Then:

* $M\ge|\cos\pi\theta|$, because the difference is $\tfrac12(1-|\cos\pi\theta|)^2$;
* $M(0)=1$;
* the Fourier coefficients of $M$ are nonnegative.

Among positive-definite majorants with $M(0)=1$, this one has the smallest possible mean, $3/4$. Matching the curvature of $|\cos|$ at $0$ forces $\sum_{e\ne0}a_e\le\sum a_ee^2\le1/4$.

Write $T^M_L(a)$ and $S^M_k(a)$ for the sums of §7 with $M$ in place of $|\cos|$.

**Lemma (twist control, *proved*).** For every start $a$, split $J$ and prefix $x$: $F_{k,J}(x)\le T^M_{k-J}(a)$.

*Proof.* The fine levels' phases at $w=x+p^Jt$ are $(t+s)C_n/p^{m_n}$, with $s=x/p^J$ and $C_n$ the unit parts. So $F(x)=\sum_{t\bmod p^L}G(t+s)$, where $G(\tau)=\prod_n|\cos(\pi\tau C_n/p^{m_n})|$. Replace each factor by $M$. The product expands as $G^M(\tau)=\sum_\varepsilon w(\varepsilon)\,e(\tau\Lambda(\varepsilon))$, with $w\ge0$, $\varepsilon_n\in\{-1,0,1\}$ and $\Lambda=\sum\varepsilon_nC_n/p^{m_n}\in p^{-L}\mathbb Z$. Summing over $t$ kills every $\Lambda\notin\mathbb Z$, so
$$\sum_tG^M(t+s)=p^L\sum_{\Lambda\in\mathbb Z}w\,e(s\Lambda)\le p^L\sum_{\Lambda\in\mathbb Z}w=T^M_L(a).\qquad∎$$

**Probabilistic meaning.** Let $\varepsilon_n$ be independent lazy signs: $\pm1$ with probability $1/8$ each, $0$ with probability $3/4$. Then $T^M_L(a)=p^L\,\Pr\big(\sum_n\varepsilon_n\,n!/(a+1)!\equiv0\pmod{p^L}\big)$, the sum running over the factorials of relative valuation below $L$. In particular $T^M\ge1$.

**Consequences.**

1. **Renormalization with every twist controlled.** $S_k(a)\le S_J(a'_{k,J})\cdot T^M_{k-J}(a)$ for every $J$, and the same holds with $S^M$ in place of $S$. Conjecture G for start $a$ follows from $\sup_LT^M_L(a)<\infty$.
2. **A stronger sufficient condition for part 2.** Termwise $|\cos|\le M$, so $S_k\le S^M_k$. Hence part 2 holds for $p$ if $\sum_kS^M_k(1,p)<1$, that is, if a lazy signed sum of the factorials in $E_k$ vanishes mod $p^k$ with probability below $2p^{-k}$ for every $k$. Exact values ([fourier/tsumM.c](fourier/tsumM.c)):

| $p$ | $S^M_1,\dots$ (each term) | $\sum_{k\le K}S^M_k$ | ratio between terms |
|---|---|---|---|
| 13 | 0.316, 0.0971, 0.0439, 0.00917, 0.00293, 0.00093, 0.00032 ($K=7$) | 0.4705 | 2.2–4.8 |
| 17 | 0.127, 0.0222, 0.00244, 3.6e-4, 4.7e-5, 5.7e-6 ($K=6$) | 0.1521 | 5.7–9.1 |
| 19 | 0.0829, 0.00911, 7.96e-4, 5.2e-5, 4.6e-6, 3.7e-7 ($K=6$) | 0.0928 | 9.1–15.3 |

The majorant costs a factor of $(1.18)^p$ per level, yet the sums still converge geometrically with a wide margin. So the lazy signed problem, which is positive and has the Markov form below, is a legitimate target for $p\ge13$.

3. **Markov-chain form.** Let $B_v=\sum_{n\in\text{block }v}\varepsilon_nu_n$, and let the carry evolve as $c_{v+1}=(c_v+B_v)/p$, killed when $p\nmid c_v+B_v$, starting from $c_0=0$. Then $T^M_k=p^k\Pr(\text{survive }k\text{ steps})$. Haar measure on $\mathbb Z_p$ is exactly invariant under every step, gates included, with survival probability exactly $1/p$. Started from Haar, $T^M_k=1$ for all $k$. So part 2 for $p$ follows from a quantitative statement: the carry chain started at $0$ approaches Haar fast enough. In Fourier terms the chain contracts except at near-aligned frequencies, which is the same obstruction as before, now in the setting of a random walk on $\mathbb Z_p$ with independent steps $\varepsilon_nn!$.

**Direct check.** For feasible sizes the fine part's actual worst case over prefixes is far below these bounds ([fourier/twistchk.c](fourier/twistchk.c)). For $p=13$ and $(k,J)=(5,2)$, $(6,3)$, $(6,2)$, $(7,4)$, $(7,3)$ it is $0.0009$, $0.0029$, $0.0003$, $0.0061$ and $0.0002$; these precisions are below the aligned regime.

## 9. Where worst-case methods break down: an extreme-value law

For a single block at precision $j$, let $\lambda_j(n_0)$ be its worst fibre sum over unit prefixes. Chaining gains over a period of $p+1$ levels only if $\lambda<p^{-1/p}$, which is $0.821$ for $p=13$ and $0.856$ for $p=19$. I computed $\lambda_j$ exhaustively over prefixes, for random block starts (uniform mod $p^j$) and for two special ones: $n_0\equiv0$, which looks like the first block, and $n_0\equiv-p$, just below a deep gate ([fourier/blockworst.c](fourier/blockworst.c); [logs/block_worst_fibre_sums.log](logs/block_worst_fibre_sums.log)):

| $p$ | $j$ | median (random starts) | max (random starts) | $n_0\equiv0$ | $n_0\equiv-p$ |
|---|---|---|---|---|---|
| 13 | 2, 3, 4, 5, 6, 7 | 0.08, 0.17, 0.33, 0.48, 0.60, 0.72 | 0.22, 0.42, 0.61, 0.66, 0.79, 0.78 | 0.12, 0.26, 0.53, 0.64, 0.75, 0.86 | 0.07, 0.15, 0.56, 0.51, 0.77, 0.84 |
| 19 | 2, 3, 4, 5, 6 | 0.017, 0.033, 0.11, 0.19, 0.32 | 0.05, 0.09, 0.24, 0.42, 0.34 | 0.02, 0.08, 0.09, 0.23, 0.42 | 0.01, 0.04, 0.08, 0.29, 0.43 |

**The law.** $\ln(1/\lambda_j)$ shrinks by a constant factor per digit: $0.667$ for $p=13$ and $0.720$ for $p=19$, fitted to the medians. The predicted factor is $p^{-2/p}$, which is $0.674$ and $0.733$. Here is why. A fibre sum is large only if one of its terms $\prod_r|\cos\pi\theta_r|$ is close to $1$. Near $\theta=0$ the set $\{\ln(1/\beta)<\ell\}$ is a ball in $p$ dimensions, of volume proportional to $\ell^{p/2}$. The maximum over about $p^{\,j}$ pseudo-random points therefore sits at $\ell_j\propto p^{-2j/p}$.

**Crossovers.**

* The median block crosses the chaining threshold at $j\approx8.3$ for $p=13$ and $j\approx12.1$ for $p=19$.
* Deterministic alignment of the residue $n_0\equiv0$ begins at $j=9$ and $j=14$.
* For large $p$ the law puts the crossover at about $p/2$. Deterministic alignment of a block starting near $n_0$ needs $j\approx(p-1)\log_pn_0$.

**Three regimes for the levels of $S_k(1)$** (level $v$ at precision $k-v$, block start about $pv$):

* **Low precision** (the top $\approx p/2$ levels): worst-case chaining works.
* **High precision**, above $(p-1)\log_p(pv)$: deterministic alignment in joint runs. The alignment identity (§7) and twist control (§8) describe the worst case exactly.
* **Middle**: everything in between, about $(p-1)\log_p(pk)-p/2$ levels. That is logarithmically many, but unbounded. Near-alignments occur by chance, as extreme values of pseudo-random points. Worst-case chaining fails, and there is no deterministic structure to exploit.

**The open core, localized.** What part 2 needs, beyond the structure already established, is decoupling for the middle levels. Near-alignments that occur by chance at different middle levels must not be positively correlated by more than a constant per level. This is a pseudo-randomness statement about the residues of factorial unit parts at moderate precision. The exact data of §5 (precision up to 8 for $p=13$, up to 7 for $p=17,19$) lie mostly in the low regime, with $p=13$ reaching the start of the middle one. There the per-level constants never exceed $3$. §10 tests the middle regime directly.


## 10. The middle regime, tested directly

Two computations probe the levels where §9 locates the open core.

**Exact $S_9(1,13)$.** $S_9(1,13)=2.2724\cdot10^{-14}$ ([fourier/pc_last2.c](fourier/pc_last2.c); [logs/S9_p13_per_level.log](logs/S9_p13_per_level.log)). The program tabulates the levels of precision at most $7$ by dynamic programming and evaluates the two finest levels on the fly. The run is split into two halves, which agree by the symmetry $w\to-w$, and the same program reproduces $S_8(1,13)$. The per-level constants of §5 are:

| precision $j$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|
| level $v$ | 7 | 6 | 5 | 4 | 3 | 2 | 1 | 0 |
| $c_j$ | 1.590 | 0.504 | 0.774 | 0.862 | 0.881 | 0.826 | 0.927 | 0.981 |

The total ratio to the independent model is $0.353$. Level $1$ at precision $8$ sits at the crossover into the middle regime ($j\approx8.3$, §9). Level $0$ at precision $9$ is the first block at the onset of deterministic alignment: $12!<13^9$, so its residues are the integers themselves. Neither shows an excess, and every constant from precision $3$ on is below $1$. The partial sum $\sum_{k\le9}S_k(1,13)$ is still $0.0154084$, so the finite form of Theorem 1 of [FOURIER.md](FOURIER.md) covers every residue mod $13^9$.

**Do chance near-alignments at adjacent levels attract each other?** This is the two-level case of the decoupling that §9 asks for. Take block $v$ at precision $j$ and block $v+1$ at precision $j-1$, with a random start $n_0\equiv0\pmod p$ and no gate in between. After absorbing the unit part of $n_0!$ into the character $w$, their values are
$$b_1(w)=\prod_{r<p}\Big|\cos\frac{\pi wP_r}{p^{j}}\Big|,\qquad b_2(w)=\prod_{r<p}\Big|\cos\frac{\pi wQP'_r}{p^{j-1}}\Big|,$$
where $P_r=\prod_{s\le r}(n_0+s)$, $P'_r=\prod_{s\le r}(n_0+p+s)$, and $Q=P_{p-1}$ times the unit part of $n_0+p$. For thresholds $\tau$ we measure $r_{21}=\mathbb E[b_2\mid b_1>\tau]/\mathbb E[b_2]$ and $r_{12}=\mathbb E[b_1\mid b_2>\tau]/\mathbb E[b_1]$, over all units $w$ mod $13^j$ for $j=7,8$ ([fourier/pairtest.c](fourier/pairtest.c)) and over $2\cdot10^8$ random units for $j=9$–$12$ ([fourier/pairsample.c](fourier/pairsample.c), exact 128-bit reduction). A value of $1$ means no correlation. The sampled program agrees with the exhaustive one on a common start at $j=8$ to within sampling error ([logs/pair_correlation_p13.log](logs/pair_correlation_p13.log)).

Pooled over starts, weighted by counts; $\pm$ is the standard error under independent phases, $3.79/\sqrt{\text{count}}$:

| $j$ | starts | $r_{21}$ at $\tau=0.3$ | $r_{12}$ at $\tau=0.3$ | $r_{21}$ at $\tau=0.1$ | $r_{12}$ at $\tau=0.1$ | $\mathbb E[b_1b_2]/\mathbb E b_1\mathbb E b_2$ |
|---|---|---|---|---|---|---|
| 7 | 10 (all $w$) | $0.943\pm0.021$ | $0.985\pm0.020$ | $1.000\pm0.003$ | $1.000\pm0.003$ | 0.997–1.008 |
| 8 | 2 (all $w$) | $1.001\pm0.013$ | $1.003\pm0.013$ | $1.003\pm0.002$ | $1.000\pm0.002$ | 1.0000–1.0003 |
| 9 | 4 (sampled) | $1.008\pm0.018$ | $0.988\pm0.018$ | $0.999\pm0.003$ | $0.999\pm0.003$ | 0.998–1.001 |
| 10 | 4 (sampled) | $0.999\pm0.018$ | $0.984\pm0.018$ | $1.000\pm0.003$ | $0.999\pm0.003$ | 0.998–1.000 |
| 11 | 4 (sampled) | $0.968\pm0.018$ | $1.014\pm0.018$ | $0.998\pm0.003$ | $0.997\pm0.003$ | 0.999–1.001 |
| 12 | 1 (sampled) | $0.994\pm0.036$ | $0.967\pm0.036$ | $1.007\pm0.006$ | $1.004\pm0.006$ | 1.001 |

At $\tau=0.3$ a block is about $100$ times its mean, a near-alignment that occurs for roughly one unit in $20\,000$. The thresholds $0.5$, $0.2$ and $0.05$ give the same picture. Over all $60$ pooled ratios the largest excess above $1$ is $2.3$ standard errors, about what $60$ draws from noise give. The only systematic deviation is a slight *anti*-correlation at $j=7$ ($r_{21}=0.943$ and $0.970$ at $\tau=0.3,0.2$), which helps.

**Why this is plausible (heuristic).** Put $x=wP_{p-1}$; this determines $w$, because $P_{p-1}$ is a unit. Block $v$ then has phases $x\,d_r/p^j$ with $d_r=P_r/P_{p-1}$, and block $v+1$ has phases $x\,c_r/p^j$ with $c_r=p\,u\,P'_r$, where $u$ is the unit part of $n_0+p$. Both sets of multipliers are fixed residues mod $p^j$ that do not depend on $w$. The $x$ at which block $v$ is near-aligned lie close to points of the lattice generated by $(d_0,\dots,d_{p-1})$ and $p^j\mathbb Z^p$, and similarly for block $v+1$ with the $c_r$. The two blocks can correlate only if the joint lattice, built from all $2p$ multipliers, has short vectors beyond those the two lattices have separately. Generic multipliers give none. This suggests a route to a proof: count lattice points level by level, and control the exceptional starts $n_0$ by how rarely lattices have short vectors. It is not a proof.

**What this does and does not show.** In the middle regime of $p=13$, up to precision $13^{12}$, the two-level decoupling constant shows no excess over $1$ beyond sampling error (at most about $2\%$ where the counts are large), against the $10.9$ that the conditional theorem allows per level. The test covers adjacent pairs, random starts and finite samples. What part 2 needs is the joint statement for all middle levels together, uniformly in $k$, and that remains open.

## 11. A bootstrap: the fine part controls itself, and only far-out windows remain

Write $T^M_L=T^M_L(1)$ and, for $1\le J\le k$, let the **window sum** $W_{k,J}$ (or $W^M_{k,J}$) be the sum over units $x\bmod p^J$ of the product of the levels of $S_k$ (or $S^M_k$) of precision at most $J$. Those are the $J$ coarsest levels, with valuations $k-J,\dots,k-1$, and their blocks start near $n\approx(p-1)k$.

**Theorem (*proved*).** For every $k\ge1$ and $1\le J\le k$:
$$S_k(1,p)\le W_{k,J}\,T^M_{k-J},\qquad S^M_k(1,p)\le W^M_{k,J}\,T^M_{k-J},\qquad T^M_k\le T^M_{k-1}\big(1+W^M_{k,J}\big).$$

*Proof.* Split at $J$ as in §6. By the lemma of §8, whose proof applies verbatim to $M$, the fine fibre sum satisfies $F(x)\le F(0)$. At $x=0$ the characters are $w=p^Jt$ with $t\bmod p^{k-J}$, and the fine levels are exactly the factorials of $E_{k-J}(1)$, so $F(0)=T^M_{k-J}$. This gives the first two inequalities. For the third, $T^M_k=T^M_{k-1}+S^M_k$ and $T^M$ is nondecreasing. ∎

The point is that the fine part of $S_k(1)$ is the same problem, for the same start, at a smaller depth. So the estimate closes on itself.

**Corollary.** For any $k_0,k_1$ and any choice of depths $J(k),J'(k)$,
$$T^*:=\sup_LT^M_L\le T^M_{k_0}\exp\Big(\sum_{k>k_0}W^M_{k,J(k)}\Big),\qquad \sum_kS_k(1,p)\le\sum_{k\le k_1}S_k(1,p)+T^*\sum_{k>k_1}W_{k,J'(k)}.$$
Since $\sup_xF_{k,J}(x)\le T^M_{k-J}\le T^*$, **Conjecture G for $a=1$ is not an independent hypothesis.** It follows from summable majorant window sums. Part 2 follows if the right side of the second inequality is below $1$.

**What is left: windows only.** Take $J(k)\le c\log_pk$ with $c$ well below $p-1$. Then every level in the window has precision far below the threshold $(p-1)\log_p n_0$ at which deterministic alignment starts (§9). The alignments of the first blocks, which drove §6–§8, never enter. They are absorbed exactly by $T^M$. The missing input becomes:

**Conjecture W.** Windows of depth $J\le c\log_pk$ obey the independent model up to a constant factor: $W_{k,J}\le A\cdot(\text{model})$ and $W^M_{k,J}\le A_M\cdot(\text{model})$, where the model multiplies each level's block mean, with a factor $p$ for each missing level.

**Data, $p=13$** ([fourier/window.c](fourier/window.c); [logs/window_sums_p13.log](logs/window_sums_p13.log)). The data cover 113 values of $k$, from $8$ to $100\,000$, at depth $J\le7$, and five of them at depth $8$. They include every window that contains the gates of depth $2$ to $5$ at $n=13^2m$, $13^3$, $13^4$ and $13^5$. The program reproduces $S_k$ and $S^M_k$ exactly for $k\le7$. Below, the ratio of $W$ to the independent model is taken with each level's exact block mean:

| depth $J$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 (5 windows) |
|---|---|---|---|---|---|---|---|
| $|\cos|$ windows | 0.50–3.00 | 0.28–3.93 | 0.24–5.48 | 0.23–5.48 | 0.21–8.69 | 0.23–7.36 | 0.62–1.10 |
| majorant windows | 0.99–1.13 | 0.95–1.16 | 0.96–1.15 | 0.96–1.15 | 0.96–1.17 | 0.96–1.17 | 0.98–1.08 |

The majorant windows decouple almost perfectly: the per-level constants of 601 levels lie in $[0.914,1.134]$. This is the part that matters most, because $A_M$ enters $T^*$ exponentially. Against a cruder generic model, with one fixed block mean per precision, the ranges are $0.88$–$1.40$ for the majorant and $0.20$–$6.5$ for $|\cos|$.

**How much room there is.** These estimates use the generic model, with $J(k)=\lfloor\beta\log_{13}k\rfloor$ and the exact values $T^M_7=1.4705$ and $\sum_{k\le9}S_k=0.0154084$:

| majorant depth | its window sum | $|\cos|$ depth | its window sum | if $A_M\le1.4$ | if $A_M\le3$ |
|---|---|---|---|---|---|
| $5\log_{13}k$ | 1.166 | $4\log_{13}k$ | 0.00125 | $T^*\le7.5$; part 2 if $A\le104$ | $T^*\le49$; part 2 if $A\le16$ |
| $6\log_{13}k$ | 0.275 | $4\log_{13}k$ | 0.00125 | $T^*\le2.2$; part 2 if $A\le363$ | $T^*\le3.4$; part 2 if $A\le234$ |

The measured constants, $1.40$ and $6.5$ against the generic model, sit well inside these limits. With the first row, part 2 for $p=13$ needs majorant windows of depth $8$, $13$, $17$, $26$ and $|\cos|$ windows of depth $7$, $10$, $14$, $21$ at $k=100$, $10^3$, $10^4$, $10^6$.

**Limits.** The data reach depth $8$; the required depths grow like $\log k$, and from $k\approx170$ on they exceed depth $9$, the practical limit of exhaustive computation. Conjecture W is still a decoupling statement for many levels at once. It is the localized core of §9–§10, but now with no deterministic regime in it, with the fine part handled exactly, and with a quantified margin.

## 12. The windows at the depths the bootstrap needs

**Majorant windows suffice.** In the corollary of §11, use the majorant window for the final sum too, since $S_k\le S^M_k\le W^M_{k,J}T^M_{k-J}$. Part 2 then follows from
$$\sum_{k\le9}S_k(1,13)+T^*\sum_{k>9}W^M_{k,J(k)}<1,\qquad T^*=T^M_7\exp\Big(\sum_{k>7}W^M_{k,J(k)}\Big).$$
For $8\le k\le60$, any depth $J\le7$ is allowed, and the exact sums of §11 give $\sum_{k=8}^{60}\min_JW^M_{k,J}=0.1712$ ([logs/window_sums_p13.log](logs/window_sums_p13.log)). That part is rigorous. For $k>60$, take depth $J(k)=\lfloor\beta\log_{13}k\rfloor$ and suppose $W^M_{k,J(k)}\le A$ times the generic model. Part 2 for $p=13$ then follows when:

| $\beta$ | depth at $k=10^2,10^3,10^4,10^6$ | model sum over $k>60$ | part 2 if $A\le$ |
|---|---|---|---|
| 5 | 8, 13, 17, 26 | 0.484 | 0.54 |
| 6 | 10, 16, 21, 32 | 0.0537 | 4.9 |
| 7 | 12, 18, 25, 37 | 0.0071 | 37 |
| 8 | 14, 21, 28, 43 | 0.0021 | 125 |

All these depths stay far below the deterministic threshold $(p-1)\log_p n_0\approx12\log_{13}(12k)$.

**Sampling the windows exactly where they are needed** ([fourier/sis.c](fourier/sis.c)). A window sum is a sum over the leaves of the digit tree of the character $x$. Sequential importance sampling walks down that tree. At depth $i$ it draws the next digit with probability proportional to the value of the level of precision $i$ at each child, and it multiplies the weight by that fibre sum. The product of the fibre sums is an unbiased estimate of every $W_{k,i}$ along the path. Its variance grows only as fast as the fibre sums fluctuate, so it stays small exactly when the levels decouple. Unit parts are kept exactly mod $13^{24}$ with 128-bit arithmetic, and phases are summed digit by digit, so no precision is lost.

* **Validation.** Against the exact depth-8 sums of §11, at $k=40,185,1000,2380,30941$, the estimates with $2\cdot10^5$ paths agree to within $0.25\%$, and to within $0.1\%$ in three of the five cases. One $|\cos|$ check at $k=1000$ agrees to $0.1\%$.
* **Results** ([logs/sis_windows_p13.log](logs/sis_windows_p13.log)). Majorant windows at depth $\lfloor6\log_{13}k\rfloor$, capped at 24, were sampled with $10^6$ paths each, for $k=61,100,150,183,186,200,300,500,1000,2000,2385,5000,10^4,30941,10^5,10^6$. These include the windows across the gates of depth $3$, $4$ and $5$. The relative standard errors are at most $0.08\%$. Over all $256$ pairs (window, depth $\le24$), $W^M/\text{model}$ lies in $[0.944,1.405]$, against the $4.9$ allowed for $\beta=6$. $|\cos|$ windows at depth $\lfloor4\log_{13}k\rfloor$ ($k=100,1000,10^4$; depths 7, 10, 14) give $0.84$–$1.64$.

**The deviation comes only from the top levels.** Here are the per-level constants along the sampled majorant windows, relative to the generic model:

| depth $j$ | 2 | 3 | 4–5 | 6–9 | 10–14 | 15–24 |
|---|---|---|---|---|---|---|
| levels | 11 | 12 | 28 | 58 | 59 | 44 |
| $c_j$ | 0.968–1.283 | 0.970–1.088 | 0.987–1.054 | 0.997–1.018 | 0.9997–1.0006 | 0.9995–1.0004 |

Missing levels give exactly $13$, as they must. From depth $10$ on, the constants equal $1$ to within sampling error. So in the middle regime the levels decouple essentially exactly, and the window constant is set by the coarsest four or five levels.

**Square-root decoupling (heuristic and conjecture).** With the majorant, $c_j-1$ is a signed sum over relations $\sum\varepsilon_nu_n\equiv0\pmod{p^{j-1}}$ between level $j$ and the coarser levels, weighted by $6^{-|\varepsilon|}$. The signs come from Ramanujan sums: $+1$ for a relation mod $p^j$ and $-1/(p-1)$ for one exactly mod $p^{j-1}$. For relations behaving like random ones, that sum has mean $0$ and size about
$$\sqrt p\,\theta_p^{\,j},\qquad\theta_p=\sqrt{\big(\mathbb E M^2/(\mathbb EM)^2\big)^p/p}=\sqrt{(19/18)^p/p},$$
which is $\theta_{13}\approx0.39$. The heuristic gives $0.56$, $0.22$, $0.034$, $0.002$ and $5\cdot10^{-5}$ at depths $2,3,5,8,12$. The measured spreads are $0.28$, $0.09$, $0.05$, $0.018$ and below $6\cdot10^{-4}$: the same geometric decay, without the excess that structured relations would cause. This suggests:

**Conjecture W′.** For majorant windows of depth $J\le c\log_pk$, the per-level constants satisfy $|c_j-1|\le C\theta^j$ for some $\theta<1$, uniformly in $k$.

W′ implies Conjecture W with the constant $\prod_{j\le j_0}c_j\cdot\exp\big(C\theta^{j_0}/(1-\theta)\big)$. The first factor involves only the coarsest $j_0$ levels, which depend on finitely many residues of the window's start. W′ is a square-root cancellation statement, level by level, of the usual shape for equidistribution conjectures. It is the cleanest form of the open core reached so far. The factor $(19/18)^p/p$ is below $1$ exactly for $p\le81$, which also suggests the range of primes where this majorant approach is natural.

**Limits.** The sampling is unbiased, but standard errors could miss very rare heavy paths. The validation at depth $8$ and the slow growth of the errors with depth argue against such paths, but do not exclude them. Sixteen windows were sampled, not all $k$. W′ is not proved.

## 13. A survey of 840 windows, the source of the largest ratio, and a second prime

**Survey, $p=13$** ([logs/survey_windows_p13.log](logs/survey_windows_p13.log)). These are majorant windows at the depth $\min(24,\lfloor6\log_{13}k\rfloor)$ that §12 needs, for $840$ values of $k$ between $62$ and $28\,561$, with $5\cdot10^4$ paths each and relative standard errors below $0.35\%$. They are every window next to each of the $156$ gates of depth $3$ and $4$ below valuation $28\,561$ ($690$ windows), plus $150$ windows at log-uniform random positions.

* $W^M/\text{model}$ lies in $[0.876,1.414]$, against the $4.9$ allowed.
* The $284$ windows whose top five levels are all present lie in $[0.876,1.233]$.
* Per-level constants over $14\,028$ levels: $0.914$–$1.287$ at depth 2; $0.953$–$1.104$ at depth 3; $0.965$–$1.057$ at depths 4–5; $0.990$–$1.028$ at depths 6–9; $0.997$–$1.011$ at depths 10–14; $0.997$–$1.003$ at depths 15–24. The last two ranges are at the level of the sampling noise with this number of paths.

**Where the maximum comes from.** All $123$ windows with a ratio above $1.4$ have their missing levels at window depths $4$ and $5$. The block that then sits at depth $3$ is the first block after a gate at a multiple of $13^3$. For such a block $n_0\equiv0\pmod{13^3}$, so $P_r(n_0)\equiv r!\pmod{13^3}$: modulo $13^3$ it is the first block. This is the configuration behind the largest deviation in §5, $S_3(1,13)$ at $5.8$ times the model. In a window it costs a fixed factor $1.41$. It is a finite, deterministic effect and does not grow:

* at depth $2$ the same block gives about $1.15$;
* at depth $4$ it gives about $0.98$, even after a gate of depth $4$, where $n_0\equiv0\pmod{13^4}$;
* the windows across all twelve gates of depth $4$ never exceed $1.42$; the largest, $1.411$, again has the post-gate block at depth $3$.

**Second prime, $p=17$** ([logs/sis_windows_p17.log](logs/sis_windows_p17.log)). The same route uses exact windows for $7\le k\le60$ at depth $\le5$, which give $0.0379$; the exact $T^M_6(1,17)=1.1521$ and $\sum_{k\le7}S_k(1,17)=0.0020967$; and depth $\lfloor\beta\log_{17}k\rfloor$ for $k>60$. Part 2 for $p=17$ then follows if the majorant windows are within $A$ of the generic model:

| $\beta$ | depth at $k=10^2,10^3,10^4,10^6$ | model sum over $k>60$ | part 2 if $A\le$ |
|---|---|---|---|
| 3 | 4, 7, 9, 14 | 1.84 | 0.26 |
| 4 | 6, 9, 13, 19 | 0.0254 | 18.8 |
| 5 | 8, 12, 16, 24 | 0.0011 | 437 |

The level factor $17(3/4)^{17}=0.128$ is smaller than $13(3/4)^{13}=0.309$, so shallower windows suffice. Measured values:

* The exact windows ($59$ values of $k$, depth $\le5$) give $0.91$–$1.12$ against each level's exact mean, and $0.85$–$1.29$ against the generic model.
* $24$ windows were sampled at depth $\lfloor4\log_{17}k\rfloor$, for $k=61,100,300,1000,3000,10^4,10^5,10^6$ and every position across the gates of depth $3$ ($n=17^3$) and $4$ ($n=17^4$). The sampler agrees with the exact depth-5 sums to within $0.22\%$. The ratios lie in $[0.905,1.235]$, against $18.8$ allowed.
* The per-level constants again tend to $1$: $0.90$–$1.16$ at depth 2, then $0.995$–$1.021$ at depths 6–9 and $0.999$–$1.011$ at depths 10–19.

**Summary of the evidence for Conjecture W.** For $p=13$ and $p=17$, every majorant window tested at the depth the bootstrap needs is within $0.88$–$1.42$ of the independent model. The allowed factors are $4.9$ and $18.8$. That covers $880$ sampled windows and $172$ exact ones, from $k=61$ up to $10^6$ and including every gate of depth $3$ and $4$ in range. The only systematic excess is the finite first-block effect above. Below depth about $6$, the levels decouple to within $3\%$, and below depth $10$ to within $1\%$. This is evidence, not a proof. Conjecture W, in the form W′ of §12, remains the open step.

## 14. One prime suffices: the hypothesis weakens fast as $p$ grows

Part 2 asks whether *some* prime $p$ has $f(a,p)=\infty$ for some $a$ ([REDUCTION.md](REDUCTION.md)). So Conjecture W is needed for one prime only, and it can be taken where it is weakest.

**The allowed per-level constant.** Take windows of depth up to $(p-2)\log_pk$; this stays below the deterministic threshold $(p-1)\log_p n_0$ of §9. With missing levels counted as a factor $p$ each, the bootstrap sum converges as soon as each present level multiplies the window by less than $\lambda_p=p^{-2/(p-2)}$. The independent model gives $\rho_p=p(3/4)^p$ per level, so the allowed per-level constant is $c^*_p=\lambda_p/\rho_p$. Its trivial maximum is $(1+W_{1,p})/\rho_p$, because a level's fibre sum never exceeds its value at zero twist, $1+W_{1,p}$ (§8).

| $p$ | $\rho_p=p(3/4)^p$ | $\lambda_p$ | allowed $c^*_p$ | $c^*_p$ / trivial maximum |
|---|---|---|---|---|
| 13 | 0.309 | 0.627 | 2.0 | 0.53 |
| 17 | 0.128 | 0.685 | 5.4 | 0.63 |
| 19 | 0.080 | 0.707 | 8.8 | 0.67 |
| 23 | 0.031 | 0.742 | 24 | 0.71 |
| 29 | 0.0069 | 0.779 | 113 | 0.77 |
| 31 | 0.0042 | 0.789 | 190 | 0.79 |
| 41 | $3.1\cdot10^{-4}$ | 0.827 | $2.7\cdot10^3$ | 0.83 |
| 53 | $1.3\cdot10^{-5}$ | 0.856 | $6.8\cdot10^4$ | 0.86 |

**A weak non-concentration statement.** For large $p$ the hypothesis no longer asks for decoupling, only for a lack of extreme concentration. Fix a window level and let $\mu$ be the normalized product of the coarser window levels on the characters. Its fibre sum $F$ satisfies $F\le1+W_{1,p}$ everywhere and $F\le\tau$ outside the set $A_\tau=\{F>\tau\}$. So the requirement $\mathbb E_\mu F\le\lambda_p$ holds as soon as
$$\mu(A_\tau)\le\frac{\lambda_p-\tau}{1+W_{1,p}-\tau}.$$
For $p=29$ and $\tau=0.1$ this says the coarser levels put at most $75\%$ of their weight on the few characters where the next level is close to aligned. By the extreme-value law of §9, that set is a handful of characters out of $p^{j-1}$. The independent model puts about $\rho_p<1\%$ of the weight there.

**$p=29$ in full** ([logs/sis_windows_p29.log](logs/sis_windows_p29.log)).

* Exact values (fourier/window.c with $J=k$): $\sum_{k\le6}S_k(1,29)=2.08\cdot10^{-5}$ and $T^M_6(1,29)=1.0107$. The exact depth-$\le4$ windows for $7\le k\le40$ add $3.5\cdot10^{-5}$ (rigorous).
* Window constants: part 2 follows if the majorant windows of depth $\lfloor\beta\log_{29}k\rfloor$ are within $A$ of the generic model, with $A\le108$ for $\beta=3$ (depths 4, 6, 8, 12 at $k=10^2,10^3,10^4,10^6$) and $A\le1.2\cdot10^4$ for $\beta=4$ (depths 5, 8, 10, 16).
* Per-level form: part 2 follows if every present level's constant is at most $79$, $101$ or $107$, for windows of depth $\lfloor10\log_{29}k\rfloor$, $\lfloor20\log_{29}k\rfloor$ or $\lfloor26\log_{29}k\rfloor$. These are computed with the exact gate pattern up to $k=2\cdot10^5$ plus a power-law tail; the binding constraint is the final inequality, not convergence.
* Measured: the exact depth-4 windows (36 values of $k$) give $0.81$–$1.61$ against each level's exact mean. $20$ windows were sampled at depth $\min(18,\lfloor4\log_{29}k\rfloor)$, for $k$ from $100$ to $10^7$ and every position across the depth-3 gate at $n=29^3$; the sampler agrees with the exact sums to within $0.06\%$. They lie in $[0.69,1.31]$ against $1.2\cdot10^4$ allowed. The per-level constants are $0.77$–$1.32$ at depth 2, $0.97$–$1.04$ at depths 4–5, and $0.998$–$1.002$ at depths 10–18. The allowance is $113$.

**Averaging over window positions (lemma, proved).** Let $m$ be the index of a window's finest block, write $m=m_0+pm'$, and suppose $p\nmid m_0+i$ for $1\le i<J$ (no gate). After the unit part of $(pm)!$ is absorbed into the character, the multipliers are integer polynomials in $m$:
$$c_{i,r}(m)=\prod_{i'<i}\big[P_{p-1}(p(m+i'))\,(m+i'+1)\big]\,P_r(p(m+i)).$$
Each has the form $A(m)B(pm)$ with $\deg A=i$, and Taylor expansion then gives
$$Z_\varepsilon(m)=\sum_{i,r}\varepsilon_{i,r}\,p^i c_{i,r}(m)=\sum_{s\ge0}p^{2s}K_s(\varepsilon)\,m'^s,\qquad K_s\in\mathbb Z,\qquad K_1\equiv\sum_r(\varepsilon_{0,r}H_r-\varepsilon_{1,r})\,r!\pmod p,$$
with $H_r=1+\tfrac12+\dots+\tfrac1r$ (Wilson's theorem gives the sign). If $K_1(\varepsilon)$ is a unit, then $m'\mapsto(Z_\varepsilon-K_0)/p^2$ is an isometry of $\mathbb Z_p$. So for $J\ge3$, the character $\varepsilon$ contributes exactly $0$ to the average of $W$ over all window positions in the class of $m_0$. Only characters with $K_1(\varepsilon)\equiv0\pmod p$ survive, and by the same argument applied again, only those whose polynomial $Z_\varepsilon$ has a nearly multiple root at scale $p^{-J}$. Exact averages over complete residue systems ([fourier/avgwin.c](fourier/avgwin.c)) are $0.97$–$1.05$ times the model for $p=5$ (depths 2–5), $1.00$–$1.02$ for $p=7$ (depths 2–4), $1.23$ for $p=11$ and $1.07$–$1.08$ for $p=13$ (depths 2–3). The surviving degenerate characters still need cancellation among themselves, so averaging alone does not close the argument. It does say exactly which characters matter.

**Where this leaves part 2.** Part 2 follows if, for a single prime, the far-out majorant windows obey a per-level bound of the size in the table: about $2$ for $p=13$, $107$ for $p=29$, and more than $6\cdot10^4$ for $p=53$. The measured constants are about $1$ for $p=13$, $17$ and $29$. For large $p$ the requirement is the non-concentration statement above: the coarser levels must not put essentially all their weight on the few characters where the next level happens to align. It is still unproved for every prime.

## 15. Deep gates repeat the start of the problem

Windows across deep gates are the critical case. §13 traced the largest window ratio to a gate. Durfee's exact-vanishing reduction ([AstroCat93/erdos-404-research](https://github.com/AstroCat93/erdos-404-research), Theorem 10.18) leaves, at $p=13$, only the Fourier shells next to gates of depth at least $8$. These windows have a simple exact structure.

**Lemma (*proved*).** Let $n=c\,p^r$ with $p\nmid c$, and write $u(x)$ for the part of $x$ prime to $p$.
* *Above the gate.* For $1\le j<p^r$, $(n+j)!/n!=j!\prod_{i\le j}(1+n/i)$, so $u((n+j)!)/u(n!)\equiv u(j!)\pmod{p^{\,r-\lfloor\log_pj\rfloor}}$.
* *Below the gate.* For $0\le i<n$, $(n-1-i)!/(n-1)!=(-1)^i/\big(i!\prod_{t\le i}(1-n/t)\big)$ and $u((n-1)!)=u(n!)/c$, so $u((n-1-i)!)/u(n!)\equiv c^{-1}(-1)^i/u(i!)\pmod{p^{\,r-1-\lfloor\log_pi\rfloor}}$.

*Proof.* $v_p(n/i)=r-v_p(i)\ge r-\lfloor\log_pi\rfloor$. ∎

This was checked with exact integers for the first $40p$ terms at $(p,r,c)=(13,6,1)$, $(13,6,2)$, $(13,7,5)$, $(29,4,1)$, $(29,5,3)$ and $(5,8,2)$. The second half is Durfee's covering-side self-similarity (his Theorem 11.45, and Lemma 11.37 for the block at the gate). The first half extends §13's observation from one block to every block after the gate.

**Consequence for windows (*proved*).** Take a window across a gate of depth $r$ whose first block after the gate sits at depth $j_0$, with $1\le j_0\le\min(r,p)$, and absorb $u(n!)$ into the character.
* By the lemma, the levels of precision at most $j_0$ are exactly the first $j_0$ levels of $0!,1!,2!,\dots$; the next $r-1$ levels are missing.
* Write $W^{\rm start}_{j_0,j}$ for the depth-$j$ window of the levels $t=0,\dots,j_0-1$ of $0!,1!,2!,\dots$, with level $t$ at precision $j_0-t$. Then, for every $c$,
$$W_{k,j}=W^{\rm start}_{j_0,j}\quad(j\le j_0),\qquad W_{k,j}=p^{\,j-j_0}\,W^{\rm start}_{j_0,j_0}\quad(j_0<j<j_0+r).$$
* Against the model, those $j_0+r-1$ levels contribute exactly a number $R_{\rm start}(j_0)$ that depends only on $p$ and $j_0$.
* Only the levels below the gate, all at precision at least $j_0+r$, depend on where the gate is: through $c^{-1}$ and the factors $\prod(1-n/t)^{-1}$.

So **a gate costs exactly what the beginning of the problem costs.** Here are the start windows, computed exactly:

| $j_0$ | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| $R_{\rm start}$, $p=13$ | 1.000 | 1.118 | 1.376 | 0.962 | 1.014 | 1.049 |
| $R_{\rm start}$, $p=29$ | 1.000 | 0.921 | 1.017 | 1.190 | 1.430 | |

The model here is fixed precision level by precision level:
* precision 1: the exact value of a full block;
* precision 2: $p(3/4)^p g_2$, where $g_2$ is the precision-2 block mean averaged over block positions ($1.0426$ for $p=13$, $1.1023$ for $p=29$);
* higher precision: $p(3/4)^p$.

It is within 2% of the generic model of §§12–14.

**Checks** ([logs/deep_gate_windows.log](logs/deep_gate_windows.log), [fourier/deep_gates.py](fourier/deep_gates.py)).
* *Exact.* Take the depth-4 gates at $n=c\cdot13^4$ for $c=1,2,3,5,7$, with $j_0=1,2,3$, and compute their windows exactly. For all five $c$ they agree to every printed digit with the start window extended by the missing levels, at every depth up to $j_0+3$. They first differ, in the fourth digit, at the levels below the gate.
* *Sampled at the depths the bootstrap needs.* Every window from inside the gap through $j_0=24$ was sampled:
  * $p=13$, at depth $24$: the gates of depth $6$ ($n=13^6$; also $j_0=1$–$5$ at $n=2\cdot13^6$) and $7$ ($n=13^7$);
  * $p=29$, at depth $\lfloor4\log_{29}k\rfloor$ (12 and 16): the gates of depth $4$ ($n=29^4$) and $5$ ($n=29^5$).
* *Results.*
  * The $64$ windows for $p=13$ lie in $[0.889,1.402]$; the $35$ for $p=29$ lie in $[0.797,1.451]$.
  * In every window with $1\le j_0\le r$, the sampled top part equals $R_{\rm start}(j_0)$ within the sampling error. For example, $1.3775$ was sampled against $1.3763$ exact for $p=13$, and $1.4308$ against $1.4303$ for $p=29$.
  * The levels below the gate multiply the top part by $1.009$–$1.040$.
* *The largest ratios are start windows.*
  * $1.40$ for $p=13$ is $R_{\rm start}(3)$, and $1.45$ for $p=29$ is $R_{\rm start}(5)$. The $1.451$ across the depth-4 gate has $j_0=5>r$, so it lies just outside the exact range, but it takes the same value.
  * They do not grow with the gate's depth: §13 and these runs give the same values for gates of depth $3$ to $7$.

**What this changes.** The windows next to deep gates are the shells left by Durfee's Theorem 10.18, and the source of every large ratio found here. They are no longer a separate family. Each splits exactly into two parts:
* a start window, whose ratio is a fixed number per depth (above);
* the levels below the gate, all of precision above $r$.

So the excess at a gate is the excess at the start of the problem. For these windows, the open step is the same per-level decoupling as Conjecture W′, at precisions above $r$, where the measured constants are within about 4% of $1$.

*Not proved:*
* the start windows are exact only up to depth $6$ ($p=13$) and $5$ ($p=29$);
* the decoupling of the levels below the gate from the top part is the open step itself.

**Remark: sums over $k$.** The corollary of §11 needs only the sum $\sum_kW_{k,J(k)}$, never a bound for each window separately.
* As $k$ runs through an interval, the finest blocks of the windows run through consecutive block indices.
* Away from gates deeper than $V+1$, a window depends only on its index mod $p^{J+V}$, because its multipliers are integer polynomials in the index (§14).
* So, with the depth fixed on intervals that are unions of complete residue systems, the sum over $k$ is exactly a class average, and the averaging lemma of §14 applies to it directly.

This would replace per-window bounds by averaged ones, except in two places:
* Complete residue systems need $J\le\log_pk-O(1)$. In the model that sum converges only when $p\,\rho_{\rm eff}<1$, where $\rho_{\rm eff}=\rho_p^{\,1-1/p}p^{1/p}$. This holds from $p=23$ on, with values $0.94$ for $p=23$, $0.27$ for $p=29$ and $0.017$ for $p=41$.
* Windows next to deeper gates need deeper windows. Those are exactly the windows that the lemma above reduces to the start.

## 16. Three routes tested against the open step, and why none closes it

All three were tried on 30 December. They are recorded so that they need not be tried again.

**(a) The carry digit, and contraction in the Hilbert metric** ([logs/carry_digit.log](logs/carry_digit.log)).
* *Set-up.* Take the lazy chain of §8: $\varepsilon_n\in\{-1,0,1\}$ with $\mathbb P(\pm1)=1/8$, and $Z_L=\sum_{v_p(n!)<L}\varepsilon_nn!$. On survival, $p^L\mid Z_L$, the carry is $c_L=Z_L/p^L$. Let $\hat\rho_L$ be the characteristic function of $c_L\bmod p$ given survival.
* *Identity (proved).* With $\beta^M_L(x)$ the majorant product of level $L$ at precision 1,
$$S^M_{L+1}=T^M_L\sum_{x=1}^{p-1}\beta^M_L(x)\,\hat\rho_L(x)\qquad\text{and}\qquad S_{L+1}\le T^M_L\sum_{x=1}^{p-1}\beta_L(x)\,\hat\rho_L(x).$$
At a missing level this reads $S^M_{L+1}=T^M_L\big(p\,\mathbb P(c_L\equiv0)-1\big)$.
  * The identity is the majorant form of Durfee's carry cocycle for the $L^2$ chain (his Theorem 11.36).
  * An exact computation of $Z_L\bmod p^{L+1}$ reproduces $S^M_2,\dots,S^M_5$ for $p=29$ to every printed digit.
* *Consequence.* Let $d_L$ be the Hilbert distance ($\log\max/\min$) between the carry-digit law and the uniform law. Then part 2 follows if $\sum_L(e^{d_L}-1)$ is small enough. This is the cleanest form of the open step so far: one scalar sequence must be summable. For $p=29$, $d_L=0.34$, $2.7\cdot10^{-3}$, $2.1\cdot10^{-5}$, $1.5\cdot10^{-7}$ at $L=1,\dots,4$, a factor of about $130$ per level.
* *Contraction (proved).* Each level acts on the conditional carry law by a positive kernel. The uniform law is invariant (Haar measure, §8). By Birkhoff's theorem the distance at resolution $p^R$ after a level is at most $\tau$ times the distance at resolution $p^{R+1}$ before it, with $\tau=\tanh(\Delta/4)\le1$. A missing level has $\tau\le1$, so **a gate of any depth never increases the distance**.
* *Why it does not close.* The one-step coefficients form a ladder in the resolution:
  * $p=13$: at most $0.87$, $0.998$ and $1$ at resolutions $p$, $p^2$, $p^3$;
  * $p=29$: $0.14$, $0.81$ and $0.99$;
  * $p=53$: $5\cdot10^{-4}$ and $0.02$.

  The observed decay is far faster than these products allow. So the mixing happens over many levels at high resolution, which is the decoupling of §§11–15 again. This matches Durfee's proposition that no uniform spectral gap exists at depth (his Proposition 11.41).

**(b) Counting near-aligned characters.**
* *Bound (rigorous).* Let $G_d$ be the set of characters at which the level of precision $d$ has product above $\eta=\lambda/p$. Then
$$W\le\sum_{x}\prod_d\big(\eta+\mathbf 1_{G_d}(x)\big)=\sum_S\eta^{P-|S|}N(S),$$
where $N(S)$ counts the characters aligned at every level in $S$.
* If the joint densities satisfy $N(S)/\varphi(p^J)\le\varepsilon^{|S|}$, each level costs at most $\lambda+p\varepsilon$. For $p=53$, that is enough with densities up to about $10^{-2}$ per level, against about $10^{-15}$ for random characters.
* *What can be proved.* For levels at least three apart, positive-definiteness bounds the conditional density by the untwisted density at zero twist. The monotonicity of relation counts in the precision then reduces that to finite single-block computations.
* *Why it does not close.* For runs of aligned levels within distance two of each other, the zero-twist fibre contains the perfectly aligned character. That costs a factor $1/p$, which is too much, so runs need the actual twists: the same decoupling.

**(c) $p$-adic Diophantine approximation.**
* *What it gives.* A relation of bounded complexity (bounded support, coefficients and level spread) is a polynomial congruence $G(m)\equiv0\pmod{p^d}$ in the block index. By Ridout's theorem (or the $p$-adic subspace theorem), such a relation can hold at precision $d\ge(1+\varepsilon)\mu\log_pm$ only for finitely many $m$, where $\mu$ is the largest root multiplicity.
* *Why it does not close.*
  * For windows of fixed depth that range is empty once $m$ is large, so the statement says nothing there.
  * At the depths the bootstrap needs, the relevant relations have degree growing like $p$ times the depth. No uniform version of these theorems exists for such families.
  * The theorems are also ineffective.

**Where this leaves the problem.** All three routes end at the same statement: levels at high precision decouple, uniformly along the chain. The cleanest form is the summability of $d_L$ in (a). It is still unproved for every prime.

## 17. What averaging over $k$ leaves: positions $p$-adically close to the start

The corollary of §11 needs only the sums $\sum_kW_{k,J(k)}$. §14 and the remark at the end of §15 showed that, away from gates, such sums are class averages over the windows' positions. This section works out exactly which windows averaging cannot reach. The answer is a sparse, explicit family: windows at positions that are $p$-adically much closer to $0$ than their size suggests. They are perturbations of the start of the problem.

**Lemma (first-order gate formula, *proved*).** Let $n=c\,p^r$ with $p\nmid c$, and put $nH_j=\sum_{i\le j}n/i$, which lies in $p^{\,r-\lfloor\log_pj\rfloor}\mathbb Z_p$. Then
$$\frac{u((n+j)!)}{u(n!)}\equiv u(j!)\,(1+nH_j)\pmod{p^{\,2(r-\lfloor\log_pj\rfloor)}},\qquad\frac{u((n-1-i)!)}{u(n!)}\equiv\frac{(-1)^i}{c\,u(i!)}\,(1+nH_i)\pmod{p^{\,2(r-\lfloor\log_pi\rfloor)}}.$$

*Proof.* Expand the products $\prod_{i\le j}(1+n/i)$ and $\prod_{t\le i}(1-n/t)^{-1}$ of §15 to first order. Every term of order two or more has valuation at least $2(r-\lfloor\log_p\cdot\rfloor)$. ∎

This was checked with exact integers for the first $40p$ terms at $(p,r,c)=(13,8,1)$, $(13,8,5)$, $(13,9,2)$, $(13,10,7)$, $(29,6,1)$, $(29,7,3)$, $(29,8,17)$ and $(5,10,2)$, with no mismatch. The lemma of §15 is its zeroth-order truncation. So a window next to a gate is a window of the sequence $(n+1)(n+2)\cdots(n+j)$ restarted at the $p$-adic point $n$. To first order it depends on $n$ only through the twist $c^{-1}$ and the linear terms $c\,p^rH_i$.

**Which windows averaging reaches (in the model).** Write $L=\log_pK$ for the block $K\le k<2K$, $\rho_p=p(3/4)^p$ for the model's factor per present level, and $\gamma_p=\log_p(1/\rho_p)$.
* *Averaging needs depth at most $L$.* A window depends on its position modulo about $p^J$ (§15). Its positions run through complete residue systems only if $J\le L-O(\log L)$.
* *Generic windows need $L/\gamma$ present levels.* The block contains about $K$ windows, each of size about $\rho^P$ with $P$ present levels. Their sum is $O(K^{-\delta})$ only if $P\ge(1+\delta)L/\gamma$. Together with the first point this needs $\gamma>1$, which holds from $p=23$ on (as in §15).
* *Gate windows need the same, plus the gap.* At a gate of depth $r$ the $r-1$ missing levels cost $p^{r-1}$, and gates of depth $r$ are rarer by about $p^{-r}$. These cancel, so a gate window also needs $L/\gamma$ present levels, and its depth is about $r+L/\gamma$. It depends on $c$ modulo about $p^{J-r}$, and the block contains about $K/p^r$ gates of depth $r$. So averaging over $c$ works exactly when $r\le(1-1/\gamma)L$.
* *What remains.* The gates with $r>(1-1/\gamma)L$: the positions $n=c\,p^r$ with $c<p^{\,r/(\gamma-1)}$. Equivalently, up to logarithmic factors, $|n|_p<n^{-(1-1/\gamma)}$. Each dyadic block contains about $K^{1/\gamma}$ such gates, each with $O(L)$ windows.

| $p$ | 13 | 23 | 29 | 41 | 53 | 101 |
|---|---|---|---|---|---|---|
| $\gamma_p$ | 0.46 | 1.11 | 1.48 | 2.18 | 2.84 | 5.30 |
| windows left per block, $K^{1/\gamma}$ | all | $K^{0.90}$ | $K^{0.68}$ | $K^{0.46}$ | $K^{0.35}$ | $K^{0.19}$ |
| left: gates $c\,p^r$ with $c<$ | — | $p^{9.1r}$ | $p^{2.1r}$ | $p^{0.85r}$ | $p^{0.54r}$ | $p^{0.23r}$ |

**These windows are perturbations of the start.** For $\gamma\ge2$, that is $p\ge41$, a remaining window has depth at most about $r+L/\gamma\le2r$. So the first-order formula describes it completely:
* a start window of depth $j_0$ (the levels of $0!,1!,2!,\dots$, as in §15);
* $r-1$ missing levels;
* a reflected start window with units $(-1)^i/u(i!)$, corrected by the linear terms $c\,p^rH_i$.

These are windows of the factorial sequence restarted at integer points that are $p$-adically very close to $0$ compared with their size. So **averaging over window positions cannot remove the integer start**. It localizes the open step to a $p$-adic neighbourhood of the start, whose radius is tied to the size of the position by the exponent $1-1/\gamma$. Durfee's measure-theoretic results (§11.1 of his note) concern Haar-almost-every start. They speak to the averaged part. The integer start enters only through this family.

**Why the family does not average out.** Fix $r$ and substitute $\eta=\xi c^{-1}$. A level below the gate then contributes $M\big(\eta/(u(i!)p^m)+\eta cH_i/(u(i!)p^{m-r})\big)$. In the lazy expansion of §8, each relation $\varepsilon$ gives a geometric sum in $c$. So sums over $1\le c<C$ are incomplete exponential sums, as in the Pólya–Vinogradov method. Completing them, however, costs a sum over all characters with absolute values inside, and that destroys the cancellation the window needs. So the family needs a decoupling bound of its own.

**Data at the shells** ([fourier/sisfrom.c](fourier/sisfrom.c), [fourier/shells.py](fourier/shells.py), [logs/shell_windows.log](logs/shell_windows.log)). `sisfrom.c` is `sis.c` with the factorial loop started just below the window. A common unit factor does not change a window sum, so the results are the same. It agrees with `sis.c` within one standard error at $(p,k)=(13,30941)$ and $(29,10^5)$, and a window at $k\approx10^{11}$ now costs seconds.
* *The shells of Durfee's reduction.* These are the gates $c\cdot13^r$ with $r=8,9,10$ and $c=1,2,7$, where $k$ runs from $6.8\cdot10^7$ to $8\cdot10^{10}$, sampled at depth $24$ with $j_0=1,2,3,5$. The $36$ windows lie in $[1.014,1.404]$ of the model. The top part equals $R_{\rm start}(j_0)$ to within $0.0014$, against a relative standard error of $0.002$. The levels below the gate contribute $1.014$–$1.029$.
* *$p=29$.* The gates $c\cdot29^r$ with $r=6,7,8$ and $c=1,2,17$, at depth $18$, give $36$ windows in $[0.930,1.468]$. The top part matches $R_{\rm start}$ to within $0.0027$, and the part below the gate contributes $1.011$–$1.032$.
* *Generic windows* at $k=10^8,\dots,10^{11}$ (two positions each) lie in $[0.93,1.22]$ for $p=13$ and $[0.78,1.05]$ for $p=29$.

So nothing changes at the gate depths that Durfee's reduction leaves open: the excess at a gate is still exactly the excess at the start, and the levels below the gate still add 1–3%.

*A bug caught by the lemma.* A first run of $p=29$ at depth $24$ gave top parts far from $R_{\rm start}$, which the lemma of §15 forbids. The cause was that `mulmod` in `sis.c` needs $p^J<2^{90}$, and $29^{24}\approx2^{117}$. Both programs now refuse such depths. Earlier runs are not affected, since $p=13$ used $J\le24$ ($13^{24}\approx2^{89}$) and $p=29$ used $J\le18$.

**Where this leaves the problem.** Conjecture W, and hence part 2 for one prime, follows from two statements, neither of them proved:
* a Haar-averaged decoupling statement for windows at generic positions and at gates of moderate depth. This is where the isometry argument of §14 and Durfee's measure-theoretic tools apply;
* decoupling for the explicit family of windows at positions $p$-adically close to the start. For $p=13$, where $\gamma<1$, averaging reaches nothing, so every window still needs its own bound, as in Conjecture W.
