# Erdős #404: reductions and structure

**Mateo Cebrián Fraile** · 28 December 2026 · Proofs of elementary reductions. Nothing here resolves the problem.

Throughout, $p$ is a prime, $v=v_p$, and for an integer $a\ge1$
$$M(a,p)=\sup\{v(\textstyle\sum_{n\in S}n!) : S\subset\mathbb N \text{ finite},\ \min S=a\}\in\mathbb N\cup\{\infty\}.$$
This is $f(a,p)$ of [problem 404](https://www.erdosproblems.com/404) and $M(a,p)$ of Bado [Ba26].

The problem has two parts.
1. For which $a,p$ is $M(a,p)$ finite, and how does it behave?
2. Is there a prime $p$ and an infinite sequence $a_1<a_2<\cdots$ with $v(\sum_{i\le k}a_i!)\to\infty$?

## 1. Part 2 is the existence of an infinite value

**Lemma 1.** For a fixed prime $p$ the following are equivalent.
1. There is an infinite sequence $a_1<a_2<\cdots$ of positive integers with $v(\sum_{i\le k}a_i!)\to\infty$.
2. There is an infinite set $S$ of positive integers with $\sum_{n\in S}n!=0$ in $\mathbb Z_p$.
3. $M(a,p)=\infty$ for some $a\ge1$.

*Proof.* (1⇒2) Since $v(a_i!)\to\infty$ the series converges in $\mathbb Z_p$. Its sum is the limit of the partial sums, which is $0$.
(2⇒1) List $S$ increasingly. The $k$-th partial sum equals minus the tail, so its valuation is at least $v(a_{k+1}!)\to\infty$.
(1⇒3) Take $a=a_1$. The finite sets $\{a_1,\dots,a_k\}$ have valuations tending to infinity.
(3⇒2) For each $K$ choose a finite $S_K$ with $\min S_K=a$ and $v(\sum_{S_K})\ge K$. Let $N_K$ be the least $n$ with $v(n!)\ge K$. Deleting the elements $\ge N_K$ does not change the sum modulo $p^K$, so we may assume $S_K\subset[a,N_K)$. By compactness of $\{0,1\}^{\mathbb N}$ a subsequence of the indicator vectors converges to the indicator of a set $S_\infty\ni a$. For each $K$ some $S_{K'}$ with $K'\ge K$ agrees with $S_\infty$ on $[a,N_K)$. Hence $\sum_{n\in S_\infty,n<N_K}n!\equiv\sum_{S_{K'}}n!\equiv0\pmod{p^K}$, so $\sum_{S_\infty}n!=0$. A finite set has a positive sum, so $S_\infty$ is infinite. ∎

So part 2 asks whether some $M(a,p)$ is infinite. The value $M(a,p)$ is exactly the quantity in part 1, so a classification of the infinite values answers both parts at once.

## 2. A subset-sum criterion without intermediate conditions

**Lemma 2.** $M(a,p)\ge K$ if and only if $-a!$ is congruent modulo $p^K$ to a sum of distinct $n!$ with $a<n<N_K$.

This is immediate, since every $n\ge N_K$ contributes $0$ modulo $p^K$. Bado's Proposition 2.1 is the same statement after division by $a!$.

The point is that no condition is imposed at intermediate levels. A search that kills one $p$-adic digit at a time must keep each partial sum divisible by the next attainable power of $p$. These constraints are consequences of the final congruence, because all later terms have higher valuation.

## 3. Layers, gates and a one-dimensional dynamical system

$v(n!)$ is constant on each block $[jp,jp+p)$, with value $L_j$, and $L_{j+1}-L_j=1+v(j+1)$. A block whose successor jumps by $s\ge2$ ends just below a multiple of $p^s$. Bado's Corollary 4.4 shows that every obstruction beyond the first layer sits at such a jump.

**Lemma 3 (gate dynamics).** For a set $S$ with $\min S=a$ put $R(n)=\big(\sum_{m\in S,m<n}m!\big)/n!$ and $\varepsilon_n=\mathbf 1[n\in S]$. Then
$$R(a+1)=\frac1{a+1},\qquad R(n+1)=\frac{R(n)+\varepsilon_n}{n+1}.$$
Moreover $M(a,p)=\infty$ if and only if some choice of $\varepsilon_n\in\{0,1\}$ for $n>a$ keeps $R(n)\in\mathbb Z_p$ for all $n>a$.

*Proof.* The recursion is $R(n+1)(n+1)!=R(n)n!+\varepsilon_nn!$. If every $R(n)$ is integral then the partial sums $R(n)n!$ have valuations at least $v(n!)\to\infty$. Conversely, if $M(a,p)=\infty$, Lemma 1 gives an infinite $S$ with sum $0$. Then $R(n)n!$ is minus the tail from $n$, which has valuation at least $v(n!)$. ∎

If $p\nmid n+1$ the step is an invertible affine map of $\mathbb Z_p$ for either choice of $\varepsilon_n$. If $p\mid n+1$ the step is a **gate**: it keeps $R$ integral exactly when
$$R(n)\equiv0\ \text{ or }\ R(n)\equiv-1\pmod{p^{v(n+1)}}.$$
So the problem is to steer one $p$-adic number through gates at every multiple of $p$. A gate at a multiple of $p^s$ prescribes $s$ digits at once, with only two admissible patterns. In particular $M(a,p)=v(a!)$ whenever $p\mid a+1$, since already $R(a+1)\notin\mathbb Z_p$. Bado's lifting theorem says that gates with $v(n+1)=1$ can always be passed when they are approached through a full layer.

## 4. The structure next to a deep gate

**Lemma 4 (reflection).** Let $v(D)=s\ge1$ and $1\le m\le D$. Then
$$\frac{(D-m)!}{(D-1)!}=\frac{(-1)^{m-1}}{(m-1)!}\prod_{t=1}^{m-1}\Big(1-\frac Dt\Big)^{-1},$$
and the factor with index $t$ is $\equiv1\pmod{p^{\,s-v(t)}}$.

*Proof.* $(D-1)!/(D-m)!=\prod_{t=1}^{m-1}(D-t)=\prod_{t}(-t)(1-D/t)$, and $v(D/t)=s-v(t)$. ∎

So, after the normalisation by $(D-1)!$, the last layer below a gate of depth $s$ is $\{(-1)^{m-1}/(m-1)!:1\le m\le p\}$ modulo $p^s$. This is the same for every gate of depth at least $s$. Layers further down are fixed only to a lower relative precision $p^{s-\lfloor\log_p(m-1)\rfloor}$. Bado's sets $E_h$ are the mirror image of this statement on the side of $a$.

The pair $\{D-2,D-1\}$ always passes the gate exactly, since $(D-2)!+(D-1)!=(D-2)!\,D$. This gives Bado's Proposition 8.1. It requires the incoming state to be already divisible by $p^s$.

## 5. Heuristic: $p=2$ is critical and odd primes are supercritical

Each block offers $2^p$ choices and its gate imposes $1+v(j+1)$ digits. If the gates acted on independent uniformly distributed digits, the number of surviving choice sequences would grow at the mean logarithmic rate
$$\lambda_p=p\log2-\frac p{p-1}\log p,$$
because $\mathbb E[1+v(j+1)]=p/(p-1)$. Then $\lambda_2=0$, $\lambda_3=0.431\ldots$, $\lambda_5=1.454\ldots$, $\lambda_7=2.58\ldots$

For odd $p$ this is a supercritical branching heuristic, so infinite values should exist for many $a$. For $p=2$ it is critical: survival to depth $K$ should become rarer but possible over long stretches. This fits Lin's $M(2,2)=254$ and the exact values $548$, $828$ and $1533$ found below, and also $M(34,2)\ge2000$. See [EVIDENCE.md](EVIDENCE.md).

## References

[Ba26] I. O. Bado, *Automatic p-adic lifting and exact values for factorial subsums*, Int. J. Adv. Math. Sci. 12(2) (2026), 127–136.
[Li76] S. Lin, Bell Laboratories memorandum on sums of distinct factorials (1976), as cited on the problem page.
