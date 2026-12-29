# Strict Concavity of the Entropy Rate on the Fibonacci Semigroup (MO 96347)

> **Provenance & review status:** AI-generated mathematical proof and exact rational verification scripts, organized and independently audited/replayed by a non-specialist undergraduate. Not peer-reviewed. Shared for independent verification and reference rather than submitted directly to MathOverflow (see [MathOverflow's generative-AI policy](https://mathoverflow.net/help/gen-ai-policy)).

## Statement

For the first question of [MathOverflow #96347](https://mathoverflow.net/questions/96347/entropy-of-bernoulli-walks-on-semi-groups) (Neunhäuserer, 2012), consider the Fibonacci semigroup
$$
\langle L, R \mid LRR = RLL \rangle
$$
with independent Bernoulli steps $\Pr(R) = p$ and $\Pr(L) = 1 - p$, and let $\mathcal{H}(p)$ denote the entropy rate (in natural logarithms) of the position after $n$ steps.

**Corollary.** *The entropy rate $\mathcal{H}(p)$ is strictly concave on $[0, 1]$, strictly increasing on $[0, 1/2]$, strictly decreasing on $[1/2, 1]$, and uniquely maximized at $p = 1/2$. Moreover, with $h(p) = -p\log p - (1-p)\log(1-p)$,*
$$
\mathcal{H}(1/2) - \mathcal{H}(p) \ge \frac{\log 2 - h(p)}{20} \ge \frac{(p - 1/2)^2}{10}
\qquad (p \in [0, 1]).
$$
*(Under the weaker original bound $uH_n'' < -n/100$, the constants $20, 10$ are replaced by $100, 50$.)*

The proof uses only the $d = 2$ instance (weights $1, 2, 3, 5, \dots$, which requires only the 7 basic states $T^r\{v_0\}$) from the [companion proof](proof_fibonacci_concavity.md). Part 2 of MO #96347 (other finitely generated semigroups) is not addressed here.

---

## 1. Exact Identification of Finite-Length Distributions

The equivalence between the Fibonacci graph, the Fibonacci semigroup, and Garsia entropy at $p = 1/2$ is classical; see [Sidorov and Vershik, §3.1](https://arxiv.org/pdf/math/9612223#page=27) (in particular Propositions 3.1 and 3.2). The counting argument below tracks arbitrary Bernoulli biases $p \in [0, 1]$.

Let $F_1 = F_2 = 1$ and $F_{j+2} = F_{j+1} + F_j$. Encode $L, R$ by $0, 1$, and assign a word $b_n \cdots b_1 \in \{0, 1\}^n$ the integer weight
$$
V(b_n \cdots b_1) = \sum_{j=1}^n F_{j+1} b_j,
$$
with weights $F_2, F_3, \dots, F_{n+1} = 1, 2, 3, 5, \dots$ from right to left. Since $F_{k+2} = F_{k+1} + F_k$, applying the defining relation $011 = 100$ at any position preserves $V$; hence semigroup-equivalent words have equal values of $V$.

Conversely, repeatedly rewriting any occurrence of $011$ to $100$ strictly increases lexicographic order among words of fixed length $n$, so the rewriting process terminates in finitely many steps at a word avoiding `011`. Every word of length $n$ avoiding `011` is either $1^n$, or begins with a (possibly empty) run of $1$'s followed by a first $0$ and a suffix of length $j \in \{0, \dots, n-1\}$ containing no consecutive $1$'s (`11`). Let $c_j$ be the number of length-$j$ binary strings without `11`: clearly $c_0 = 1 = F_2$ (the empty string), $c_1 = 2 = F_3$ (`0` and `1`), and conditioning on the first bit gives $c_j = c_{j-1} + c_{j-2} = F_{j+2}$. Thus the total number of terminal words of length $n$ is
$$
1 + \sum_{j=0}^{n-1} F_{j+2} = F_{n+3} - 1.
$$
On the other hand, the attainable integer sums $V$ lie in $\{0, 1, \dots, \sum_{j=1}^n F_{j+1}\} = \{0, 1, \dots, F_{n+3} - 2\}$ and attain **every** integer in this range (by induction, since each new weight $F_{k+1}$ satisfies $F_{k+1} \le 1 + \sum_{j=1}^{k-1} F_{j+1} = F_{k+2} - 1$, adding $F_{k+1}$ creates no gap). Because every one of the $F_{n+3} - 1$ values has at least one terminal representative and there are exactly $F_{n+3} - 1$ terminal words, each value has a **unique** terminal representative. Therefore two words of length $n$ represent the same semigroup element if and only if they have the same value $V$ (without needing to assume confluence in advance).

Although individual words such as $011$ and $100$ have different probabilities when $p \ne 1/2$, the equivalence classes of length-$n$ words coincide verbatim with the level sets of $V$. Reversing the order of i.i.d. $\mathrm{Bernoulli}(p)$ bits does not change the distribution, so the position entropy after $n$ steps equals the $d = 2$ entropy $H_n(p)$ of $\sum_{j=1}^n F_{j+1} B_j$ from [`proof_fibonacci_concavity.md`](proof_fibonacci_concavity.md). In particular, $H_n(p) = H_n(1 - p)$.

---

## 2. Preserving Strict Concavity in the Limit

Concatenating two independent words of lengths $m$ and $n$ produces a semigroup element determined by the two block elements, so $H_{m+n}(p) \le H_m(p) + H_n(p)$. By Fekete's subadditivity lemma, the entropy rate
$$
\mathcal{H}(p) = \lim_{n \to \infty} \frac{H_n(p)}{n}
$$
exists for every $p \in [0, 1]$ (with $\mathcal{H}(0) = \mathcal{H}(1) = 0$) and satisfies $\mathcal{H}(p) = \mathcal{H}(1 - p)$.

From [`proof_fibonacci_concavity.md`](proof_fibonacci_concavity.md) (at $d = 2$, where only the 7 basic states $T^r\{v_0\}$, $0 \le r \le 6$, occur), we have for every $n \ge 1$ and $0 < p < 1$,
$$
p(1-p)\,H_n''(p) < -\frac{n}{20}
$$
(verified independently by [`verify_fibonacci_strict.py`](verify_fibonacci_strict.py) / [`matrix_strict_run.txt`](matrix_strict_run.txt) and by [`audit_fibonacci.py`](audit_fibonacci.py) / [`audit_run.txt`](audit_run.txt); [`verify_fibonacci.py`](verify_fibonacci.py) / [`matrix_run.txt`](matrix_run.txt) alone suffices for the weaker constant $1/100$).

Pointwise limits of strictly concave functions can lose strict concavity, so we subtract a uniform strictly concave comparison term first. Since $p(1-p)h''(p) = -1$, each function
$$
\varphi_n(p) := \frac{H_n(p)}{n} - \frac{h(p)}{20}
$$
satisfies $\varphi_n''(p) < 0$ on $(0, 1)$ and is continuous on $[0, 1]$, hence is concave on $[0, 1]$. Passing to the pointwise limit in the three-point concavity inequality $\varphi_n((1-\lambda)x + \lambda y) \ge (1-\lambda)\varphi_n(x) + \lambda\varphi_n(y)$ shows that $\mathcal{H} - h/20$ is concave on $[0, 1]$—with no exchange of differentiation and limits.

Adding back the strictly concave function $h/20$ proves that $\mathcal{H}$ is **strictly concave** on $[0, 1]$. By symmetry $\mathcal{H}(p) = \mathcal{H}(1-p)$, $\mathcal{H}$ has its unique global maximum at $p = 1/2$, is strictly increasing on $[0, 1/2]$, and is strictly decreasing on $[1/2, 1]$.

Finally, applying symmetry and midpoint concavity to $\mathcal{H} - h/20$ at $p$ and $1 - p$ gives
$$
\mathcal{H}(1/2) - \frac{\log 2}{20} \ge \mathcal{H}(p) - \frac{h(p)}{20},
$$
so
$$
\mathcal{H}(1/2) - \mathcal{H}(p) \ge \frac{\log 2 - h(p)}{20} \ge \frac{(p - 1/2)^2}{10},
$$
where the second inequality uses $h'(1/2) = 0$ and $h''(p) = -1/(p(1-p)) \le -4$ on $(0, 1)$ (extending to $p \in \{0, 1\}$ by continuity). Replacing $20$ by $100$ gives the weaker bound $\mathcal{H}(1/2) - \mathcal{H}(p) \ge (\log 2 - h(p))/100 \ge (p - 1/2)^2 / 50$. $\blacksquare$

---

## 3. Remark: Hausdorff Dimension of Biased Golden-Ratio Bernoulli Convolutions

Let $\beta = (1+\sqrt{5})/2$ be the golden ratio and let $\nu_{\beta, p}$ be the biased Bernoulli convolution, i.e., the distribution of $\sum_{k=1}^\infty \beta^{-k} B_k$ with $B_k \stackrel{\text{i.i.d.}}{\sim} \mathrm{Bernoulli}(p)$. To see that the finite-prefix collision classes of $\sum_{k=1}^n \beta^{-k} B_k$ coincide with the equivalence classes in $\langle L, R \mid LRR = RLL\rangle$, write $\beta^n \sum_{k=1}^n \beta^{-k} b_{n+1-k} = \sum_{j=1}^n b_j \beta^{j-1}$ for a word $b_n \cdots b_1 \in \{0, 1\}^n$. Setting $F_0 = 0, F_{-1} = 1$, induction from $\beta^2 = \beta + 1$ gives $\beta^{j-1} = F_{j-1}\beta + F_{j-2}$ for all $j \ge 1$, so $\sum_{j=1}^n b_j \beta^{j-1} = A\beta + B$ with integers $A = \sum_{j=1}^n F_{j-1} b_j$ and $B = \sum_{j=1}^n F_{j-2} b_j$. Since $\beta \notin \mathbb{Q}$, equal $\beta$-sums force equal $(A, B)$, hence equal $V = 2A + B = \sum_{j=1}^n (2F_{j-1} + F_{j-2}) b_j = \sum_{j=1}^n F_{j+1} b_j$, which by Section 1 implies equivalence in $\langle L, R \mid LRR = RLL\rangle$. Conversely, the relation $011 = 100$ preserves $\sum_{j=1}^n b_j \beta^{j-1}$ because $\beta^2 = \beta + 1$. Reversing the i.i.d. bit order preserves distributions, so the Garsia entropy $H(\beta, p) = \lim_{n\to\infty} \frac{1}{n} H\!\left(\sum_{k=1}^n \beta^{-k} B_k\right)$ equals $\mathcal{H}(p)$ for every $p \in [0, 1]$.

By Hochman's theorem on self-similar measures with algebraic contraction ratios ([Hochman, 2014](https://doi.org/10.4007/annals.2014.180.2.7); see also [Akiyama–Feng–Kempton–Persson, 2020](https://arxiv.org/abs/1801.07118), Section 1.2), for every $p \in (0, 1)$,
$$
\dim_{\mathrm{H}}(\nu_{\beta, p}) = \min\left\{\frac{H(\beta, p)}{\log \beta},\ 1\right\}.
$$
By [Alexander and Zagier, 1991](https://doi.org/10.1112/jlms/s2-44.1.121), $H(\beta, 1/2) / \log \beta \approx 0.995713 < 1$. Together with our corollary $\mathcal{H}(p) \le \mathcal{H}(1/2) < \log\beta$, the minimum never truncates at $1$ (and at $p \in \{0, 1\}$, $\nu_{\beta, p}$ is a point mass with $\dim_{\mathrm{H}} = 0 = \mathcal{H}(p)/\log\beta$). Therefore,
$$
\dim_{\mathrm{H}}(\nu_{\beta, p}) = \frac{\mathcal{H}(p)}{\log \beta} \qquad (p \in [0, 1]),
$$
and the Hausdorff dimension function $p \mapsto \dim_{\mathrm{H}}(\nu_{\beta, p})$ is **strictly concave** on $[0, 1]$ with unique maximum at $p = 1/2$. This confirms, for the golden-ratio family, the second motivation stated in Section 1 of [Neunhäuserer, arXiv:2609.05546v2](https://arxiv.org/abs/2609.05546).

---

## References

1. J. Neunhäuserer, *Entropy of Bernoulli walks on semi-groups*, [MathOverflow #96347](https://mathoverflow.net/questions/96347/entropy-of-bernoulli-walks-on-semi-groups), May 2012.
2. J. Neunhäuserer, *Random walks on infinite self-similar graphs*, Electron. J. Probab. 12 (2007), no. 46, 1258–1275, [doi:10.1214/EJP.v12-448](https://doi.org/10.1214/EJP.v12-448).
3. J. Neunhäuserer, *Recursive overlap Bernoulli distributions and an entropy concavity conjecture*, [arXiv:2609.05546v2](https://arxiv.org/abs/2609.05546), September 2026.
4. J. C. Alexander and D. Zagier, *The entropy of a certain infinitely convolved Bernoulli measure*, J. London Math. Soc. (2) 44 (1991), 121–134, [doi:10.1112/jlms/s2-44.1.121](https://doi.org/10.1112/jlms/s2-44.1.121) ([MPIM PDF](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.1112/jlms/s2-44.1.121/fulltext.pdf)).
5. N. Sidorov and A. Vershik, *Ergodic properties of Erdős measure, the entropy of the goldenshift, and related problems*, Monatsh. Math. 126 (1998), 215–261, [arXiv:math/9612223](https://arxiv.org/abs/math/9612223) (§3.1 & Prop. 3.2 at [PDF p. 27](https://arxiv.org/pdf/math/9612223#page=27)).
6. M. Hochman, *On self-similar sets with overlaps and inverse theorems for entropy*, Ann. of Math. (2) 180 (2014), 773–822, [doi:10.4007/annals.2014.180.2.7](https://doi.org/10.4007/annals.2014.180.2.7).
7. S. Akiyama, D.-J. Feng, T. Kempton, and T. Persson, *On the Hausdorff dimension of Bernoulli convolutions*, Int. Math. Res. Not. IMRN (2020), [doi:10.1093/imrn/rny209](https://doi.org/10.1093/imrn/rny209) / [arXiv:1801.07118](https://arxiv.org/abs/1801.07118).
