# Strict Entropy Concavity for the Fibonacci Recurrence in MO 514729

> **Provenance & review status:** AI-generated mathematical proof and exact rational verification scripts, organized and independently audited/replayed by a non-specialist undergraduate. Not peer-reviewed. Shared for independent verification and reference rather than submitted directly to MathOverflow (see [MathOverflow's generative-AI policy](https://mathoverflow.net/help/gen-ai-policy)).

## Theorem and Scope

Let $a_1 = 2$, $a_2 = d + 2$ for an arbitrary positive integer $d \ge 1$, and
$$
a_{n+1} = a_n + a_{n-1} + 1 \qquad (n \ge 2).
$$
Define probability vectors $P_n(p) \in \mathbb{R}^{a_n}$ recursively by $P_1(p) = (p, 1-p)$ and $P_{n+1}(p) = p\,L(P_n(p)) + (1-p)\,R(P_n(p))$, where $L, R$ pad with zeros on the right and left respectively, as in [MathOverflow #514729](https://mathoverflow.net/questions/514729/a-recursive-overlap-construction-of-finite-bernoulli-sum-laws-and-an-entropy-con) and [Neunhäuserer, arXiv:2609.05546v2](https://arxiv.org/abs/2609.05546) (Conjecture 3.1). Write $H_n(p)$ for the Shannon entropy of $P_n(p)$ in natural logarithms, with $0\log 0 = 0$.

**Theorem.** *For every integer $d \ge 1$, every $n \ge 1$, and every $p \in (0, 1)$,*
$$
p(1-p)\,H_n''(p) < -\frac{n}{20}
$$
*(and in particular the original manuscript bound $p(1-p)\,H_n''(p) < -n/100$). Consequently, $H_n$ is strictly concave on $[0, 1]$ with unique maximum at $p = 1/2$.*

The case $d = 2$ (equivalently $a_0 = 1, a_1 = 2$) is the Fibonacci graph sequence discussed on page 2 of [arXiv:2609.05546v2](https://arxiv.org/abs/2609.05546). The proof reduces all $(d, n)$ to 37 finite rational-interval estimates on $[1/256, 1/2]$, verified independently by two pure-rational Python scripts with no floating-point operations. The method relies on the two-step overlap structure of the Fibonacci recurrence and does not cover $a_n = n^2 + 1$, general increasing sequences $(a_n)$, or arbitrary positive weights with $m \ge 7$ summands.

---

## 1. How the Overlaps Repeat

Put $q = 1 - p$, $u = pq$, and $h(p) = -p\log p - q\log q$ (so $u h'' = -1$). Reversing the mass vector replaces $P_n(p)$ by the distribution $f_n$ of $S_n = \sum_{j=1}^n w_j B_j$, where $B_1, \dots, B_n \stackrel{\text{i.i.d.}}{\sim} \mathrm{Bernoulli}(p)$ and the step weights $w_j = a_j - a_{j-1}$ ($j \ge 2$, $w_1 = 1$) satisfy
$$
w_1 = 1, \quad w_2 = d, \quad w_3 = 3, \quad w_j = w_{j-1} + w_{j-2} \quad (j \ge 4).
$$
Flipping all bits yields $H_n(p) = H_n(q)$, so it suffices to prove the bound on $0 < p \le 1/2$. Write $M_j = \sum_{i=1}^j w_i = a_j - 1$ ($M_0 = 0$). By induction,
$$
w_j = M_{j-2} + 2 \quad (j \ge 3), \qquad w_j - w_{j-1} = w_{j-2} \quad (j \ge 4),
$$
and in particular $w_{k+2} - M_{k-1} = w_k + 2 \ge 3 > 0$ for $k \ge 2$.

Merging two nonnegative masses $a, b$ loses Shannon entropy
$$
g(a, b) = (a+b)\log(a+b) - a\log a - b\log b,
$$
which is symmetric, concave, degree-1 homogeneous, and vanishes on both coordinate axes. For $k \ge 2$, let $\mathcal{X}_k$ be the multiset of ordered pairs $(f_k(x), f_k(w_k + x))$ for $0 \le x \le M_{k-1}$ (extending $f_k$ by $0$ outside its support), and write $\langle F \rangle_X = \sum_{v \in X} F(v)$. Then
$$
H_n - H_{n-1} = h - u\langle g \rangle_{\mathcal{X}_{n-2}} \qquad (n \ge 4). \tag{1}
$$
Indeed, recording $(S_{n-1}, B_n)$ adds entropy $h$, and the only sites receiving mass from both $B_n = 0$ and $B_n = 1$ are $w_n + x$ with $0 \le x \le M_{n-1} - w_n = M_{n-3}$. Since $x \le M_{n-3} < w_{n-1}$ and $w_n + x > M_{n-2}$, the two colliding masses are $q f_{n-1}(w_n + x) = u f_{n-2}(w_{n-2} + x)$ and $p f_{n-1}(x) = u f_{n-2}(x)$. Applying homogeneity of $g$ and summing over $x$ gives (1).

Viewing pairs as column vectors, set $v_0 = (q, p)^{\mathsf{T}}$, $v_1 = (1, 1)^{\mathsf{T}}$, $v_2 = (p, q)^{\mathsf{T}}$, and define
$$
L = \begin{pmatrix} q^2 & 0 \\ u & u \end{pmatrix}, \qquad
R = \begin{pmatrix} u & u \\ 0 & p^2 \end{pmatrix}, \qquad
c_X = 1 - \sum_{(a,b) \in X} (qa + pb).
$$
Let $TX = LX \uplus RX \uplus \{c_X v_0\}$ (multiset union). If the coordinate sums $A_X = \sum a$ and $B_X = \sum b$ satisfy $A_X, B_X \le 1$, then $c_X \ge 0$ and $A_{TX} = q + uA_X \le 1,\ B_{TX} = p + uB_X \le 1$, so $T$ can be iterated indefinitely.

For every degree-1 homogeneous function $F$ and every $k \ge 2$,
$$
\langle F \rangle_{\mathcal{X}_{k+2}} = \langle F \rangle_{T\mathcal{X}_k}. \tag{2}
$$
To prove (2), split the indices $0 \le x \le M_{k+1}$ of $\mathcal{X}_{k+2}$ into three disjoint blocks (since $M_{k-1} < w_{k+2}$):
- left block $x = y$ ($0 \le y \le M_{k-1}$): expanding $f_{k+2}$ twice via $f_j(x) = q f_{j-1}(x) + p f_{j-1}(x - w_j)$ gives $(q^2 a, u(a+b))^{\mathsf{T}} = L(a,b)^{\mathsf{T}}$, where $a = f_k(y),\ b = f_k(w_k + y)$;
- right block $x = w_{k+2} + y$ ($0 \le y \le M_{k-1}$): gives $(u(a+b), p^2 b)^{\mathsf{T}} = R(a,b)^{\mathsf{T}}$;
- middle block $M_{k-1} < x < w_{k+2}$: gives $f_{k+1}(x) v_0$, whose scalar weights sum to $1 - \sum_{(a,b) \in \mathcal{X}_k}(qa + pb) = c_{\mathcal{X}_k}$.

Define the operator $(\mathcal{B}F)(a,b) = F(Lv) + F(Rv) - (qa + pb)F(v_0)$ on degree-1 homogeneous functions $F$ vanishing on both coordinate axes. Because $L(a,0)^{\mathsf{T}} = qa\,v_0$ and $R(a,0)^{\mathsf{T}}$ lies on an axis (and symmetrically for $(0,b)^{\mathsf{T}}$), $\mathcal{B}F$ is again degree-1 homogeneous and vanishes on both axes. Hence $\langle F \rangle_{TX} = F(v_0) + \langle \mathcal{B}F \rangle_X$, and induction yields (with $F_j = \mathcal{B}^j g$, $P_r = \sum_{j=0}^r F_j(v_0)$, $P_{-1} = 0$)
$$
\langle g \rangle_{T^r X} = P_{r-1} + \langle F_r \rangle_X \qquad (r \ge 0). \tag{3}
$$
Call two multisets equivalent ($X \sim Y$) if they agree on all degree-1 homogeneous functions vanishing on both axes (allowing deletion of axis vectors and merging of proportional vectors). Equivalence is preserved by $T$.

Direct evaluation of $f_2$ (masses $q^2, u, u, p^2$ at $0, 1, d, d+1$, adding coincidences) and $\mathcal{X}_3$ (pairs $(qf_2(x) + pf_2(x-3),\ pf_2(x) + qf_2(x+3))$) shows that pairs at distance $3$ occur only for $d = 2, 3, 4$ and pairs at distance $6$ occur only for $d = 5, 6, 7$ (creating a nonzero midpoint vector $(pA, qB)$):

| Multiset | Values of $d$ | Equivalent multiset |
|---|---|---|
| $\mathcal{X}_2$ | $1$ | $T\{v_1\}$ |
| $\mathcal{X}_2$ | $d \ge 2$ | $\{v_0\}$ |
| $\mathcal{X}_3$ | $1$ or $d \ge 8$ | $\{v_0\}$ |
| $\mathcal{X}_3$ | $2, 3, 4$ | $T\{v_{d-2}\}$ |
| $\mathcal{X}_3$ | $5, 6, 7$ | $\{v_0, u v_{d-5}\}$ |

Every initial representative satisfies $A_X, B_X \le 1$. By (2) and (3), all $(d, n)$ with $n \ge 4$ reduce to the three infinite families $T^r\{v_0\}$ ($r \ge 0$), $T^r\{v_i\}$ ($i = 1, 2,\ r \ge 1$), and $T^r\{v_0, uv_i\}$ ($i = 0, 1, 2,\ r \ge 0$). Note that $d = 3$ (odd $n$) and $d = 1$ (even $n$) map into the same orbit $T^r\{v_1\}$.

---

## 2. Geometric Decay of Deep Overlaps and Curvature Bound

Define the linear curvature operator $\mathcal{K}[F] = -u(uF)''$ (primes denote $\partial_p$). By (1), $u(H_n - H_{n-1})'' = -1 + \mathcal{K}[\langle g \rangle_{\mathcal{X}_{n-2}}]$, so proving $u(H_n - H_{n-1})'' < -1/20$ (resp. $-1/100$) reduces to proving $\mathcal{K}[\langle g \rangle_{\mathcal{X}_{n-2}}] < 0.95$ (resp. $0.99$).

**Proposition (Curvature tail bound).** *Let $v = (a, b)^{\mathsf{T}} \in \{v_0, v_1, v_2, uv_0, uv_1, uv_2\}$ have common homogeneous degree $e \in \{1, 0, 1, 3, 2, 3\}$ in $(p, q)$. Then for all $j \ge 0$ and $p \in (0, 1)$,*
$$
\mathcal{K}[F_j(v)] \le \frac{2j + e + 2 + 3(j+1)^2}{4}\,2\sqrt{ab}\,\rho^j,
\qquad \rho = \sqrt{u(1 - 2u)} \le \frac{1}{\sqrt{8}}. \tag{4}
$$

*Proof.* Set $\delta G(a, b) = G(a, b) - G(a, 0) - G(0, b)$ and $\Delta_M(v) = \delta(g \circ M)(v)$, where $M$ ranges over words in $\{L, R\}$ (including $I$ at $j = 0$). Every such $M$ has positive column sums $A, B > 0$ and positive determinant (since $\det L = q^2 u > 0,\ \det R = p^2 u > 0$). On our test functions $\mathcal{B}G = \delta(G \circ L) + \delta(G \circ R)$; since $\Delta_M - g \circ M$ is linear on $\mathbb{R}_{\ge 0}^2$ and $\delta$ kills linear functions, $\mathcal{B}\Delta_M = \Delta_{ML} + \Delta_{MR}$, so by induction
$$
F_j(v) = (\mathcal{B}^j g)(v) = \sum_{|M| = j} \Delta_M(v). \tag{5}
$$

**Step 1 (Value decay).** Normalize the two columns of $M$ into probability vectors $s, t$ and write $x = Aa,\ y = Bb$. Expanding the logarithms gives $\Delta_M(v) = g(x, y) - \sum_{i=1}^2 g(x s_i, y t_i) \ge 0$ by concavity and homogeneity of $g$. By coordinatewise monotonicity of $g$, $\sum_{i=1}^2 g(x s_i, y t_i) \ge \sum_{i=1}^2 \min(s_i, t_i)\,g(x, y)$, with gap $1 - \sum_i \min(s_i, t_i) = |s_1 - t_1| = \det M / (AB)$ because $\det M > 0$. Since $\log(1+z) \le \sqrt{z}$ for $z > 0$ implies $g(x, y) \le 2\sqrt{xy}$, we obtain $0 \le \Delta_M(v) \le 2\sqrt{ab}\,D(M)$ with $D(M) = \det M / \sqrt{AB}$. Right multiplication yields column sums $(q^2 A + uB, uB)$ for $ML$ and $(uA, uA + p^2 B)$ for $MR$, whence Cauchy–Schwarz gives
$$
\frac{D(ML) + D(MR)}{D(M)}
= \sqrt{u}\left(q\sqrt{\frac{qA}{qA + pB}} + p\sqrt{\frac{pB}{qA + pB}}\right)
\le \sqrt{u(q^2 + p^2)} = \rho.
$$
Since $D(I) = 1$, summing over all words of length $j$ yields
$$
0 \le F_j(v) \le 2\sqrt{ab}\,\rho^j. \tag{6}
$$

**Step 2 (Positive integral representation and $p$-exponent span).** Put $N_v = M\operatorname{diag}(a, b)$ and $(U, V)^{\mathsf{T}} = N_v(x, y)^{\mathsf{T}}$. The Hessian of $g$ at $(U, V)$ is $-(V, -U)^{\mathsf{T}}(V, -U) / (UV(U+V))$, so the mixed partial derivative $\partial_x\partial_y g(U, V)$ equals $(\det N_v)^2 xy / (UV(U+V))$. Integrating on $[\varepsilon, 1]^2$ and letting $\varepsilon \downarrow 0$ by continuity and monotone convergence gives
$$
\Delta_M(v) = \int_0^1\!\!\int_0^1 \frac{(\det N_v)^2 xy}{UV(U+V)}\,dx\,dy. \tag{7}
$$
Let $I(\theta, x, y)$ denote the integrand in (7), where $\theta = \log(p/q)$ and $\mathcal{D} = \partial_\theta = u\partial_p$. Direct expansion gives $\mathcal{K}[I] = 2uI - (q-p)\mathcal{D}I - \mathcal{D}^2 I$; completing the square in $\mathcal{D}\log I$ shows that whenever $\mathcal{D}^2\log I \ge -C$,
$$
\mathcal{K}[I] \le \big(2u + (q-p)^2/4 + C\big)I = \big(\tfrac{1}{4} + u + C\big)I. \tag{8}
$$
For any homogeneous polynomial $W = \sum_i c_i p^i q^{m-i}$ with $c_i \ge 0$ (not all zero), normalizing the terms as a probability distribution on the index $i$ yields $\mathcal{D}\log W = \mathbb{E}[i] - mp$ and $\mathcal{D}^2\log W = \operatorname{Var}(i) - mu$.

For fixed $x, y > 0$, each of $U, V, U+V$ is such a nonnegative polynomial of homogeneous degree $m = 2j + e$. Observe the $p$-exponent spans:
- Every nonzero entry of $L = \begin{pmatrix}q^2 & 0\\ pq & pq\end{pmatrix}$ has $p$-exponent in $\{0, 1\}$, and every nonzero entry of $R = \begin{pmatrix}pq & pq\\ 0 & p^2\end{pmatrix}$ has $p$-exponent in $\{1, 2\}$.
- For all six initial vectors $v \in \{v_0, v_1, v_2, uv_0, uv_1, uv_2\}$ (multiplying by $u = pq$ adds $+1$ to both components' $p$-exponents), the $p$-exponents of the two components differ by at most $1$ (namely $\{0,1\}$ for $v_0,v_2$; $\{0\}$ for $v_1$; $\{1,2\}$ for $uv_0,uv_2$; $\{1\}$ for $uv_1$).
- Each matrix factor $L$ or $R$ increases the span of $p$-exponents across the two coordinates by at most $1$. By induction, after $j$ matrix factors, every polynomial $U, V, U+V$ has $p$-exponent range of width at most $j + 1$, hence $\operatorname{Var}(i) \le (j+1)^2 / 4$ (bounding squared deviation from the interval midpoint).

Meanwhile $(\det N_v)^2$ is a single monomial in $(p, q)$ of degree $4m$, so $\mathcal{D}^2\log((\det N_v)^2) = -4mu$. Combining the numerator and the three denominator factors gives
$$
\mathcal{D}^2\log I \ge -4mu + 3mu - \tfrac{3}{4}(j+1)^2 = -mu - \tfrac{3}{4}(j+1)^2.
$$
Moreover, $|\mathcal{D}\log I| \le 7m$ and $|\mathcal{D}^2\log I| \le m + 3(m^2+m)/4$ uniformly in $(x, y) \in (0, 1)^2$. On any compact $\theta$-interval containing a fixed $\theta_0$, Grönwall's inequality gives $I(\theta, x, y) \le e^{7m|\theta - \theta_0|} I(\theta_0, x, y)$, and the first two $\theta$-derivatives are likewise bounded by constant multiples of $I(\theta_0, x, y)$, which is integrable by (7). Hence differentiation under the integral sign is justified for every fixed finite $j$. Substituting $C = mu + \frac{3}{4}(j+1)^2$ and $u \le 1/4$ into (8), integrating over $(0,1)^2$, and summing over words via (6) proves (4). $\blacksquare$

---

## 3. Endpoints, Tail Bounds, and Finite Reduction

Set $A_j = (2j + 3 + 3(j+1)^2)/4 = (3j^2 + 8j + 6)/4$ (so $A_0 = 3/2,\ A_1 = 17/4,\ A_6 = 81/2,\ A_7 = 209/4$). Since $e = 1$ for $v_0, v_2$, $e = 0$ for $v_1$, $e \le 3$ for $uv_i$, and $\sqrt{ab} = \sqrt{u}$ for $v_0$, $\le 1$ for $v_1, v_2$, and $\le u$ for $uv_0, uv_1, uv_2$, Proposition (4) implies
$$
\mathcal{K}[F_j(v_0)] \le 2\sqrt{u}\,A_j\rho^j, \qquad
\mathcal{K}[F_j(v_i)] \le 2A_j\rho^j, \qquad
\mathcal{K}[F_j(uv_i)] \le 2u(A_j + \tfrac{1}{2})\rho^j \quad (i = 0, 1, 2). \tag{9}
$$
By (3), the three families have exact expressions $P_r$, $P_{r-1} + F_r(v_i)$, and $P_r + F_r(uv_i)$ (using $P_{r-1} + F_r(v_0) = P_r$).

### Endpoints ($0 < p \le 1/256$ and $255/256 \le p < 1$)

On $0 < p \le 1/256$ we have $\rho < \sqrt{u} < 1/16$. Note that $4A_j - A_{j+1} = (9j^2 + 18j + 7)/4 > 0$, so $A_{j+1}/A_j \le 4$ and $(A_{j+1} + 1/2)/(A_j + 1/2) < 4$ for all $j \ge 0$ (hence both $A_j\rho^j$ and $(A_j+1/2)\rho^j$ decrease by a factor $< 1/4$ per step). By (9):
- **Any prefix $P_r$:** $\mathcal{K}[P_r] \le \sum_{j=0}^\infty \frac{2}{16} A_0 (4/16)^j = \frac{1}{8}\cdot\frac{3}{2}\cdot\frac{4}{3} = \frac{1}{4}$.
- **Second family ($P_{r-1} + F_r(v_i)$, $r \ge 1$):** final term $\le 2A_1 / 16 = \frac{17}{32}$, so total $\le \frac{1}{4} + \frac{17}{32} = \frac{25}{32} = 0.78125$.
- **Third family ($P_r + F_r(uv_i)$, $r \ge 0$):** final term $\le 2(A_0 + 1/2)/256 = \frac{1}{64}$, so total $\le \frac{1}{4} + \frac{1}{64} = \frac{17}{64} = 0.265625$.

Thus on $0 < p \le 1/256$, all three families satisfy $\mathcal{K}[\langle g \rangle_X] \le 25/32 < 0.95 < 0.99$. Symmetry covers $255/256 \le p < 1$.

### Deep Tails on $[1/256, 1/2]$

Let $b_* = 0.354 > 1/\sqrt{8} \ge \rho$. One checks algebraically that for all $j \ge 0$,
$$
\frac{A_{j+1}}{A_j} < \left(\frac{j+2}{j+1}\right)^2, \qquad
\frac{A_{j+1} + 1/2}{A_j + 1/2} < \left(\frac{j+2}{j+1}\right)^2
$$
(the numerators of the differences are $-2j^2 - 8j - 7 < 0$ and $-2j^2 - 12j - 13 < 0$). Consequently:
- For $j \ge 7$, $A_{j+1} b_*^{j+1} / (A_j b_*^j) < (9/8)^2 b_* \approx 0.4480 < 0.45$, so
  $$
  \sum_{j=7}^\infty A_j b_*^j \le \frac{A_7 b_*^7}{1 - 0.45} \approx 0.06618 < 0.067.
  $$
- For $j \ge 6$, $(A_{j+1} + 1/2) b_*^{j+1} / ((A_j + 1/2) b_*^j) < (8/7)^2 b_* \approx 0.4624 < 0.463 < 1$, so $(A_j + 1/2) b_*^j$ is strictly decreasing for $j \ge 6$.

Combining with $2\sqrt{u} \le 1$ and $2u \le 1/2$ in (9), if the finite verification establishes $\mathcal{K}[P_6] < \tau_{\text{deep}}$ and $\mathcal{K}[\langle g \rangle_X] < \tau_{\text{all}}$ on $[1/256, 1/2]$ for the 37 finite states below, then every deeper state is bounded as follows:
1. **Basic family ($r \ge 7$):** $\mathcal{K}[P_r] < \tau_{\text{deep}} + 0.067$.
2. **Single $v_1, v_2$:** at $r = 7$, prefix is $P_6$ and final term $\le 2A_7 b_*^7 \approx 0.07280 < 0.073$, giving $< \tau_{\text{deep}} + 0.073$; for $r \ge 8$, prefix tail $< 0.067$ and final term $\le 2A_8 b_*^8 \approx 0.03231 < 0.042$, giving $< \tau_{\text{deep}} + 0.067 + 0.042$.
3. **Extra $uv_i$ ($r \ge 6$):** prefix tail $< 0.067$ (zero at $r = 6$) and final term $\le \frac{1}{2}(A_6 + 1/2) b_*^6 \approx 0.04034 < 0.042$, giving $< \tau_{\text{deep}} + 0.067 + 0.042$.

With **strict thresholds $(\tau_{\text{deep}}, \tau_{\text{all}}) = (0.84, 0.95)$**, every deep state is at most $0.84 + 0.067 + 0.042 = 0.949 < 0.95$ (and $0.84 + 0.073 = 0.913 < 0.95$). With **original thresholds $(0.88, 0.99)$**, every deep state is at most $0.88 + 0.067 + 0.042 = 0.989 < 0.99$.

---

## 4. The 37 Finite States and Two Independent Certificates

The 37 states requiring verification on $[1/256, 1/2]$ are:

| Expression | Depths $r$ | Representative $(d, n)$ (step $2$ in $n$) | Count |
|---|---|---|---:|
| $P_r$ | $0 \le r \le 6$ | $d = 2,\ n = 4, 6, \dots, 16$ | 7 |
| $P_{r-1} + F_r(v_1)$ | $1 \le r \le 6$ | $d = 1,\ n = 4, 6, \dots, 14$ | 6 |
| $P_{r-1} + F_r(v_2)$ | $1 \le r \le 6$ | $d = 4,\ n = 5, 7, \dots, 15$ | 6 |
| $P_r + F_r(uv_i)$ ($i = 0, 1, 2$) | $0 \le r \le 5$ | $d = 5, 6, 7,\ n = 5, 7, \dots, 15$ | 18 |

**Route 1 — Pure-rational matrix-pair interval arithmetic ([`verify_fibonacci_strict.py`](verify_fibonacci_strict.py), [`verify_fibonacci.py`](verify_fibonacci.py)):**  
Generate each multiset by $T$, equalize degrees of each pair $(a, b)$ to a common homogeneous degree $m$ via $(p+q)^k = 1$, and apply the exact identity
$$
\mathcal{K}[g(a, b)] = C_a \log(1 + b/a) + C_b \log(1 + a/b) + \frac{ab}{a+b}(\mu_a - \mu_b)^2,
$$
where $\mu_P = \frac{\sum_i i c_i p^i q^{m-i}}{P}$ (nondecreasing since $\mathcal{D}\mu_P = \operatorname{Var}(i) \ge 0$) and $C_P = -u(uP)'' = \sum_i c_i p^i q^{m-i}\big[-i(i+1) + 2(m+1)(i+1)p - (m+1)(m+2)p^2\big]$. Monomials and concave quadratics are enclosed on dyadic subintervals using endpoints and interior vertices; logarithms use exact range reduction and the degree-15 series for $2\operatorname{atanh} z$ with rational remainder; adaptive bisection runs on denominator $2^{16}$.

**Route 2 — Direct distribution expansion + degree-18 Bernstein interpolation ([`audit_fibonacci.py`](audit_fibonacci.py)):**  
Without importing Route 1 or using $L, R, T$, directly expand the probability vectors $P_n$ and $P_{n-1}$ for the 37 concrete $(d, n)$ pairs, compute exact integer derivatives at 1,387 rational nodes across 77 subintervals of $[1/256, 1/2]$ (7 dyadic segments $[2^{-b}, 2^{1-b}]$ split into 11 cells each, 19 equispaced nodes per cell), enclose logarithms via $S = 2^{80}$ directed integer series, and bound the continuous interpolant in the Bernstein basis plus a uniform Cauchy remainder $E < 0.000241$ (or $E_{\text{coarse}} < 0.000963$) on complex discs of radius $R = p/6$ (see [`zh_notes/fibonacci_audit_v2.pdf`](zh_notes/fibonacci_audit_v2.pdf), Sections 02–03 for the full derivation).

Both routes pass the strict $(0.84, 0.95)$ thresholds with exact rational arithmetic:

| Verification route | Script / Log | Max over 37 states | $P_6$ bound |
|---|---|---:|---:|
| Matrix interval arithmetic (strict) | [`verify_fibonacci_strict.py`](verify_fibonacci_strict.py) / [`matrix_strict_run.txt`](matrix_strict_run.txt) | `0.9499773396` ($< 0.95$) | `0.8398188579` ($< 0.84$) |
| Matrix interval arithmetic (original) | [`verify_fibonacci.py`](verify_fibonacci.py) / [`matrix_run.txt`](matrix_run.txt) | `0.9898230683` ($< 0.99$) | `0.8789082160` ($< 0.88$) |
| Direct expansion + interpolation (`coarse` / `upper`) | [`audit_fibonacci.py`](audit_fibonacci.py) / [`audit_run.txt`](audit_run.txt) | `0.944111` / `0.943388` ($< 0.95$) | `0.826998` / `0.826275` ($< 0.84$) |

---

## 5. First Three Steps and Completion of the Proof

Direct enumeration of subset-sum collisions for weights $(1, d, 3)$ gives:
- $n = 1$: $H_1 = h$, so $u H_1'' = -1 < -1/20$.
- $n = 2$: $H_2 = 2h$ for $d \ge 2$, and $H_2 = 2h - 2u\log 2$ for $d = 1$. Since $-u(2u\log 2)'' = 4u\log 2 \le \log 2 < 1$, we have $u H_2'' < -2 + 1 = -1 < -2/20$.
- $n = 3$: $H_3 = 3h - 2u\log 2$ for $d \in \{1, 3\}$, $H_3 = 3h - uh$ for $d \in \{2, 4\}$, and $H_3 = 3h$ for $d \ge 5$. Using $(q-p)\log(q/p) \ge 0$,
  $$
  -u(uh)'' = u + 2uh - 2u(q-p)\log(q/p) \le \frac{1 + 2\log 2}{4} < 1.
  $$
  Hence in every case $u H_3'' < -3 + 1 = -2 < -3/20$.

Combining $u H_3'' < -3/20$ with $u(H_n - H_{n-1})'' = -1 + \mathcal{K}[\langle g \rangle_{\mathcal{X}_{n-2}}] < -1/20$ for all $n \ge 4$ (and symmetrically for $1/2 < p < 1$) yields $u H_n''(p) < -n/20$ for all $n \ge 1$ and $0 < p < 1$ (and similarly $u H_n''(p) < -n/100$ using the original thresholds). Since $H_n$ is continuous on $[0, 1]$ and symmetric under $p \mapsto 1 - p$, $H_n$ is strictly concave on $[0, 1]$ with unique maximum at $p = 1/2$. $\blacksquare$

---

## References

1. J. Neunhäuserer, *A recursive overlap construction of finite Bernoulli-sum laws and an entropy-concavity conjecture*, [MathOverflow #514729](https://mathoverflow.net/questions/514729/a-recursive-overlap-construction-of-finite-bernoulli-sum-laws-and-an-entropy-con), August 2026.
2. J. Neunhäuserer, *Recursive overlap Bernoulli distributions and an entropy concavity conjecture*, [arXiv:2609.05546v2](https://arxiv.org/abs/2609.05546), September 2026.
3. J. Neunhäuserer, *Random walks on infinite self-similar graphs*, Electron. J. Probab. 12 (2007), no. 46, 1258–1275, [doi:10.1214/EJP.v12-448](https://doi.org/10.1214/EJP.v12-448).
4. N. Sidorov and A. Vershik, *Ergodic properties of Erdős measure, the entropy of the goldenshift, and related problems*, Monatsh. Math. 126 (1998), 215–261, [arXiv:math/9612223](https://arxiv.org/abs/math/9612223).
5. E. Hillion and O. Johnson, *A proof of the Shepp–Olkin entropy concavity conjecture*, Bernoulli 23(4B) (2017), 3638–3649, [doi:10.3150/16-BEJ860](https://doi.org/10.3150/16-BEJ860) / [arXiv:1503.01570](https://arxiv.org/abs/1503.01570).
6. Y. Shmalo, *Entropy concavity for four, five and six positively weighted Bernoulli summands*, Zenodo (Nov 2026), [doi:10.5281/zenodo.24517500](https://doi.org/10.5281/zenodo.24517500) / [Zenodo 24517501](https://zenodo.org/records/24517501) (concurrent unreviewed preprint; orthogonal small-$m$ arbitrary-weight direction).
7. Z. Tang and M. Ding, *Strict entropy concavity for weighted sums of four Bernoulli variables*, GitHub draft (Nov 2026), [Tang1206cc/bernoulli4-entropy-concavity](https://github.com/Tang1206cc/bernoulli4-entropy-concavity) (concurrent unreviewed draft; sharp $m = 4$ curvature bound).
