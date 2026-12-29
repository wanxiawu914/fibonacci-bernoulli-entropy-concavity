"""A finite certificate for all Fibonacci-type overlap lengths.

Run with python verify_fibonacci_strict.py (Python 3.10+). Standard library only.
This version uses thresholds 0.84 and 0.95 in the same matrix argument.
The interval check uses integers and rational numbers. The last test compares
the formulas against the original distribution; it is a separate sanity check.
"""
from collections import Counter
from functools import lru_cache
from math import comb, lcm, gcd
from fractions import Fraction as Q

J = 7
N = 1 << 16       # denominator of all interval endpoints
G = 10**10        # outward rounding grid for log and final upper bounds
Z = 1 << 15       # grid for the argument of 2 atanh
DEGREES = tuple(range(1, 16, 2))
LCM = lcm(*DEGREES)


@lru_cache(None)
def log_series(k):
    """Floor of G times the exact truncated series at z = k/Z."""
    top = sum((LCM // j) * k**j * Z**(15-j) for j in DEGREES)
    return 2 * G * top // (LCM * Z**15)


def log_ratio(n, d, upper):
    """Lower or upper bound for G log(n/d), n >= d > 0."""
    assert n >= d > 0
    e = n.bit_length() - d.bit_length()
    if n < (d << e):
        e -= 1
    d <<= e
    # 1 <= n/d < 2. For z <= 1/3, the tail from degree 17 is
    # at most 2*(1/3)^17 / (17*(1-1/9)). Round the polynomial outward.
    k, rem = divmod((n - d) * Z, n + d)
    if upper:
        return e * 6931471806 + log_series(k + bool(rem)) + 13
    return e * 6931471805 + log_series(k)


def plus(a, b):
    assert len(a) == len(b)
    return tuple(x+y for x, y in zip(a, b))


def advance(pairs):
    """Apply the two branches and the reset. Coefficients are in p^i q^(d-i)."""
    d = len(pairs[0][0]) - 1
    residual = [comb(d+1, i) for i in range(d+2)]
    new = []
    for a, b in pairs:
        s = (0,) + plus(a, b) + (0,)
        new.append((a + (0, 0), s))
        new.append((s, (0, 0) + b))
        for i, value in enumerate(plus(a + (0,), (0,) + b)):
            residual[i] -= value
    assert min(residual) >= 0
    if any(residual):
        r = tuple(residual)
        new.append((r + (0,), (0,) + r))
    return new


def states():
    p, q, one = (0, 1), (1, 0), (1,)
    for name, seed in [('base', (q, p)), ('equal', (one, one)), ('reverse', (p, q))]:
        pairs = [seed]
        for depth in range(J):
            if depth > 0 or name == 'base':
                yield name, depth, Counter(pairs)
            if depth+1 < J:
                pairs = advance(pairs)

    # Distances of six in the support of the first two weights:
    # X_3 = (q,p) plus u times the additional seed, modulo axis pairs.
    for name, extra in [('gap5', (q, p)), ('gap6', (one, one)), ('gap7', (p, q))]:
        pairs = [(q, p), tuple((0,) + a + (0,) for a in extra)]
        degree = len(pairs[1][0]) - 1
        lift = tuple(comb(degree-1, i) for i in range(degree))
        pairs[0] = (lift + (0,), (0,) + lift)
        for depth in range(J-1):
            yield name, depth, Counter(pairs)
            if depth+1 < J-1:
                pairs = advance(pairs)


def ceildiv(n, d):
    return -((-n) // d)


def verify_state(pairs, left, right, degree):
    """Upper bound for G*(-u*(u*sum g)'') over [left/N, right/N]."""
    d = degree
    # Bounds on N^d p^i q^(d-i), plus the two exact endpoint values.
    low, high, at_l, at_r, factors = [], [], [], [], []
    for i in range(d+1):
        def monomial(x):
            return x**i * (N-x)**(d-i)
        x, y = monomial(left), monomial(right)
        at_l.append(x)
        at_r.append(y)
        low.append(min(x, y))
        peak = max(x, y)
        if left*d < i*N < right*d:
            peak = ceildiv(N**d * i**i * (d-i)**(d-i), d**d)
        high.append(peak)
        # The multiplier of this monomial in C = -u*(u*A)''
        # is concave with vertex at (i+1)/(d+2).
        def multiplier(z):
            return (-(i+1)*i*N*N + 2*(d+1)*(i+1)*z*N
                    - (d+1)*(d+2)*z*z)
        c = max(multiplier(left), multiplier(right))
        if left*(d+2) < (i+1)*N < right*(d+2):
            c = ceildiv((i+1)*(d+1-i)*N*N, d+2)
        factors.append(c * (peak if c >= 0 else min(x, y)))

    @lru_cache(None)
    def info(a):
        lo = hi = c = xl = xr = yl = yr = 0
        for i, k in enumerate(a):
            if k:
                lo += k * low[i]
                hi += k * high[i]
                c += k * factors[i]
                xl += k * at_l[i]
                xr += k * at_r[i]
                yl += k * i * at_l[i]
                yr += k * i * at_r[i]
        assert xl and xr and lo
        # Mean exponent increases with p, as its logit derivative is a variance.
        return lo, hi, c, yl * N // xl, ceildiv(yr * N, xr)

    def log_part(a, b):
        al, ah, c, _, _ = a
        bl, bh, _, _, _ = b
        if c >= 0:
            return c * log_ratio(al+bh, al, True)
        return c * log_ratio(ah+bl, ah, False)

    total = 0
    for (a, b), mult in pairs.items():
        A, B = info(a), info(b)
        ah, bh = A[1], B[1]
        delta = max(A[4] - B[3], B[4] - A[3])
        fisher = ceildiv(G * ah * bh * delta**2, ah + bh)
        total += mult * (fisher + log_part(A, B) + log_part(B, A))
    return ceildiv(total, N**(d+2))


def check_all():
    if not __debug__:
        raise RuntimeError("Run without -O, so the consistency checks stay enabled.")
    # Enclose log 2 independently by the atanh series.
    low = sum(2 * Q(1, 3)**j / j for j in range(1, 30, 2))
    high = low + 2 * Q(1, 3)**31 / (31 * (1-Q(1, 9)))
    assert 6931471805 <= G * low <= G * high <= 6931471806
    assert 1 + 2 * G * Q(1, 3)**17 / (17*(1-Q(1, 9))) <= 13
    # Uniform estimates for the infinite tail and for small p.
    rho = Q(354, 1000)

    def a(j):
        return Q(2*j + 3 + 3*(j+1)**2, 4)

    assert rho**2 >= Q(1, 8)
    assert rho * Q(9, 8)**2 < Q(45, 100)
    assert rho * Q(7, 6)**2 < 1
    assert a(7) * rho**7 / (1 - Q(45, 100)) < Q(67, 1000)
    assert 2*a(7)*rho**7 < Q(73, 1000)
    assert 2*a(8)*rho**8 < Q(42, 1000)
    assert (a(6)+Q(1, 2))*rho**6 / 2 < Q(42, 1000)
    assert Q(84, 100) + Q(67+42, 1000) < Q(95, 100)
    small = Q(1, 16)
    assert 2 * small * a(0)/(1 - 4*small) == Q(1, 4)
    assert 2 * small * a(1) == Q(17, 32)
    assert 2 * small**2 * (a(0)+Q(1, 2)) == Q(1, 64)
    assert Q(1, 4) + Q(17, 32) < Q(95, 100)
    print('PASS: uniform tail and endpoint constants.')
    worst = -G
    checked = 0
    for name, depth, pairs in states():
        checked += 1
        d = len(next(iter(pairs))[0]) - 1
        assert all(len(x) == len(y) == d+1 for x, y in pairs)
        assert all(min(x+y) >= 0 for x, y in pairs)
        pending = [(N//256, N//2)]
        count = 0
        top = -G
        while pending:
            l, r = pending.pop()
            ub = verify_state(pairs, l, r, d)
            if ub * 100 < G * (84 if name == 'base' and depth == 6 else 95):
                top = max(top, ub)
                count += 1
            else:
                if r-l <= 1:
                    raise ArithmeticError((name, depth, l, r, ub))
                mid = (l+r)//2
                pending.extend([(l, mid), (mid, r)])
        if name == 'base' and depth == 6:
            assert 25 * top < 21 * G
        worst = max(worst, top)
        print(f"{name:8s} depth {depth}: {count:3d} intervals, K <= {top}/{G}", flush=True)
    assert checked == 37
    print(f"PASS: {checked} states, maximum upper bound {worst}/{G} < 95/100.")


def check_original_recurrence(d, p, q):
    """Use unnormalized masses. The actual Bernoulli parameter is p/(p+q)."""
    t = p + q
    weights = [0, 1, d, 3]
    while len(weights) <= 16:
        weights.append(weights[-2] + weights[-1])
    laws = [[1]]
    for w in weights[1:]:
        law = [0] * (len(laws[-1]) + w)
        for i, x in enumerate(laws[-1]):
            law[i] += q * x
            law[i+w] += p * x
        laws.append(law)

    def combine(pairs):
        # Add proportional vectors and discard those on the axes.
        rays = Counter()
        for a, b in pairs:
            if a and b:
                g = gcd(a, b)
                rays[a//g, b//g] += g
        return rays

    def step(pairs, scale):
        c = scale * t - sum(q*a + p*b for a, b in pairs)
        assert c >= 0
        return ([(q*q*a, p*q*(a+b)) for a, b in pairs]
                + [(p*q*(a+b), p*p*b) for a, b in pairs] + [(q*c, p*c)])

    X = {}
    for j in range(2, 15):
        w = weights[j]
        X[j] = list(zip(laws[j][:-w], laws[j][w:]))
        if j >= 4:
            predicted = step(X[j-2], t**(j-2))
        elif j == 2:
            predicted = step([(1, 1)], 1) if d == 1 else [(t*q, t*p)]
        elif d in (2, 3, 4):
            seed = [(q, p), (t, t), (p, q)][d-2]
            predicted = step([seed], t)
        else:
            predicted = [(t*t*q, t*t*p)]
            if d in (5, 6, 7):
                a, b = [(q, p), (t, t), (p, q)][d-5]
                predicted.append((p*q*a, p*q*b))
        assert combine(X[j]) == combine(predicted)
        prev = laws[j+1]
        overlap = [(q*a, p*b) for a, b in zip(prev[weights[j+2]:], prev)]
        assert overlap == [(p*q*b, p*q*a) for a, b in X[j]]
    return len(X)


if __name__ == "__main__":
    check_all()
    tests = sum(check_original_recurrence(d, p, q)
                for d in [*range(1, 14), 24, 65]
                for p, q in [(1, 1), (1, 3), (3, 7), (99, 1), (17, 13)])
    assert tests == 975
    print(f"PASS: {tests} supplemental comparisons with the original recurrence.")


