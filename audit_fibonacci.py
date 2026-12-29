"""Finite verification using the original distributions, revised edition.
Python 3.10+, standard library. All numerical comparisons are exact.
See section 03 of the revised audit note. This version restores both
Leibniz factors and uses the nearest two nodes jointly in the error bound.
No imports from the first verifier.
"""
from collections import Counter
from fractions import Fraction
from math import comb, factorial, gcd

D = 18                  # interpolation degree
M = 11                  # cells per dyadic interval
S = 1 << 80             # directed rounding grid
CHANNELS = (2, 1, 4, 5, 6, 7)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def laws(d, n):
    """Variable i counts right shifts. This reverses the original mass
    vector (right probability p instead of q) and preserves its entropy."""
    lengths = [2, d+2]
    while len(lengths) < n:
        lengths.append(lengths[-2] + lengths[-1] + 1)
    v = [(1,)]
    for j, length in enumerate(lengths, 1):
        zeros = [(0,)*j] * (length-len(v))
        v = [tuple(x+y for x,y in zip(a+(0,), (0,)+b))
             for a,b in zip(v+zeros, zeros+v)]
        require(tuple(map(sum,zip(*v))) == tuple(comb(j,i) for i in range(j+1)),
                'total probability')
        yield Counter(row for row in v if any(row))


def prepare():
    # Each representative (d,n) is evaluated as H_n - H_{n-1}.
    # Coalesce equal polynomials only for speed.
    rows, indices, by_degree = [], {}, {}
    for d in CHANNELS:
        first, last = (4,16) if d == 2 else (4,14) if d == 1 else (5,15)
        v = list(laws(d,last))
        for n in range(first,last+1,2):
            groups = []
            for m in (n-1,n):
                group = []
                for a,count in v[m-1].items():
                    if a not in indices:
                        ix = len(indices)
                        indices[a] = ix
                        terms = [(i,k) for i,k in enumerate(a) if k]
                        require(terms[-1][0]-terms[0][0] <= 8, 'exponent span')
                        by_degree.setdefault(m,[]).append((ix,terms))
                    group.append((indices[a],count))
                groups.append(group)
            rows.append((d,n,*groups))
    require(len(rows)==37,'case count')
    return rows, by_degree, len(indices)


def table_entry(y):
    z = Fraction(y-256,y+256)
    v = sum(2*z**j/j for j in range(1,56,2))
    require(2*S*z**57 < 57*(1-z*z),'log table tail')
    return int(S*v)


TABLE = [table_entry(y) for y in range(256,513)]
require(2*S < 11*(512**11-512**9),'local log tail')


def log_floor(a):
    """L <= S*log(a) < L + 2*(bit_length(a)+1) for positive integer a."""
    b = a.bit_length()-1
    y = (a << 8) >> b
    x = y << b
    num, den = (a << 8)-x, (a << 8)+x
    # atanh series through degree nine at 0 <= num/den < 1/512.
    h, j = num*num, den*den
    t = (((315*j + 105*h)*j + 63*h*h)*j + 45*h**3)*j + 35*h**4
    return b*TABLE[256]+TABLE[y-256]+(2*S*num*t)//(315*den*j**4)


def sample(P, L, rows, by_degree, size):
    """Return directed bounds on S*(1 + p*q*(H_n-H_{n-1})'') at p=P/L."""
    k = gcd(P,L)
    P, L = P//k, L//k
    Q = L-P
    values = [None]*size
    for m, polynomials in by_degree.items():
        basis = []
        for i in range(m+1):
            a = P**i * Q**(m-i)
            delta = i*L - m*P
            basis.append((a,a*delta,a*(delta*delta-i*Q*Q-(m-i)*P*P)))
        for ix, terms in polynomials:
            A = B = C = 0
            for i, coeff in terms:
                x,y,z = basis[i]
                A += coeff*x
                B += coeff*y
                C += coeff*z
            lo = C*log_floor(A) + (S*B*B)//A
            gap = 2*C*(A.bit_length()+1)
            values[ix] = (lo+min(0,gap),lo+max(0,gap)+1)
    out = []
    for d,n,prev,curr in rows:
        # uH'' = -sum(C*log(A)+B^2/A) / (P*Q*L^m).
        # Constants in log(P_i) drop out since total mass is one.
        lo = hi = 0
        for ix,k in prev:
            x,y = values[ix]
            lo += k*x
            hi += k*y
        lo *= L
        hi *= L
        for ix,k in curr:
            x,y = values[ix]
            lo -= k*y
            hi -= k*x
        den = P*Q*L**n
        out.append((S+lo//den, S-((-hi)//den)))
    return out


def interpolation():
    # Lagrange basis on [0,1] at i/D. Expand each linear factor as
    # ((D-j)x - j(1-x))/(i-j); use the Bernstein convex hull.
    weights = []
    for i in range(D+1):
        a = [1]
        for j in range(D+1):
            if i != j:
                a = [(D-j)*x-j*y for x,y in zip([0]+a,a+[0])]
        sign = (-1)**(D-i)
        weights.append([sign*x*comb(D,i) for x in a])
    result = []
    for k,row in enumerate(zip(*weights)):
        denom = factorial(D)*comb(D,k)
        # x**s has degree-D Bernstein coefficients binom(k,s)/binom(D,s).
        for s in range(D+1):
            moment = sum(i**s*w for i,w in enumerate(row))
            require(moment*comb(D,s) == denom*D**s*comb(k,s),
                    f'Bernstein moment k={k}, s={s}')
        result.append((row,denom))
    return result


def check_tail():
    # A separate rational check of analytic constants from pp. 5-6.
    r = Fraction(177,500)
    A = lambda i: Fraction(3*i*i+8*i+6,4)
    require(8*r**2 > 1, 'rho')
    require(Fraction(9,8)**2*r < Fraction(45,100), 'ratio, j >= 7')
    require(Fraction(7,6)**2*r < 1, 'ratio, j >= 6')
    require(A(7)*r**7/(1-Fraction(45,100)) < Fraction(67,1000), 'base tail')
    require(2*A(7)*r**7 < Fraction(73,1000), 'single r=7')
    require(2*A(8)*r**8 < Fraction(42,1000), 'single r>=8')
    require((A(6)+Fraction(1,2))*r**6/2 < Fraction(42,1000), 'extra r>=6')
    require(Fraction(84,100)+Fraction(67+42,1000) < Fraction(95,100), 'total')
    require(Fraction(2,16)*(A(0)/(1-Fraction(4,16))+A(1)) <= Fraction(25,32),
            'small p')
    require(Fraction(2,256)*(A(0)+Fraction(1,2)) == Fraction(1,64), 'small p, extra')
    # Auxiliary constants for the complex disk estimate.
    t = Fraction(17,100)
    require(t-t**3/6 > Fraction(1,6), 'sine')
    t *= 8
    require(1-t**2/2+t**4/24-t**6/720 > Fraction(1,5), 'cosine')
    require(Fraction(7,6)**16 < 12, 'upper mass')
    require(Fraction(5,6*256)**16/5 > Fraction(1,2**135), 'lower mass')
    require(10*(TABLE[256]+2) < 7*S, 'log 2 < 7/10')
    require(135*Fraction(7,10)+4 < 100, 'log modulus')
    print("PASS: endpoint, tail and disk estimates.",flush=True)


def interpolation_error():
    # J = 1 + u G'',  u = p(1-p). Differentiate k times.
    # The factors are binom(k,j)*|u^(j)|*(k+2-j)!/k! for j=0,1,2,
    # leaving u and |1-2p| outside the first two coefficients.
    k = D+1
    coeff = ((k+1)*(k+2), k*(k+1), k*(k-1))
    raw = tuple(Fraction(comb(k,j)*a*factorial(k+2-j),factorial(k))
                for j,a in enumerate((1,1,2)))
    require(raw == coeff, 'Leibniz coefficients')
    require(k == 19 and coeff == (420,380,342), 'order-19 regression')
    # In cell i, distances to the two bracketing nodes multiply to
    # at most h^2/4. The product for the remaining D-1 nodes is at
    # most h^(D-1) * (i+1)! * (D-i)!.
    prod = max(factorial(i+1)*factorial(D-i) for i in range(D))
    require(prod == factorial(D), 'nodal product')
    a,b,c = coeff
    coarse = 2400*(36*256*a + 6*256*b + c)*prod*Fraction(6,M*D)**k
    sharp = coarse/4
    require(coarse < Fraction(963,1000000), 'coarse remainder')
    require(sharp < Fraction(241,1000000), 'sharp remainder')
    return coarse, sharp


def run():
    check_tail()
    rows, by_degree, size = prepare()
    rule = interpolation()
    coarse, error = interpolation_error()
    print("Corrected coarse remainder:",coarse,"< 0.000963",flush=True)
    print("Corrected sharp remainder:",error,"< 0.000241",flush=True)
    best = [-S]*len(rows)
    last = None
    count = 0
    for b in range(8,1,-1):
        den = M*D*(1<<b)
        for cell in range(M):
            start = (M+cell)*D
            if last is None:
                last = sample(start,den,rows,by_degree,size)
                count += 1
            nodes = [last]
            for j in range(1,D+1):
                nodes.append(sample(start+j,den,rows,by_degree,size))
                count += 1
            last = nodes[-1]
            for ix,data in enumerate(zip(*nodes)):
                for row,divisor in rule:
                    num = sum(w*(lo if w<0 else hi) for w,(lo,hi) in zip(row,data))
                    best[ix] = max(best[ix], -((-num)//divisor))
        print('Checked through p=1/'+str(1<<(b-1)),flush=True)
    require(count == 1387,'number of nodes')
    require(size == 5213,'number of mass polynomials')
    for (d,n,_,_),top in zip(rows,best):
        upper = Fraction(top,S) + error
        coarse_upper = Fraction(top,S) + coarse
        limit = Fraction(84 if (d,n)==(2,16) else 95, 100)
        require(upper < coarse_upper < limit, f'failed d={d}, n={n}')
        print('d=%d n=%d upper <= %d/1000000   coarse <= %d/1000000' %
              (d,n,-((-upper*10**6)//1),-((-coarse_upper*10**6)//1)))
    print('PASS:',len(rows),'cases,',M*7,'cells,',count,'nodes,',size,'polynomials.')


if __name__ == '__main__':
    run()
