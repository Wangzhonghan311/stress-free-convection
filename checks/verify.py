"""Integer and rational checks for the trace estimate and the heat coefficient.
Python 3.10+ standard library. Run without -O.
"""
from collections import Counter
from fractions import Fraction as F
from math import comb, factorial as fac, gcd, lcm
from functools import lru_cache
import sys

if not __debug__:
    sys.exit("Assertions must be enabled.")


# Polynomials, low degree first. The variable is X = 120 x.
def trim(a):
    while len(a) > 1 and not a[-1]:
        a.pop()
    return a


def plus(*polys):
    result = [0] * max(map(len, polys))
    for p in polys:
        for j, v in enumerate(p):
            result[j] += v
    return trim(result)


def times(c, p):
    return trim([c * v for v in p])


def mult(*polys):
    result = [1]
    for p in polys:
        if len(p) == 1:
            result = times(p[0], result)
            continue
        a = [0] * (len(result) + len(p) - 1)
        for i, v in enumerate(result):
            if v:
                for j, w in enumerate(p):
                    a[i+j] += v*w
        result = trim(a)
    return result


def integerize(polys):
    # One positive factor for the entire list.
    den = lcm(*(v.denominator for p in polys for v in p))
    pp = [[int(v * den) for v in p] for p in polys]
    g = gcd(*(v for p in pp for v in p))
    return [[v//max(1,g) for v in p] for p in pp]


def det(A):
    # Laplace expansion on the last row, using subsets of columns.
    d = {0: [1]}
    for mask in range(1, 1 << len(A)):
        cols = [j for j in range(len(A)) if mask & 1 << j]
        row = len(cols)-1
        d[mask] = plus(*(times((-1)**(row+i),
                      mult(d[mask ^ (1 << j)], A[row][j]))
                      for i,j in enumerate(cols)))
    return d[(1 << len(A))-1]


def shift(p, a):
    """p(t+a)."""
    q = p[:]
    for i in reversed(range(len(p)-1)):
        for j in range(i,len(p)-1):
            q[j] += a*q[j+1]
    return q


def certify(p):
    # For each [a,b] check every coefficient after substituting
    # X=a+(b-a)*t/(1+t) and multiplying by (1+t)^degree.
    assert p[0] > 0 and p[-1] > 0
    n = len(p)-1
    intervals = []
    def segment(q, a, b):
        if q[0] > 0 and all(v >= 0 for v in q):
            intervals.append((a,b))
            return
        length = b-a
        coeffs = shift([q[n-i]*length**(n-i) for i in range(n+1)], 1)
        if all(v >= 0 for v in coeffs) and coeffs[0] > 0 and coeffs[-1] > 0:
            intervals.append((a,b))
            return
        m = (a+b)//2
        assert m > a and b > m, ("sign test failed",a,b)
        segment(q,a,m)
        segment(shift(q,m-a),m,b)
    b = 256
    tail = shift(p,b)
    assert tail[0] > 0 and all(v >= 0 for v in tail), "tail"
    segment(p,0,b)
    return n, intervals, b


k, b, t, c, h = F(7,4), F(2,3), F(10), F(29,20), F(29,15)
r = 2*(c-b)
q0 = F(17,320)
x = [0,F(1,120)]
x2 = mult(x,x)
Qden = times(4*k*r*r, mult(*[[r,F(1,60)]]*3))
Qnum = plus(Qden, times(-t*t,mult(x,[3*r,F(1,60)])))


def matrix():
    """Construct the real 6 by 6 form for z=(z0,...,z5)."""
    # A basis entry (p,j,coeff) means coeff * y^j exp(-(x+p)y)
    # with the common factor x applied to the second set later.
    hs = [[(0,0,x)]]
    gs = [[(c,2,-t/4)]]
    for j in range(1,6):
        z = [(h,j,[h*h,h/60]),(h,j-1,[-2*j*h,-F(j,60)])]
        if j >= 2:
            z.append((h,j-2,[j*(j-1)]))
        hs.append(z)
        gs.append([(h,j,F(1)),(h+c,j+1,t/2)])
    terms = []
    powers = Counter()
    def add(P, factors=(), extra=False):
        # Divide P by the specified powers of (2x+a).
        # If extra also multiply by 1/(1-kappa), where kappa is
        # the squared Hilbert-Schmidt bound.
        signature = Counter()
        for a, e in factors:
            assert int(60*a)==60*a and a > 0 and e>0
            signature[int(60*a)] += e
        for v,w in signature.items():
            powers[v] = max(powers[v],w)
        terms.append((row,col,times(60**sum(signature.values()),P),
                      tuple(sorted(signature.items())),extra))
    for row in range(6):
        for col in range(row+1):
            if col == 0 and row == 0:
                add([-q0,F(1,240)])
            else:
                for a,i,y in hs[row]:
                    for d,j,z in hs[col]:
                        add(times(fac(i+j),mult(y,z)),[(a+d,i+j+1)])
            for a,i,y in gs[row]:
                for d,j,z in gs[col]:
                    add(times(y*z*fac(i+j-1)/k,x2),[(a+d-2*b,i+j)])
                    aa, dd = a+c-2*b, d+c-2*b
                    for l in range(i+1):
                        for m in range(j+1):
                            v = i+j-l-m
                            num = times(y*z*fac(i)*fac(j)*comb(v,i-l)
                                        *t*t/(8*k*k),mult(x2,x))
                            for e in (0,1):
                                add(times((l+1,m+1)[e],num),
                                    [(aa,l+2-e),(dd,m+1+e),(aa+dd,v+1)],True)
    @lru_cache(None)
    def rest(signature):
        counts = dict(signature)
        return mult(*([a,1] for a, e in powers.items()
                      for _ in range(e-counts.get(a,0))))
    # Collect like denominators before multiplying.
    sums = {}
    for i,j,P,signature,extra in terms:
        key = (i,j,signature,extra)
        sums[key] = plus(sums.get(key,[0]),P)
    byden = {}
    for (i,j,signature,extra),P in sums.items():
        a = (i,j,signature)
        byden[a] = plus(byden.get(a,[0]),mult(P,Qden if extra else Qnum))
    nums = integerize(list(byden.values()))
    parts = {(i,j): [0] for i in range(6) for j in range(i+1)}
    for (i,j,signature),w in zip(byden,nums):
        parts[i,j] = plus(parts[i,j],mult(w,rest(signature)))
    print("Common positive denominator Q times linear factors",sorted(powers.items()),flush=True)
    return [[parts[max(i,j),min(i,j)] for j in range(6)] for i in range(6)]



def heat():
    from math import isqrt
    # Alternating partial sums for arctan(1/q) with n terms.
    def a(q, n):
        return sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
    pi_lo = 16*a(5,16)-4*a(239,17)
    pi_hi = 16*a(5,17)-4*a(239,16)
    assert F(314159265,10**8) < pi_lo < pi_hi < F(314159266,10**8)
    units = 10**18
    root = lambda v: isqrt(v*units**2)
    m = 50000
    total = sum(2*root(2*j+1)-root(2*j)-root(2*j+2) for j in range(m))
    slo = F(total-2*m,units) + F(units,4*(root(2*(m+1))+1))
    shi = F(total+2*m,units) + F(units,4*root(2*(m-1)))
    r2lo,r2hi = (2*slo)**2/pi_hi,(2*shi)**2/pi_lo
    q4lo,q4hi = r2lo**2/12,r2hi**2/12
    cost = F(1,2)+k/(16*b*b)
    assert cost == F(191,256)
    assert F(8578046,10**7)**2 < r2lo < r2hi < F(8578048,10**7)**2
    assert F(4608855,10**7)**4 < q4lo < q4hi < F(4608856,10**7)**4
    assert F(1498785,10**7)**10 < (q0*cost*q4lo)**3 < (q0*cost*q4hi)**3 < F(1498786,10**7)**10
    print("Heat r in (0.8578046,0.8578048), q in (0.4608855,0.4608856)")
    print("Asymptotic coefficient in (0.1498785,0.1498786)")


if __name__ == "__main__":
    heat()
    print("Gap certificate",certify(integerize([plus(Qnum,times(-F(1,100),Qden))])[0]))
    A = matrix()
    print("Matrix maximum degree",max(len(p)-1 for row in A for p in row),flush=True)
    P = times(-1,det(A))
    print("Determinant sign certificate",certify(P),flush=True)

