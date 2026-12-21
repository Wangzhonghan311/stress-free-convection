"""Finite checks for the steady plane note. No PDE or continuum proof is automated."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
from math import comb


def check(statement, label):
    if not statement:
        raise ArithmeticError(label)


# Dimensions in the original coordinates, normalize horizontally before integrating in z.
counter = 0
for R, N in product(map(F, (1, 2, 9, 100, 7**5)), map(F, (1, 2, 3, 5, 49))):
    h = N**2/R
    L, eta, E, speed = 1/h, R/N**3, R**2/N**5, N*N*h
    check((R*h*h/speed, 1/(speed*h), eta*L) == (1, eta**2, E), 'PDE units')
    check((eta*h*N, h*R*(N-1)/speed**2) == (1, E*(N-1)/N), 'budgets')
    counter += 1
check(F(2,5)-F(3,8) == F(1,40), 'power gap')
print('PASS ', counter, 'exact scalings and the 1/40 power gap')

# psi = a*x*z + b*z^2 + c*x^2*z. Compare transport in both orientations.
counter = 0
for a, b, c, x, z, sign in product(range(-2,3), range(-1,2), range(-1,2), range(-3,4),
                                 [F(1,8), F(2), F(17,3)], [-1,1]):
    G = a*x + b*z + c*x*x
    ux, w = sign*(G+b*z), -sign*z*(a+2*c*x)
    check(ux*(a+2*c*x) + w*b == -w*G/z, 'advection')
    check(ux*z*(a+2*c*x) + w*(G+b*z) == 0, 'level tangent')
    counter += 1
print('PASS ', counter, 'signed transport identities')

# Formula (9). A constant slope larger than the threshold must cancel at both ends.
counter = 0
for D, B, b, V in product(map(F,(3,5,11)), map(F,(2,5,8)), [F(1,11), F(2,3)],
                          map(F,(-10**7,-31,35,10**8))):
    r = b/B
    def clip(u):
        return max(-2*b, min(2*b, u))
    bottom, top = clip(r*V)*V, clip(D*V)*V
    check(top-bottom == 0 and top != 0 and top+bottom != 0, 'trace sign')
    counter += 1
print('PASS ', counter, 'trace cancellations with dropped and reversed traces detected')

# Distributional Laplacian of h=min(x-a,0) on (-1,1), test against (1-x^2)^k.
def integral(power, a, b):
    return (b**(power+1)-a**(power+1))/(power+1)


counter = 0
for k, a in product(range(2,12), (F(i,9) for i in range(-8,9))):
    value = sum((-1)**j*comb(k,j)*2*j*(2*j-1) *
                (integral(2*j-1,F(-1),a)-a*integral(2*j-2,F(-1),a))
                for j in range(1,k+1))
    check(value == -(1-a*a)**k and value < 0, 'jump measure')
    counter += 1
# In (17), P=z*chi0, chi0=1 on [0,1/4], smoothstep to 0 at 3/4.
# Its piecewise polynomial analogue has an exactly zero integral of P'.
for m in range(2,9):
    # On [1/4,3/4], chi0(t) = (1-t)^m (1+m*t), t=2z-1/2.
    coeff = [F(0)]*(m+2)
    for j in range(m+1):
        coeff[j] += (-1)**j*comb(m,j)
        coeff[j+1] += (-1)**j*comb(m,j)*m
    mid = sum(v*(F(1,2) + (F(1,4) if j else F(0))) for j,v in enumerate(coeff))
    check(F(1,4)+mid == 0 and mid != 0, 'primitive')
print('PASS ', counter, 'side jumps and 7 zero-mean polynomial cutoff tests')

# Enumerate all noncrossing set partitions with at most eight ordered marks.
def words(prefix,n):
    if len(prefix)==n:
        yield prefix
    else:
        for j in range(max(prefix)+2):
            yield from words(prefix+(j,), n)


def noncrossing(w):
    return not any(w[i]==w[k] and w[j]==w[l] and w[i]!=w[j]
                   for i,j,k,l in combinations(range(len(w)), 4))


cases, instances = 0, 0
for n in range(1,9):
    count = 0
    for w in words((0,),n):
        if not noncrossing(w):
            continue
        count += 1
        parts = [{i for i,k in enumerate(w) if k==a} for a in set(w)]
        spans = [set(range(min(q),max(q)+1)) for q in parts if len(q)>1]
        for cutoff in range(2,n+2):
            long = [v for v in spans if len(v)>=cutoff]
            chosen = [v for v in long if not any(v<u for u in long)]
            discarded = set().union(*chosen)
            check(sum(map(len,chosen))==len(discarded), 'maximal cap disjointness')
            check(all(len(q-discarded)<cutoff for q in parts), 'candidate count')
            check(all(max(q)-min(q)+1<cutoff for q in parts if q-discarded), 'span')
            instances += 1
    check(count==comb(2*n,n)//(n+1), 'Catalan enumeration')
    cases += count
check(not noncrossing((0,1,0,1)), 'bad interlacing pattern')
print('PASS ', cases, 'noncrossing partitions,', instances, 'cutoff cases, interlacing fault rejected')
print('Finite checks only. No continuum compactness, PDE, planar selection or priority certification.')

