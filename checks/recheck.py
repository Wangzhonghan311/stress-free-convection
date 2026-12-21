"""Recompute the six by six matrices by directly solving the ODE on
a half-line at selected rational frequencies. Independent of the Gram
derivative formula. Supplement to the all-frequency check in verify.py.
"""
from fractions import Fraction as F
from math import factorial
import verify

k, beta, t, g, h = F(7,4), F(2,3), F(10), F(29,20), F(29,15)


def inverse(x, term):
    """Solve (-d2+x2) v = a y^j exp(-p y), v(0)=v(infinity)=0."""
    a, j, p = term
    c = [0]*(j+3)
    for i in range(j,-1,-1):
        c[i] = ((a if i == j else 0) - 2*p*(i+1)*c[i+1]
                + (i+1)*(i+2)*c[i+2])/(x**2-p**2)
    return [(c[i],i,p) for i in range(j+1)] + [(-c[0],0,x)]


def product(u,v,div_a=False):
    n = int(div_a)
    return sum(a*b*factorial(i+j-n)/((k if n else 1)*(p+q-2*beta*n)**(i+j+1-n))
               for a,i,p in u for b,j,q in v if a and b)


def entries(x):
    r = 2*(g-beta)
    gap = 1-t**2/(16*k*x)*(1/r**2-1/(r+2*x)**2-4*x/(r+2*x)**3)
    H, L, K = [], [], []
    for j in range(6):
        if j == 0:
            u = [(x,0,x)]
            v = [(-t*x/4,2,x+g)]
        else:
            p = x+h
            u = [(p*p-x*x,j,p), (-2*p*j,j-1,p), (j*(j-1),j-2,p)]
            v = [(x,j,p),(x*t/2,j+1,p+g)]
        H.append(u)
        L.append(v)
        K.append([e for a,i,p in v for e in inverse(x,(a*t*x/(2*k),i,p+g-2*beta))])
    return [[product(H[i],H[j])+product(L[i],L[j],True)+product(K[i],K[j])/gap
             - (F(17,320) if i==j==0 else 0) for j in range(6)] for i in range(6)]


def evaluate(poly,X):
    w = 0
    for a in reversed(poly):
        w = w*X+a
    return w


def check():
    A = verify.matrix()
    for X in [1,10,37,50,60,75,90,104,114,120,144,240,256,750,1200,120000]:
        B = entries(F(X,120))
        scale = evaluate(A[1][1],X)/B[1][1]
        assert scale > 0
        for i in range(6):
            for j in range(i+1):
                assert B[i][j]*scale == evaluate(A[i][j],X)
        # Symmetric elimination from the bottom right.
        for i in range(5,0,-1):
            assert B[i][i] > 0
            B = [[B[j][l]-B[j][i]*B[i][l]/B[i][i] for l in range(i)]
                 for j in range(i)]
        assert B[0][0] < 0
        if X == 114:
            # Trying to certify the same five functions at 0.053 would fail.
            assert B[0][0] + F(17,320)-F(53,1000) > 0
    print("16 rational frequencies, 336 coefficient comparisons passed.")
    print("Tightening q0 to 0.053 for this certificate fails at x=19/20.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check()

