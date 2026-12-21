"""Compare the polynomial determinant with fraction-free elimination."""
import verify

def bareiss(rows):
    a = [row[:] for row in rows]
    den = sign = 1
    for k in range(len(a)-1):
        if not a[k][k]:
            pivot = next((i for i in range(k+1,len(a)) if a[i][k]),None)
            if pivot is None:
                return 0
            a[k],a[pivot] = a[pivot],a[k]
            sign = -sign
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                a[i][j],rem = divmod(a[i][j]*a[k][k]-a[i][k]*a[k][j],den)
                if rem:
                    raise ArithmeticError("non-exact Bareiss division")
        den = a[k][k]
    return sign*a[-1][-1]

def horner(p,x):
    s=0
    for c in reversed(p):
        s=s*x+c
    return s

def main():
    a=verify.matrix()
    p=verify.det(a)
    n=len(p)-1
    bound=len(a)*max(len(q)-1 for row in a for q in row)
    if bound!=882 or n!=861:
        raise ArithmeticError("degree")
    for x in range(bound+1):
        if horner(p,x)!=bareiss([[horner(q,x) for q in row] for row in a]):
            raise ArithmeticError(x)
    print("PASS  883 exact determinant comparisons for degree at most 882")
    # Horner conversion of -p(256+t) and -(1+t)^n p(256t/(1+t)).
    for shift in (True,False):
        b=[-p[-1]]
        for i in range(n-1,-1,-1):
            if shift:
                b=[256*j+k for j,k in zip(b+[0],[0]+b)]
                b[0]-=p[i]
            else:
                b=[0]+[256*j for j in b]
                c=1
                for j in range(n-i+1):
                    b[j]-=p[i]*c
                    c=c*(n-i-j)//(j+1)
        if b[0]<=0 or min(b)<0:
            raise ArithmeticError("sign")
    print("PASS  both sign transforms recomputed by Horner expansion")
if __name__=='__main__':
    main()
