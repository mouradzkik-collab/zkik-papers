from fractions import Fraction as F
from itertools import product
from math import gcd
import sys
def primes(y): return [p for p in range(3,y+1) if all(p%q for q in range(2,int(p**.5)+1))]
def nu(D,p): return len({d%p for d in D})
def ratio_direct(n,ps):
    tot=F(0)
    for j in range(1,2*n):
        if j%2: continue
        r=F(2)
        for p in ps:
            r*=F(p*(p-nu((0,j,2*n),p)),(p-1)*(p-nu((0,2*n),p)))
        tot+=r
    return tot
def rho(x):
    fx=x-(x.numerator//x.denominator)
    return F(0) if fx==0 else 1-2*fx
def N(k,t,m): return sum(1 for i in range(1,m) if (m-k*i)>0 and (m-k*i)%t==0)
def decomposition(n,ps):
    lam=lambda p:F(p,(p-1)*(p-2)); u=lambda p:(p-3)*lam(p)
    eta=lambda p:F(p,(p-1)**2); v=lambda p:1-F(1,(p-1)**2)
    # each p: choose position in {k,t,h,none}
    terms=[]
    for choice in product(range(4),repeat=len(ps)):
        W=F(1);k=t=h=1;ok=True
        for p,c in zip(ps,choice):
            if n%p:
                w=[lam(p),lam(p),F(0),u(p)][c]
            else:
                w=[F(0),F(0),eta(p),v(p)][c]
            if w==0: ok=False;break
            W*=w
            if c==0:k*=p
            elif c==1:t*=p
            elif c==2:h*=p
        if ok: terms.append((W,k,t,h))
    Mdir=sum(2*W*N(k,t,n//h) for W,k,t,h in terms)
    S=sum(W*(N(k,t,n//h)-F(n//h,k*t)) for W,k,t,h in terms if 1<k<t)
    A=sum(W*rho(F(n//h,t)) for W,k,t,h in terms if k==1<t)
    M=sum(W for W,k,t,h in terms if k==1)
    pop_ok=all(2*(N(k,t,n//h)-F(n//h,k*t))==rho(F((n//h)*pow(k,-1,t),t))+rho(F((n//h)*pow(t,-1,k),k)) for W,k,t,h in terms if 1<k<t)
    return Mdir, 2*n+4*S+2*A-2*M, pop_ok
bad=0;cnt=0
for y in (7,11):
    ps=primes(y)
    for n in range(2,61):
        d=ratio_direct(n,ps); m1,m2,pop=decomposition(n,ps)
        cnt+=1
        if not(d==m1==m2 and pop): bad+=1; print("FAIL",y,n,float(d),float(m1),float(m2),pop)
print("cases",cnt,"failures",bad)
