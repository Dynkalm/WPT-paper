"""Global upper comparison on the 1,7,13 face. Integer Bernstein coefficients.
Run with assertions. See PROOF.md. Uses no quadrature or fitted optimizer."""
from fractions import Fraction as Q
from math import isqrt,comb,factorial as fact,lcm
from functools import lru_cache
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np, json
X=Q('1.6025708250531') # ABOVE the enclosed exchange, used only off the local patch
H=Q('0.1867343319523');L=Q('0.3325250584194')
D=10**65
R=Q(isqrt(3*D**2//4)+1,D);assert R**2>Q(3,4)
N=16
degree=4*N
def up(q):return -((-q.numerator)//q.denominator)
@lru_cache(None)
def poly(a,b,c):
    # (1-t^2)^a (2t)^b (1+t^2)^c
    u=np.array([(-1)**j*comb(a,j) for j in range(a+1)],object)
    v=np.array([comb(c,j) for j in range(c+1)],object)
    z=np.zeros(degree+1,object)
    z[b:b+2*(a+c)+1:2]=np.convolve(u,v)*(1<<b)
    return z
def lower():
    eps=Q(2*4**(2*N+1),fact(2*N-1))*Q(2*N,2*N-4)
    base=poly(0,0,2*N)
    P=-np.outer(base,base)*up(D*eps)
    for n in range(1,N+1):
        w=(X**2/4)**n/fact(n)**2
        u=base-poly(2*n,0,2*N-2*n)
        assert u[0]==u[1]==0
        P[:-2]+=np.outer(u[2:],base)*int(D*w)
        # (middle count, last count), sorted by index sum
        terms=defaultdict(list)
        for j in range(n+1):
            for k in range(n-j+1):
                terms[j+2*k].append((j,k,comb(n,j)*comb(n-j,k)))
        coeff=Counter()
        for block in terms.values():
            for j,k,c in block:
                for l,h,t in block:coeff[j+l,k+h]+=c*t
        assert coeff.pop((0,0))==1
        for (j,k),m in coeff.items():
            s=j+k;assert s>=2
            left=poly(2*n-s,s,2*N-2*n)
            right=poly(j,k,2*N-s)
            P[:-2]-=np.outer(left[2:],right)*up(D*w*R**s*m)
    return P
def bernstein(P):
    c=lcm(*(comb(degree,k)for k in range(degree+1)))
    A=np.array([[comb(i,j)*(c//comb(degree,j)) for j in range(degree+1)]for i in range(degree+1)],object)
    return A@P@A.T
def check(absolute=None,half_width=Q(1,10**6),path="exclusion.json"):
    # Repeated midpoint de Casteljau splitting in both axes.
    n=degree
    mat=np.array([[comb(i,j)*2**(n-i) for j in range(n+1)]for i in range(n+1)],object)
    M=[mat,mat[::-1,::-1]]
    counts=Counter();boxes=[]
    def visit(P,i,j,k):
        if min(P.flat)>0:
            counts[k]+=1;return
        m=1<<k
        if all(max(abs(t-m*c),abs(t+1-m*c))<m*half_width for t,c in [(i,H),(j,L)]):
            boxes.append([i,j,k]);return
        assert k<25,(i,j,k)
        for a in range(2):
            left=M[a]@P
            for b in range(2):visit(left@M[b].T,2*i+a,2*j+b,k+1)
    P=lower()
    if absolute is not None:
        # P bounds (I0-F)/h² after denominator clearing. Restore h².
        # Only the negative tail allowance has h degree greater than 4N-2.
        # Before restoring h², replace -eps by -eps/h² (h in (0,1]).
        eps=Q(2*4**(2*N+1),fact(2*N-1))*Q(2*N,2*N-4)
        base=poly(0,0,2*N)
        both=np.outer(base,base)
        P+=both*up(D*eps)
        assert max(abs(t)for t in P[-2:].flat)==0
        assert absolute>eps
        Qnew=both*(int(absolute*D)-up(D*eps))
        Qnew[2:]+=P[:-2];P=Qnew
    visit(bernstein(P),0,0,0)
    assert boxes
    assert sum(Q(n,4**k) for k,n in counts.items())+sum(Q(1,4**k)for i,j,k in boxes)==1
    print('strictly excluded',sum(counts.values()),'patch',len(boxes), 'depth',max(counts))
    Path(path).write_text(json.dumps(dict(x=str(X),h=str(H),l=str(L),half_width=str(half_width),N=N,positive=counts,patch=boxes),indent=2))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    check()
