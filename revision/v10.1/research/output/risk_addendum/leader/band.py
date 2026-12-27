"""A power-interval warning for continued operation near a strong tone.
All pass/fail decisions use integer or rational inequalities. No optimizer.
Run python -B band.py. Input q_j are squared gain ratios in frequency order.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import sqrt, log10, isqrt
import csv, sys, argparse
from functools import lru_cache
D=10**36
J=range(16)
HERE=Path(__file__).resolve().parent
def rows(f):
    with open(f,encoding="utf-8-sig") as h:return list(csv.DictReader(h))
def save(f,a):
    if not a: return
    with open(f,"w",newline="")as h:
        w=csv.DictWriter(h,fieldnames=a[0]);w.writeheader();w.writerows(a)
def up(i,k):return -((-i)//k)
def down(q):return (q.numerator*D)//q.denominator
def high(q):return up(q.numerator*D,q.denominator)
def db(x):return 20*log10(.027153*float(x))+10
@lru_cache(None)
def x2bounds(dbm):
    # milli-dBm integer. x^2 = 10^(dbm/10) / (10 Vd^2)
    d=Q(str(dbm))*1000
    assert d.denominator==1
    n=d.numerator
    if n % 100 == 0:
        z=10**(1800+n//100)
        a,b=0,10**18+1
        while b-a>1:
            m=(a+b)//2
            if m**100<=z:a=m
            else:b=m
        r=Q(1,10)/Q('0.027153')**2
        return r*a/10**18,r*b/10**18
    r=Q(1,10)/Q('0.027153')**2
    u=round(10**(n/10000)*10**12)
    def cmp(v):
        return v**10000 * 10**max(0,-n) <= 10**(120000+max(0,n))
    assert cmp(u-1) and not cmp(u+1)
    return r*(u-1)/10**12,r*(u+1)/10**12
def moments(t):
    # Bound I0(sqrt(t)) and J(t)=2 I1(sqrt(t))/sqrt(t), scaled by D
    assert 0<=t<=300
    a=t.numerator;b=4*t.denominator
    lo=hi=f=g=p=q=D
    for n in range(1,65):
        lo=lo*a//(b*n*n);hi=up(hi*a,b*n*n)
        f+=lo;g+=hi;p+=lo//(n+1);q+=up(hi,n+1)
    tail=2*up(hi*a,b*65**2)
    return f,g+tail,p,q+tail
def blocks(q,i):
    for j in J:
        if j!=i:yield q[j],q[2*i-j] if 2*i-j in J else Q(0)
def stable(q,i):
    top=max((p+r-2*p*r)/(1-p*r) for p,r in blocks(q,i))
    def ok(x):
        _,g,p,_=moments(x*x)
        return p>top*g
    lo,hi=Q(0),Q(12)
    if ok(hi):return hi
    for _ in range(32):
        mid=(lo+hi)/2
        if ok(mid):lo=mid
        else:hi=mid
    return lo
def conv(a,b):
    out=[0]*(len(a)+len(b)-1)
    for j,y in enumerate(b):
        if y:
            for i,x in enumerate(a):out[i+j]+=x*y
    return out
def candidate(q,k,w,nterms=14):
    # u proportional to r on k highest gains with leader multiplied by w
    order=sorted(J,key=lambda j:-q[j])
    fac=[Q(1) if j in order[:k] else Q(0) for j in J]
    fac[order[0]]=Q(w)
    a=[down(f*r) for f,r in zip(fac,q)]
    mass=high(sum(r*f*f for r,f in zip(q,fac)))
    v=[D];mom=[D];den=1
    for n in range(1,nterms+1):
        v=[z//D for z in conv(v,a)]
        den*=mass
        mom.append(sum(y*y for y in v)*D**(n-1)//den)
    return (k,w,mom)
def lower(mom,t):
    v=D;res=D
    for n,m in enumerate(mom[1:],start=1):
        v=(v*t.numerator)//(t.denominator*4*n*n)
        res+=m*v//D
    return res
def warning(cand,t,eps):
    return lower(cand[2],t)>moments(t/(1-eps))[1]
def cross(cand,xmax,eps):
    if not warning(cand,xmax*xmax,eps):return None
    lo,hi=Q(0),xmax
    for _ in range(26):
        mid=(lo+hi)/2
        if warning(cand,mid*mid,eps):hi=mid
        else:lo=mid
    return hi
def weighted(q):
    return [candidate(q,k,w) for k,w in [(16,1),(16,2)]]
def trap(q,i,tlo,thi,rho):
    # uniform bound on the sine of the next off-tone angle
    f,g,p,u=moments(thi)
    _,_,j,_=moments(tlo*(1-rho*rho))
    R=sum(q)-1
    z=Q(isqrt(high(thi*R*rho*rho)*D)+1,D)
    if z>=2:return False
    # phi(z)=(exp(z)-1)/z <= 1/(1-z/2)
    c=Q(isqrt(down(1-rho*rho)*D),D)
    m=c*j*(1-z/2)
    # m strictly exceeds the largest eigenvalue of each scaled block
    for a,b in blocks(q,i):
        if m<=g*a or m<=g*b or (m-g*a)*(m-g*b)<=a*b*(g-p)**2:return False
    return True
def fixed_radius(q,i,tlo,thi):
    lo,hi=Q(0),Q(1)
    for _ in range(24):
        m=(lo+hi)/2
        if trap(q,i,tlo,thi,m):lo=m
        else:hi=m
    return lo
def assess(name,q,epslist):
    assert all(v>0 for v in q) and len(q)==16 and max(q)==1
    if q.count(1)!=1:return []
    i=q.index(1);xmax=stable(q,i)
    if db(xmax)<-20.001:return []
    cs=weighted(q)
    res=[]
    for ep in epslist:
        rad=[(cross(c,xmax,ep),c)for c in cs]
        hits=[(m,c)for m,c in rad if m is not None]
        if hits:
            a,c=min(hits,key=lambda pair:pair[0]);k,w,_=c
            assert warning(c,a*a,ep)
            xraw=rad[0][0]
            res.append(dict(shape=name,eps_pct=float(100*ep),leader=i,k=k,w=w,x_L=str(a),x_R=str(xmax),
             dbm_L=db(a),dbm_R=db(xmax),width=db(xmax)-db(a),mrt_dBm_L=db(xraw) if xraw else ''))
    return res
def main():
    cases=rows(HERE/'ordered.csv')
    out=[]
    for row in cases:
        q=[Q(row[f'q{j}']) for j in J]
        out+=assess(row['shape'],q,[Q(1,100),Q(1,20),Q(1,10),Q(1,5)])
    save(HERE/'bands.csv',out)
    for d in out: print(d['shape'],d['eps_pct'],d['k'],d['w'],round(d['dbm_L'],5),round(d['dbm_R'],5),d['mrt_dBm_L'])
    print('Total',len(out))
if __name__=='__main__':
    assert __debug__
    main()
