"""Certified low-drive cutoffs for the exact continuous RF model.
Run from this directory with Python 3.10+ and assertions enabled. No packages required.
"""
from fractions import Fraction as Q
from math import factorial,isqrt,log10
from collections import Counter
import csv
J=range(16)
T=10**36
X=10**10
V=Q('0.027153')
def read(name):
    with open(name,encoding='utf-8-sig') as file:return list(csv.DictReader(file))
def write(name,rows):
    with open(name,'w',newline='') as file:
        w=csv.DictWriter(file,list(rows[0]));w.writeheader();w.writerows(rows)
def up(n,d):return (n+d-1)//d
def ceil(x):return up(x.numerator,x.denominator)
def flsqrt(x):return isqrt(x.numerator//x.denominator)
def matrix_bound(squares):
    # Exact squared gain ratios with one entry equal to 1.
    d=[1-v for v in squares]
    top=ceil(T*max(d))
    Klocal=Q(0);K=Q(0)
    for lag in range(1,16):
        q=[];loc=Q(0);s=Q(0)
        for i in range(16-lag):
            j=i+lag
            a=2*d[i]*d[j]/(d[i]+d[j])
            w=2*squares[i]*squares[j]/(d[i]+d[j])
            if a==0:loc+=w
            s+=w
            q.append((ceil(T*a),ceil(T*w)))
        Klocal=max(Klocal,loc);K=max(K,s)
        def dominates(t):
            return t>max(a for a,w in q) and sum(up(T*w,t-a)for a,w in q)<=T
        l=0;h=sum(w for a,w in q)+max(a for a,w in q)+len(q)+1
        while not dominates(h):h*=2
        while l+1<h:
            m=(l+h)//2
            if dominates(m):h=m
            else:l=m
        assert dominates(h)
        top=max(top,h)
    return Q(top,T),Klocal,K
def rf_tail(x,R2,H):
    # Divide by D. Bound all m>=197 terms after removal of the pure leader.
    s=flsqrt(x*x*R2*T*T)+1
    assert s<=49*T
    return ceil(T*x*x*H*Q(196*s**195,2*factorial(195)*(196*T-s)*T**194))
def direct(x,R2,H,C,K):
    # a_m=x^(2m)/(4^m m!^2); b_m=a_m*((R^2)^m-1-m*(R^2-1))/(R^2-1)^2.
    y=x*x;z=y*R2
    a=b=T; h=d=f=value=0
    for m in range(1,99):
        den=4*m*m
        h=up(h*z.numerator,den*z.denominator)+up((m-1)*b*y.numerator,den*y.denominator)
        a=a*y.numerator//(den*y.denominator)
        b=up(b*y.numerator,den*y.denominator)
        d+=m*a;f+=h;value+=a
    return max(d-ceil(C*f),value-ceil(K*f))>rf_tail(x,R2,H)
def dbm(x):return 10*log10(float(10*V*V*x*x))
def dec(x):
    a=int(X*x)
    return str(a//X)+'.'+str(a%X).zfill(10)
def low(r):
    return low_squared([t*t for t in r])
def low_squared(q):
    assert len(q)==16 and min(q)>0 and max(q)==1 and q.count(1)==1
    R2=sum(q)
    C,Klocal,K=matrix_bound(q)
    H=sum(t/(1-t)for t in q if t<1)
    # Analytic cap lower endpoint using downward rounding.
    analytic=Q(flsqrt(16*X*X/(C+4*R2/3)),X)
    lo=int(analytic*X);hi=12*X
    if direct(Q(12),R2,H,C,K):lo=hi
    while lo+1<hi:
        mid=(lo+hi)//2
        if direct(Q(mid,X),R2,H,C,K):lo=mid
        else:hi=mid
    sharp=Q(lo,X)
    assert direct(sharp,R2,H,C,K) or sharp==analytic
    return analytic,sharp,C,Klocal
def table():
    rows=[]
    for a in read('gains.csv'):
        raw=[Q(a['r'+str(k)])for k in J]
        r=[t/max(raw)for t in raw];R2=sum(t*t for t in r)
        tied=r.count(1)>1
        if tied:analytic=sharp=C=Klocal=Q(0)
        else:analytic,sharp,C,Klocal=low(r)
        rows.append(dict(shape=a['shape'],leader=('tie' if tied else str(r.index(1))),R=float(R2)**.5,
          C_upper=('' if tied else str(C)),C_local=(''if tied else float(Klocal)),
          x_closed=dec(analytic),x_series=dec(sharp),S_closed=dec(Q(flsqrt(analytic**2*R2*X**2),X)),S_series=dec(Q(flsqrt(sharp**2*R2*X**2),X)),
          closed_dBm=(''if tied else dbm(analytic)),series_dBm=(''if tied else dbm(sharp))))
    write('thresholds.csv',rows)
    # The exact RF and quartic event example has irrational gain ratios.
    # Using their rational squares avoids a rounded proxy shape.
    sq=[Q(1) if k==1 else Q(3,4) if k in (7,13) else Q('0.08')**2 for k in J]
    R2=sum(sq)
    a,b,C,Klocal=low_squared(sq)
    example=dict(shape='Triplet',leader=1,R=float(R2)**.5,C_upper=str(C),C_local=str(Klocal),
        x_closed=dec(a),x_series=dec(b),S_closed=dec(Q(flsqrt(a**2*R2*X**2),X)),
        S_series=dec(Q(flsqrt(b**2*R2*X**2),X)),closed_dBm=dbm(a),series_dBm=dbm(b))
    write('triplet.csv',[example])
    print(example)
    certs=[]
    for a,t in zip(read('gains.csv')[:59],rows):
        for mode,levlist in [('controlled',[-20,-15,-10,-5,-3,0]),('fixed',[5,20,80,200] if a['shape'].startswith('W') else [])]:
            for lev in levlist:
                if mode=='fixed':x2=Q(lev,1000)*(10*max(Q(a['r'+str(k)]) for k in J)/V)**2
                else:x2=None
                def is_pass(k):
                    cutoff=Q(t[k])
                    # Compare against 10^(lev/10) in mW with rational integer powers.
                    if x2 is not None:return cutoff**2>=x2
                    return (10*V*V*cutoff**2)**10>=Q(10)**lev
                certs.append(dict(shape=a['shape'],mode=mode,level=lev,closed=int(is_pass('x_closed')),series=int(is_pass('x_series'))))
    write('passes.csv',certs)
    assert len(rows)==61 and len(certs)==498
    for k in ['closed','series']:print(k,sum(s[k] for s in certs),Counter((s['mode'],s['level'])for s in certs if s[k]))
    for r in rows:
        if r['shape'] in ('A12','W13','W36','W23','near','dominant','D','E'):print(r['shape'],r['x_closed'],r['x_series'],r['series_dBm'])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    table()
