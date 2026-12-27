"""Independent fixed-point enclosure of DC margins for a near-axis start."""
from band import *
from math import floor
from collections import Counter
def ybound(score):
    # score/D, bisection for y on grid 10^-16
    T=10**16;lo=0;hi=50*T
    assert D<score<10**20*D
    while hi-lo>1:
        m=(lo+hi)//2
        a=b=l=h=D
        for k in range(1,171):
            a=a*m//(T*k);b=up(b*m,T*k)
            l+=a;h+=b
            if b<=1 and k>=101:break
        h+=b
        f=T*10**6+3394125*m
        if l*f>=score*T*10**6:hi=m
        elif h*f<=score*T*10**6:lo=m
        else:raise ArithmeticError('undecided bisection')
    return Q(lo,T),Q(hi,T)
def nw(y):return (Q('.027153')*y)**2*625000
def floor6(z):return floor(z*10**6)/1e6
def ceil6(z):return -floor6(-z)
def point(name,q,p,cs=None):
    if q.count(1)!=1:return
    tl,th=x2bounds(p)
    i=q.index(1)
    if not trap(q,i,tl,th,Q(0)):return
    if cs is None:cs=weighted(q)
    val,w=max((lower(m,tl),w)for k,w,m in cs)
    best=moments(th)[1]
    if val<=best:return
    yw=ybound(val)[0];yi=ybound(best)[1]
    r=fixed_radius(q,i,tl,th)
    if r==0 or yw<=yi:return
    assert trap(q,i,tl,th,r)
    return dict(shape=name,dbm=p,leader=i,w=w,leader_nW_hi=ceil6(nw(yi)),witness_nW_lo=floor6(nw(yw)),
      floor_pct=floor6(100*(1-(yi/yw)**2)),sine_radius=str(r),off_power_pct=floor6(100*r*r))
def summary():
    allq={r['shape']:[Q(r[f'q{j}'])for j in J]for r in rows(HERE/'ordered.csv')}
    sample=[]
    for key,q in allq.items():
        if q.count(1)>1:continue
        cand=weighted(q)
        for k in range(-200,-99 if key.startswith('S')else 1):
            z=point(key,q,k/10,cand)
            if z and z['floor_pct']>0:sample.append(z)
    save(HERE/'points.csv',sample)
    for part in (True,False):
        print('96 sweep' if part else '68 profiles')
        for ep in [1,5,10,20]:
            a=[r for r in sample if r['shape'].startswith('S')==part and r['floor_pct']>ep]
            print(ep,len(a),Counter(r['shape'] for r in a))
    for n,p in [('S15',-10.5),('S15',-10.0),('S38',-12),('W13',-15.0)]:
        print(next(a for a in sample if a['shape']==n and a['dbm']==p))
if __name__=='__main__':
    if not __debug__:raise ValueError("enable assertions")
    summary()
