import numpy as np, math,sys,csv
from pathlib import Path
J=np.arange(16)
unit=lambda x:x/np.linalg.norm(x)
C=np.exp(2j*np.pi*np.outer(J,np.arange(512))/512)
def jets(b,u):
    X=C*b[:,None]
    z=u@X;d=abs(z)**2/4
    a=np.ones_like(d);s=a.copy();p=a.copy();q=a/2
    for k in range(1,120):
        a*=d/(k*k);s+=a;p+=a/(k+1);q+=a/((k+1)*(k+2))
        if (a/s).max()<1e-18:break
    F=s.mean();E=(X*z.conj()).real
    g=E@p/(2*s.sum())
    H=((X*p)@X.conj().T).real/(2*s.sum())+(E*q)@E.T/(4*s.sum())
    return F,g,H
def qs(b):
    v=np.array([1.]);w=[1.]
    for k in range(1,99):
        v=np.convolve(v,b*b)/(4*k*k)
        w.append(max(v))
        if w[-1]<1e-16:break
    return np.array(w)
def box(b,steps=24,v=False):
    S=np.linalg.norm(b)
    f,g,H=jets(b,b/S)
    q=qs(b);J=np.arange(len(q))
    ml=max(2*k-2*np.maximum(k-J,0)@q/f for k in J)
    mh=min(S,min(2*k+2*np.maximum(J-k,0)@q/f for k in J))
    Q=np.array([sum(qs(b*(np.arange(16)!=j))) for j in range(16)])
    l=np.maximum(np.log(f/Q),0)/b
    h=np.minimum(1,b/ml)
    if v:print('initial',S,ml,mh,f,h@b,'Q/f',np.round(Q/f,2))
    for k in range(steps):
        A,g,H=jets(b,l)
        B,y,Y=jets(b,h)
        ml=max(ml,np.linalg.norm(g),max(g/h))
        mh=min(mh,np.linalg.norm(y))
        test=max(np.linalg.eigvalsh(Y-np.outer(g,g)))/ml
        if v:print(k,'box',np.linalg.norm(h-l),ml,mh,test)
        if test<1:return k
        ll=np.maximum(l,g/mh)
        hh=np.minimum(h,y/ml)
        ll=np.maximum(ll,np.sqrt(np.maximum(0,1-h@h+h*h)))
        hh=np.minimum(hh,np.sqrt(np.maximum(0,1-l@l+l*l)))
        if np.linalg.norm(l-ll)+np.linalg.norm(h-hh)<1e-10:break
        l,h=ll,hh
    return -1
for x in [2,3.68,5.95,8.45,11.64]:print(x,box(x*np.ones(16),v=x==8.45))
p=Path('../../mrt_recovery/assessment.csv')
rows=list(csv.DictReader(p.open()))
for r in rows[:8]:
 b=np.array([float(r['b'+str(i+1)]) for i in J])
 print(r['shape'],r['dbm'],box(b,v=r['dbm']=='-5'))
