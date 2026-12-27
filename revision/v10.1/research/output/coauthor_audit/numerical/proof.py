"""Computer-assisted contraction test for the six nominal decimal links.
All decisions use integer arithmetic. Floating point selects a trial bound only.
See PROOF.md. Do not use python -O."""
from math import isqrt, factorial
from fractions import Fraction as Q
import csv,sys,os,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
D=10**40;R=10**8;J=range(16);N=34
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def norm(G):
    d=isqrt(D**2*dot(G,G))+1
    return [D**2*x//d for x in G]
def gain(name,power):
    row=next(r for r in csv.DictReader((ROOT/'shapes.csv').open()) if r['shape']==name)
    v=[Q(row['raw'+str(i+1)]) for i in J]
    # x = 10*10^((power-30)/20) / V0
    assert (4*power).is_integer()
    K=Q(10*D,1)**80/Q('0.027153')**80/Q(10)**int(120-4*power)
    l,h=0,6*D
    assert h**80>K
    while h-l>1:
        z=(h+l)//2
        if z**80<=K:l=z
        else:h=z
    b=[int(l*x/max(v)) for x in v]
    assert dot(b,b)<(6*D-100)**2
    return b
def matvec(M,U):return [dot(v,U) for v in M]
def evaluate(b,u):
    a=np.array([b[i]*u[i] for i in J],object)
    c=np.convolve(a,a[::-1]);ss=np.convolve(a,a)
    v=np.array([D],object)
    p=np.zeros(31,object);q=p.copy();p[0]=D;q[0]=D//2
    f=D
    for n in range(1,N+1):
        v=np.convolve(v,c)//(4*D**4*n*n)
        f+=v[15*n]
        t=v[15*n:15*n+31]//(n+1)
        p[:len(t)]+=t;q[:len(t)]+=t//(n+2)
    minus=np.convolve(c,np.r_[q[:0:-1],q])[45:61]
    plus=np.convolve(ss,np.r_[q[:0:-1],q])[30:61]
    G=[int(b[i]*sum(a[j]*p[abs(i-j)] for j in J)//(2*D**3)) for i in J]
    H=[[int(b[i]*b[j]*(4*D**4*p[abs(i-j)]+minus[abs(i-j)]+plus[i+j])//(8*D**6)) for j in J] for i in J]
    return int(f),G,H
def positive(A):
    old=1
    for k in J:
        p=A[k][k]
        assert p>0
        for i in range(k+1,16):
            for j in range(i,16):
                A[i][j]=A[j][i]=(A[i][j]*p-A[i][k]*A[k][j])//old
        old=p
def lipschitz(u,G,H):
    # P_G H P_u / |G|, scale R.
    U=dot(u,u);S=dot(G,G);d=isqrt(S)
    assert d>D//2
    z=matvec(H,u)
    P=[[H[i][j]*U-z[i]*u[j] for j in J] for i in J]
    w=matvec(list(zip(*P)),G)
    Y=[[(R*(P[i][j]*S-G[i]*w[j]))//(U*S*d) for j in J] for i in J]
    val=int(np.linalg.norm(np.array(Y,float),2))+10
    positive([[val**2*(i==j)-dot(Y[i],Y[j]) for j in J] for i in J])
    return val+16+5000
def check(args):
    name,pow,tag=args
    b=gain(name,pow);ii=sorted(J,key=lambda i:-b[i])[:2]
    u=norm(b if tag=='MRT' else [D*int(i in ii) for i in J])
    err=1000;added=10**12;rad=D//10**11;peak=0;hi=0
    for k in range(5001):
        assert D**2-20*D<=dot(u,u)<=D**2
        f,G,H=evaluate(b,u)
        assert D<=f<10*D
        a=lipschitz(u,G,H)
        v=norm(G)
        dist=[i-j for i,j in zip(u,v)]
        move=isqrt(dot(dist,dist))+1
        peak=max(err,peak);hi=max(a,hi)
        assert err<rad, (name,tag,k,err)
        if a<R and move+added+(a*rad+R-1)//R<rad and move<10**(40-14):
            return dict(shape=name,dbm=pow,start=tag,steps=k,peakError_D=peak,
                peakLip_R=hi,terminalLip_R=a,move_D=move,F_D=f,**{'u'+str(i+1):u[i] for i in J})
        err=(a*err+R-1)//R+added
        u=v
    raise ValueError('trajectory did not close')
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor,as_completed
    if not __debug__:raise RuntimeError('assertions required')
    pts={'A12':-13.75,'W23':-17.25,'W22':-19.25,'A03':-16.75,'W16':-18.5,'W17':-15.25}
    tasks=[(s,x,t) for s,x in pts.items() if len(sys.argv)<2 or s in sys.argv[1:] for t in ['MRT','pair']]
    with ProcessPoolExecutor(4) as pool, (ROOT/('certified.csv' if len(sys.argv)==1 else 'partial.csv')).open('w',newline='') as f:
        results={}
        for k,fut in enumerate(as_completed([pool.submit(check,z) for z in tasks])):
            r=fut.result();results[r['shape'],r['start']]=r
            if k==0:w=csv.DictWriter(f,r.keys());w.writeheader()
            print(list(r.values())[:8],flush=True)
            w.writerow(r);f.flush()
        for s,x,t in tasks:
            if t=='MRT':
                a=results[s,t];b=results[s,'pair']
                assert b['F_D']-a['F_D']>10**33
                assert sum((a['u'+str(i+1)]-b['u'+str(i+1)])**2 for i in J)>D*D//10000
        print("Verified distinct ordered limits on",len(tasks)//2,"links")
