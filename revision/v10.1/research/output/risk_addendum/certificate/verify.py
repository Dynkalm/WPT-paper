"""A finite-prefix DC-loss certificate for the exact continuous RF problem.
The proof uses Python integer arithmetic. NumPy object arrays implement integer
convolutions. Float values only propose a spectral bound or report the results.
Run in a working copy using Python 3.10+, NumPy and assertions enabled.
"""
import csv, math, time
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
D=10**42
N=42
J=range(16)
ROOT=Path(__file__).resolve().parent

def ceildiv(a,b):
    return -(-a//b)
def ceilroot(a):
    return math.isqrt(a)+1
def dot(a,b):
    return int(sum(x*y for x,y in zip(a,b)))
def norm_bounds(lo,hi):
    mn=math.isqrt(dot(lo,lo))
    mx=ceilroot(dot(hi,hi))
    assert mn>0 and min(lo)>=0
    return [D*x//mx for x in lo],[ceildiv(D*x,mn) for x in hi]
def direction(ray):
    return norm_bounds([D*x for x in ray],[D*x for x in ray])
def b_bounds(gains,dbm):
    # The input strings and nominal diode voltage are exact.
    a=(Q(dbm)-30)/20
    q=a.denominator
    target=Q(10)**a.numerator*(10*D/Q('0.027153'))**q
    target=target.numerator//target.denominator
    low,high=0,8*D
    assert low**q<=target<high**q
    while high-low>1:
        mid=(low+high)//2
        if mid**q<=target: low=mid
        else: high=mid
    r=[x/max(gains) for x in gains]
    assert min(r)>0 and len(r)==16
    b=([int(low*x) for x in r],[math.ceil(high*x) for x in r])
    assert dot(b[1],b[1])<=(8*D)**2
    return b
def jet(b,u,upper,hessian):
    """Bound F and its first two derivatives at one corner through degree 2N.
    Only equal numbers of positive and negative RF frequencies contribute."""
    div=ceildiv if upper else int.__floordiv__
    a=np.array([div(b[i]*u[i],D)for i in J],object)
    v=np.array([D],object)
    f=D**2
    g=[0]*16
    m=[0]*16
    d=[0]*31
    z=None
    for n in range(1,N+1):
        vl=np.convolve(v,a)
        w=(vl+(2*D*n-1 if upper else 0))//(2*D*n)
        f+=int(w@w)
        for i in J:
            g[i]+=int(v@w[i:i+len(v)])
        if hessian:
            for i in range(min(len(v),16)):
                m[i]+=int(v[i:]@v[:len(v)-i])
            if z is not None:
                for i in range(31):
                    d[i]+=int(z@w[i:i+len(z)])
        z,v=v,w
    # For F, gradient and Hessian the tails are each < 1/D (proved in run).
    extra=int(upper)
    F=div(f,D)+extra
    G=[div(b[i]*g[i],D**2)+extra for i in J]
    H=None if not hessian else [[div(b[i]*b[j]*(m[abs(i-j)]+d[i+j]),2*D**3)+extra for j in J]for i in J]
    return F,G,H

def positive(M):
    # Bareiss elimination. Leading principal minors >0 imply positive definiteness.
    prev=1
    for k in J:
        p=M[k][k]
        assert p>0
        for i in range(k+1,16):
            for j in range(i,16):
                val,rem=divmod(M[i][j]*p-M[i][k]*M[k][j],prev)
                assert rem==0
                M[i][j]=M[j][i]=val
        prev=p
def tangential(ul,uu,hl,hu):
    # u actual, ul <= u <= uu. Tangent v satisfies |v.ul|<=||uu-ul||.
    tau=10000
    A=[[hl[i][j]*D-tau*ul[i]*ul[j] for j in J] for i in J]
    trial=math.ceil(np.linalg.eigvalsh(np.array(A,float)/(D*D))[-1]*1e6)+1
    positive([[int(i==j)*trial*(D**2//10**6)-A[i][j] for j in J] for i in J])
    err=ceilroot(sum((hu[i][j]-hl[i][j])**2 for i in J for j in J))
    alpha=trial*(D//10**6)+err+ceildiv(tau*sum((uu[i]-ul[i])**2 for i in J),D)
    return alpha

def wall(b,u,jetlo,jethi,r):
    """Rounding a bound outward only loosens the certificate."""
    ul,uu=u
    _,gl,hl=jetlo
    F,gu,hu=jethi
    S=ceilroot(dot(b[1],b[1]))
    m=dot(ul,gl)//D
    e=ceilroot(dot(gu,gu)-m*m)
    hlc=[dot(row,ul)//D for row in hl]
    huc=[ceildiv(dot(row,uu),D) for row in hu]
    dl=dot(hlc,ul)//D
    d=ceildiv(dot(huc,uu),D)
    h=ceilroot(dot(huc,huc)-dl**2)
    a=tangential(ul,uu,hl,hu)
    if r is None:
        # Automatic radius from the unique interior maximizer of the cubic q.
        # A proposed radius is accepted only by the exact wall inequalities.
        c1=m-a+Q(2*e*S,3*D)
        c2=h+Q(m*S,3*D)
        assert c1>0
        root=2*float(c1)/(2*float(c2)+math.sqrt(4*float(c2)**2+3*d*float(c1)))
        r=Q(round(root*10**5),10**5)
    assert r>0 and S*r<3*D
    # rho(z) <= 1/(1-z/3) for 0<=z<3.
    delta=math.floor(m-(a+r*h+r*r*d/4)/(1-S*r/(3*D)))
    margin=r*delta/2-e
    upper=F+ceildiv(e**2,2*delta) if margin>0 else None
    return dict(radius=float(r),S=S,F=F,m=m,e=e,a=a,h=h,d=d,delta=delta,margin=math.floor(margin),upper=upper)
def voltage(F):
    # y in [0,16], grid 10^-13. Bisection with positive Taylor terms.
    unit=10**13
    lo,hi=0,16*unit
    assert D<=F<=3000*D
    while hi-lo>1:
        i=(lo+hi)//2
        v=w=low=high=D
        for k in range(1,90):
            v=v*i//(k*unit)
            w=ceildiv(w*i,k*unit)
            low+=v
            high+=w
        high+=w # all later terms sum to less than term 89 for y<=16
        fac=unit*10**6+3394125*i
        if high*fac<=F*(unit*10**6):lo=i
        elif low*fac>=F*(unit*10**6):hi=i
        else:raise ArithmeticError('refine bisection')
    return Q(lo,unit),Q(hi,unit)
def nw(y):
    return (Q('0.027153')*y)**2*10**9/1600
def floor6(x):
    return math.floor(x*10**6)/10**6
def ceil6(x):
    return math.ceil(x*10**6)/10**6
def certify(name,gains,dbm,start,k,r):
    b=b_bounds(gains,dbm)
    u=norm_bounds(*b) if start=='MRT' else direction([1]*16)
    for _ in range(k):
        u=norm_bounds(jet(b[0],u[0],False,False)[1],jet(b[1],u[1],True,False)[1])
    L=jet(b[0],u[0],False,True)
    U=jet(b[1],u[1],True,True)
    bounds=wall(b,u,L,U,None if r is None else Q(r))
    assert bounds['upper'] is not None
    top=voltage(bounds['upper'])[1]
    sec=sorted(J,key=lambda j:-gains[j])[:2]
    candidate=[]
    for inds in (sec[:1],sec):
        v=direction([int(i in inds) for i in J])
        f0=jet(b[0],v[0],False,False)[0]
        candidate.append((voltage(f0)[0],','.join(map(str,inds))))
    lo,win=max(candidate)
    floor=100*(1-(top/lo)**2)
    assert floor>1
    return dict(profile=name,dbm=dbm,start=start,prefix=k,witness=win,radius=bounds.pop('radius'),
                cap_nW_upper=ceil6(nw(top)),witness_nW_lower=floor6(nw(lo)),loss_pct_lower=floor6(floor),
                prefix_width=max(y-x for x,y in zip(*u))/D,**{j:float(x/D) for j,x in bounds.items()})
def run(fixed=False):
    if not __debug__:raise ValueError('enable assertions')
    # Tail bound after two differentiations, S<=8. Higher Taylor degrees
    # are bounded pointwise in the original integral. Smaller orders use
    # lower powers of 8 outside the exponential and larger factorials.
    assert 2*N<197 and D*64*8**(2*N-1)*(2*N)<math.factorial(2*N-1)*(2*N-8)
    gains={r[0]:list(map(Q,r[1:]))for r in list(csv.reader((ROOT/'profiles.csv').open()))[1:]}
    cases=[('15','-11',6,7,'.06'),('50','-11.3',8,9,'.05'),('50','-11.4',14,14,'.035'),('A12','-13.75',14,14,'.038')]
    data=[]
    for name,p,k,l,r in cases:
        for start,t in [('MRT',k),('equal',l)]:
            if fixed: t,r=16,None
            a=time.perf_counter()
            row=certify(name,gains[name],p,start,t,r)
            data.append(row)
            print(name,p,start,t,row['cap_nW_upper'],row['witness_nW_lower'],row['loss_pct_lower'],'%',round(time.perf_counter()-a,3),'s',flush=True)
    with (ROOT/('fixed16.csv' if fixed else 'proof.csv')).open('w',newline='')as f:
        w=csv.DictWriter(f,list(data[0]))
        w.writeheader()
        w.writerows(data)
if __name__=='__main__':
    import sys
    run('--fixed16' in sys.argv)

