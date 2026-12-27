"""Outward bounds for the aligned 16-tone exponential model.
Only integer operations affect the proof. NumPy object arrays convolve Python
integers, never FFTs. All real bounds carry a scale D unless otherwise stated.
"""
import csv, math, argparse
from fractions import Fraction as Q
from pathlib import Path
from math import isqrt
import numpy as np

D=10**34
N=16
J=range(N)
HERE=Path(__file__).resolve().parent

def up(n,d):
    return -(-n//d)

def ss(a):
    return sum(x*x for x in a)

def root_up(x):
    return isqrt(x)+1

def bounds_b(row):
    # Stored h, PT are treated as exact decimal inputs to the nominal problem.
    p=Q(row["PT"])
    t=[(10*Q(row["h"+str(j+1)])*D/Q("0.027153"))**2*p for j in J]
    lo=[isqrt(v.numerator//v.denominator) for v in t]
    hi=[v+1 for v in lo]
    if min(lo)<=0 or ss(hi)>(47*D)**2:
        raise ValueError("Expected positive input and S <= 47.")
    return lo,hi

def direction(vals):
    # Nonnegative ray, returned as an enclosure of the unit direction.
    v=[max(0,int(Q(str(a))*D)) for a in vals]
    if not ss(v): raise ValueError("Zero direction")
    lo=[a*D//root_up(ss(v)) for a in v]
    hi=[up(a*D,isqrt(ss(v))) for a in v]
    return lo,hi

def conv(v,k,n,cyclic):
    # coefficient 0 in k is at index n
    if not cyclic:
        return np.convolve(v,k)
    y=np.convolve(np.concatenate((v[-n:],v,v[:n])),k,mode='valid')
    return y

def cutoff(A):
    # A/D^2 upper bounds the peak. Bound sum_{j>n}(A/(2D^2))^(2j)/(j!)^2 by 1/D.
    h=up(A,D**2)
    if not h: return 0
    n=max(2,h//2)
    while True:
        if 2*D*h**(2*n)<4**n*math.factorial(n)**2 and 2*h*h<=4*(n+1)**2:
            return n-1
        n+=1

def bounds(b,u,m=243):
    """F and grad(log F) for odd-grid envelope. m=0 gives linear convolution
    for the lower bound on the continuous RF objective, without derivative."""
    a=[x*y for x,y in zip(b,u)]
    A=sum(a)
    K=cutoff(A)
    if m and (m<33 or m%2==0): raise ValueError("Use an odd grid >=33")
    c=np.convolve(np.array(a,dtype=object),np.array(a[::-1],dtype=object))
    v=np.zeros(m or 1,dtype=object);v[0]=D
    f=D; p=np.zeros(N,dtype=object);p[0]=D
    ev=0;ef=1;ep=1
    for n in range(1,K+1):
        den=4*D**4*n*n
        v=conv(v,c,15,m)//den
        if not m:
            f+=int(v[15*n])
            continue
        ev=1+up(ev*A*A,den)
        ef+=ev;ep+=1+up(ev,n+1)
        f+=int(v[0])
        p+=v[:N]//(n+1)
    if not m:return f
    P=list(map(int,p))
    q=[sum(a[j]*P[abs(i-j)] for j in J) for i in J]
    # dF/du_i = b_i * sum_j a_j p_(i-j) / 2 with physical a=b*u
    gl=[b[i]*q[i]//(2*D**2*(f+ef)) for i in J]
    gh=[min(b[i],up(b[i]*(q[i]+ep*A),2*D**2*f)) for i in J]
    return f,f+ef,gl,gh

def weights(b,m):
    """Cauchy bound per harmonic sum, with wrap for the odd envelope grid."""
    kernel=np.array([x*x for x in b],dtype=object)
    q=np.zeros(m,dtype=object);q[0]=D
    out=[D]
    for n in range(1,99):
        den=4*n*n*D**2
        z=np.convolve(q,kernel)
        z[:15]+=z[m:]
        q=(z[:m]+den-1)//den
        out.append(int(max(q)))
    return out

def log_low(a,b):
    if a<=b:return 0
    z=D*(a-b)//(a+b)
    t=z;s=0
    for k in range(1,90,2):
        s+=2*t//k
        t=t*z*z//(D*D)
    return s

def initial(b,low,m):
    q=weights(b,m)
    mu=0;f=0;cost=0
    for n,c in enumerate(q):
        cost+=f
        mu=max(mu,2*n*D-up(2*cost*D,low))
        f+=c
    lo=[]
    for j in J:
        d=b.copy();d[j]=0
        U=sum(weights(d,m))+1
        lo.append(log_low(low,U)*D//b[j])
    hi=[min(D,up(x*D,max(mu,1))) for x in b]
    return lo,hi,mu,f+1

def distance2(lo,hi,v,w):
    return sum(max(abs(a-y),abs(c-x))**2 for a,c,x,y in zip(lo,hi,v,w))

def tighten(b,lo,hi,mu,m):
    # Necessary conditions for a global optimum, including both sides of the sphere.
    L=ss(lo);U=ss(hi)
    if L>D**2 or U<D**2:return None
    a=[max(t,isqrt(max(0,D*D-U+h*h))) for t,h in zip(lo,hi)]
    c=[min(h,root_up(max(0,D*D-L+t*t))) for t,h in zip(lo,hi)]
    if any(x>y for x,y in zip(a,c)):return None
    fl,_,gl,_=bounds(b,a,m)
    _,fh,_,gh=bounds(b,c,m)
    lower=max(mu,isqrt(ss(gl)),max(g*D//max(1,h) for g,h in zip(gl,c)))
    upper=min([root_up(ss(gh))]+[up(g*D,t) for t,g in zip(a,gh) if t])
    if lower>upper or upper==0:return None
    a=[max(t,g*D//upper) for t,g in zip(a,gl)]
    c=[min(h,up(g*D,max(lower,1))) for h,g in zip(c,gh)]
    if any(x>y for x,y in zip(a,c)) or ss(a)>D*D or ss(c)<D*D:return None
    return a,c,lower,upper,fh

def exp_upper(f,z):
    # If log(F*/F)<=z, then F* <= F/(1-z) when z<1.
    return up(f*D,D-z) if z<D else 10**100

def gap(f,u):
    if f<=D: return D
    return max(0,D-D*(f-D)**2//(u-D)**2)

def assess(row,direction_values,m=243,steps=28,target=Q(1,1000000)):
    B,b=bounds_b(row)
    v,w=direction(direction_values)
    low=bounds(B,v,0)
    f0=bounds(b,v,m)[0]
    fw=bounds(b,w,m)[1]
    lo,hi,mu,up0=initial(b,f0,m)
    goal=int(target*D)
    for it in range(1,steps+1):
        result=tighten(b,lo,hi,mu,m)
        if result is None: raise ArithmeticError('Inconsistent enclosure')
        l,h,mu,ma,fh=result
        z=up(ma*distance2(l,h,v,w),2*D**2)
        up0=min(up0,fh,exp_upper(fw,z))
        if up0<low:raise ArithmeticError('Upper bound smaller than candidate')
        if gap(low,up0+1)<=goal or (lo==l and hi==h):break
        lo,hi=l,h
    return low,up0+1,it

def dc_interval(f):
    """Enclose y where f/D=(1+3.394125*y)*exp(y); power is proportional to y^2."""
    a=0;b=48*D
    if f<D or f>10**20*D:raise ValueError("Unexpected F")
    for _ in range(68):
        y=(a+b)//2
        L=H=t=T=D
        for k in range(1,181):
            t=t*y//(k*D);T=up(T*y,k*D)
            L+=t; H+=T
        H+=up(T*y*182,181*(182*D-y))
        z=(10**6*D+3394125*y)
        if H*z<=f*10**6*D:a=y
        elif L*z>=f*10**6*D:b=y
        else:break
    return a,b

def within(y,z):
    return 100*y*y>=99*z*z

def pct(y,z):
    return 100*max(0,z*z-y*y)/(z*z)

def analyze(row,m=243,steps=28):
    B,b=bounds_b(row)
    vs=[row["u"+str(i+1)] for i in J]
    f,U,it=assess(row,vs,m,steps)
    v=[x*D//root_up(ss(b)) for x in B]
    w=[up(x*D,isqrt(ss(B))) for x in b]
    raw=bounds(B,v,0)
    rawU=bounds(b,w,m)[1]+1
    a=dc_interval(raw)[0]; c=dc_interval(rawU)[1]
    y=dc_interval(f)[0]; z=dc_interval(U)[1]
    assert a<=c and a<=z and y<=z
    return {**{k:row[k] for k in ["id","shape","mode","level"]},
        'M':m,'passes':it,'candidate_lower_D':f,'global_upper_D':U,
        'raw_lower_D':raw,'raw_upper_D':rawU,'L_candidate_floor':math.log(f/D),
        'L_global_ceiling':math.log(U/D),'raw_loss_min_pct':pct(c,y),
        'raw_loss_max_pct':pct(a,z),'optimized_loss_max_pct':pct(y,z),
        'raw_1pct':'within' if within(a,z) else ('exceeds' if not within(c,y) else 'open'),
        'optimized_1pct':'within' if within(y,z) else 'open'}

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument('--grid',type=int,default=243)
    parser.add_argument('--passes',type=int,default=28)
    parser.add_argument('--out',default='bounds.csv')
    opt=parser.parse_args()
    with (HERE/'inputs.csv').open() as source, (HERE/opt.out).open('w',newline='') as dest:
        for i,row in enumerate(csv.DictReader(source)):
            result=analyze(row,opt.grid,opt.passes)
            if not i:
                w=csv.DictWriter(dest,list(result));w.writeheader()
            w.writerow(result);dest.flush()
            print(row['id'],row['shape'],row['level'],result['raw_1pct'],result['optimized_1pct'],result['optimized_loss_max_pct'],flush=True)
