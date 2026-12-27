"""Numerical assessment, anonymous frequency offsets 0 through 15."""
from pathlib import Path
import sys,math,csv,time,ctypes as ct, itertools,os
import numpy as np
HERE=Path(__file__).resolve().parent
V=.027153
J=np.arange(16)
I=np.eye(16)
centers={'A12':-13.75,'W23':-17.25,'W22':-19.25,'A03':-16.75,'W16':-18.5,'W17':-15.25,'W36':-14.8793,'W13':-15.}
def read(name):
    with (HERE/name).open() as f:return list(csv.DictReader(f))
def write(name,items):
    with (HERE/name).open('w',newline='') as f:
        w=csv.DictWriter(f,list(items[0]));w.writeheader();w.writerows(items)
def vector(r,p):return np.array([float(r[p+str(i+1)]) for i in J])
def fields(v,p='u'):return {p+str(i+1):float(v[i]) for i in J}
def unit(v):return v/np.linalg.norm(v)
def level(h,l):return h/np.max(h)*10*10**((l-30)/20)/V
def dc(L):
    y=L/2
    for _ in range(10):y-=(y+math.log1p(3.394125*y)-L)/(1+3.394125/(1+3.394125*y))
    return (y*V)**2*1e9/1600
def loss(lo,hi):return 100*(1-lo/hi)
def pair(b):
    i,j=np.argsort(-b,kind='stable')[:2]
    return unit(I[i]+I[j])
def mask_of(v):
    d=math.gcd(*(1457+np.flatnonzero(v>0)).tolist())
    return int(sum(1<<int(j) for j in J if (1457+j)%d==0))
def solve(b,v,cap=12000,tol=2e-11,grid=128,mask=None):
    if grid not in (64,128,256):raise ValueError
    u=np.array(v,dtype=float,copy=True);r=np.empty(5);b=np.ascontiguousarray(b,dtype=float)
    assert u.shape==b.shape==(16,) and u.min()>=0 and u.max()>0
    if mask is None:mask=mask_of(u)
    core(b,u,r,cap,tol,grid,mask)
    return u,r
def diagnostics(b,u,rf=False):
    if rf:
        # A shifted direct RF grid for an independent check of sparse and dense endpoints.
        t=(np.arange(400000)+.5)*(2*np.pi/400000)
        A=b[:,None]*np.cos((1457+J[:,None])*t)
        ex=np.exp(u@A)
        F=np.mean(ex);g=A@ex/ex.sum();H=(A*ex)@A.T/ex.sum()
    else:
        # Exact derivatives of the 2048-sample envelope average to double precision.
        C=np.exp(2j*np.pi*np.outer(J,np.arange(2048))/2048)*b[:,None]
        z=u@C;d=abs(z)**2/4
        a=np.ones_like(d);s=a.copy();p=a.copy();q=a/2
        for k in range(1,120):
            a*=d/(k*k);s+=a;p+=a/(k+1);q+=a/((k+1)*(k+2))
            if (a/s).max()<1e-18:break
        F=s.mean();E=(C*z.conj()).real
        g=E@p/(2*s.sum())
        H=((C*p)@C.conj().T).real/(2*s.sum())+(E*q)@E.T/(4*s.sum())
    mu=g@u;T=np.linalg.qr(u[:,None],mode='complete')[0][:,1:]
    vals=np.linalg.eigvalsh(T.T@H@T)
    return dict(L=math.log(F),dc_nW=dc(math.log(F)),resid=np.linalg.norm(g-mu*u)/mu,
                mu=mu,curv=vals[-1]-mu,rho=vals[-1]/mu,peak_V=b@u*V,
                actual_dbm=10*math.log10(10*V*V*((u*b)@(u*b))),
                active=int(sum(u>1e-6*u.max())),cosMRT=u@unit(b))
def focus(b):
    return '.'.join(map(str,np.flatnonzero(b*b>=.001)))
def load_core():
    global core,allocate
    library=ct.CDLL(str(HERE/('engine.dll' if os.name=='nt' else 'engine.so')))
    allocate=library.allocate;core=library.solve
    core.restype=None
    ptr=np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags='C_CONTIGUOUS')
    allocate.argtypes=[ptr,ptr];allocate.restype=ct.c_double
    core.argtypes=[ptr,ptr,ptr,ct.c_int,ct.c_double,ct.c_int,ct.c_int]
load_core()
shapes={r['shape']:vector(r,'raw') for r in read('shapes.csv')}

def two(b):
    w=np.zeros(16)
    sec=allocate(np.ascontiguousarray(b,dtype=float),w)
    return w,sec
def recovery(b):
    # One distributed solve. A single best-pair allocation followed by eight updates.
    u,r=solve(b,b)
    e=I[np.argmax(b)]
    w,t=two(b)
    z=pair(b) if np.count_nonzero(w)==1 else w
    a,short=solve(b,z,8)
    return u,e,w,a,r,short,t
