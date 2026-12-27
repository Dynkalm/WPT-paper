import numpy as np
from scipy.stats import qmc

ALPHA = 10/(1.05*0.02586)
F = 910e6+625e3*np.arange(1,17)
OMEGA = 2*np.pi*F
T=1/625e3

def basis(Q,shift=0):
    t=((np.arange(Q)+shift)/Q)*T
    tau=(t+T/2)%T-T/2
    return tau,np.cos(OMEGA[:,None]*tau)

def exact(s,h,C):
    x=ALPHA*(h*s)@C
    mx=x.max()
    w=np.exp(x-mx); sw=w.sum(); w/=sw
    phi=C@w
    return mx+np.log(sw)-np.log(len(x)),phi,w

def solve(h,P,C):
    s=np.sqrt(P)*h/np.linalg.norm(h)
    for i in range(40):
        L,phi,w=exact(s,h,C)
        g=h*phi
        ns=np.sqrt(P)*g/np.linalg.norm(g)
        if np.linalg.norm(ns-s)<1e-13:
            s=ns; break
        s=ns
    return s,exact(s,h,C),i+1

def approx(s,h,tau):
    a=s*h; A=a.sum(); om=a@OMEGA/A; delta=OMEGA-om
    theta=(om*tau+np.pi)%(2*np.pi)-np.pi
    variance=(a*delta**2).sum()/A
    x=ALPHA*A-ALPHA*A/2*(theta**2+variance*tau**2)
    w=np.exp(x-x.max());w/=w.sum()
    U=w@theta**2; V=w@(theta*tau); Z=w@tau**2
    return 1-.5*(U+2*delta*V+delta**2*Z)

print('FIXED MRT GRID CHECK, h=linspace(.1,.5), P=1',flush=True)
h=np.linspace(.1,.5,16);s=h/np.linalg.norm(h)
for Q in [2000,10000,100000,200000,400000,800000]:
    for shift in ([0,.5] if Q in [10000,100000,400000] else [0]):
        tau,C=basis(Q,shift)
        L,phi,w=exact(s,h,C)
        g=ALPHA*h*phi
        ns=(s+.001*g)/np.linalg.norm(s+.001*g)
        print(Q,shift,'logF',L,'phi_range',np.ptp(phi),'G',np.linalg.norm(ns-s)/.001,flush=True)
        del C

print('32 INDEPENDENT LHS CHECK OF APPROXIMATION, P=10,Q=100000',flush=True)
H=.001+.999*qmc.LatinHypercube(d=16,seed=10426).random(32)
tau,C=basis(100000)
errors=[]; rels=[];ratios=[]; masses=[]
for h in H:
    s,(L,phi,w),i=solve(h,10,C)
    pred=approx(s,h,tau)
    a=h*s
    single=np.exp(-OMEGA**2/(2*ALPHA*(a@OMEGA**2)))
    errors.append(np.max(np.abs(phi-pred)))
    rels.append(abs(np.ptp(pred)/np.ptp(phi)-1))
    ratios.append(np.ptp(phi)/np.ptp(single))
    om=a@OMEGA/a.sum()
    masses.append(w[np.abs(tau)<np.pi/om].sum())
print('max absolute error',max(errors),'median/max relative range error %',np.median(rels)*100,max(rels)*100,'single ratios',min(ratios),max(ratios),'central masses',min(masses),max(masses),flush=True)
del C

print('REFINEMENT AT OPTIMIZED ENDPOINT,h=linspace(.1,1),P=10',flush=True)
h=np.linspace(.1,1,16)
for Q in [100000,200000,400000,800000]:
    tau,C=basis(Q)
    s,(L,phi,w),i=solve(h,10,C)
    pred=approx(s,h,tau)
    print(Q,'logF',L,'phi_range',np.ptp(phi),'model_error',np.max(np.abs(phi-pred)),'model_range_error_percent',100*abs(np.ptp(pred)/np.ptp(phi)-1),'cos_mrt',s@h/np.linalg.norm(s)/np.linalg.norm(h),flush=True)
    del C
