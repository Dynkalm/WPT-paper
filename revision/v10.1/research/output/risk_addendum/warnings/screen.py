"""DC-shortfall warning against final sparse waveforms. Diagnostic only.
Python 3.11+, NumPy. The comparisons below use floating point, not interval proofs.
Only the ordered nonnegative 16-tone drive b is used to form a prediction.
"""
import numpy as np
from math import lgamma
from pathlib import Path
import csv, sys
V=.027153
N=16
def dc(F):
    L=np.log(F)
    y=L/2
    for _ in range(10):
        y-= (y+np.log1p(3.394125*y)-L)/(1+3.394125/(1+3.394125*y))
    return ((V*y)**2)*(1e9/1600)
def i0(sq):
    """I0(sqrt(sq)) and its logarithmic derivative in sq."""
    r=sq*.25; a=np.ones_like(sq); f=a.copy(); h=a.copy()
    for k in range(1,100):
        a*=r/(k*k)
        f+=a
        h+=a/(k+1)
        if np.all(a<1.e-17*f):break
    return f,.25*h/f
def channel(b):
    # b rows. No ascent, normalized channel amplitudes in frequency order.
    top=np.sort(b,axis=1)[:,-2:]**2
    a=b*b/np.linalg.norm(b,axis=1)[:,None]
    A=(a*a).sum(1)
    C=A*A+2*sum(((a[:,:-d]*a[:,d:]).sum(1))**2 for d in range(1,N))
    lower2=1+(A*A/C)*(i0(C/A)[0]-1)
    lower1=i0(A)[0]
    x,y=top[:,1],top[:,0]
    def pair(s):
        f,g=i0(x*(1.-s)); k,q=i0(y*s)
        return f*k,y*q-x*g
    F1,der0=pair(0.)
    # Explicit no-iteration bound using two tangents at 0 and 1/2.
    Fmid,dermid=pair(.5)
    z=np.log(Fmid/F1)-.5*dermid
    shat=np.divide(z,der0-dermid,out=np.zeros_like(der0),where=(der0>0))
    shat=np.clip(shat,0.,.5)
    cap=F1*np.exp(der0*shat)
    # Log concavity supports a global upper bound at any split, no maximization needed.
    # Use boundary derivative when it suffices, 18 bisections otherwise.
    left=np.zeros_like(x)
    right=np.where(der0>0,.5,0.)
    for _ in range(18):
        s=(left+right)/2
        _,der=pair(s)
        left=np.where(der>0,s,left);right=np.where(der<=0,s,right)
    s=(left+right)/2
    f,der=pair(s)
    f2=f*np.exp(np.maximum(der*(left-s),der*(right-s)))
    # On this harmonic set the first unbalanced term is degree >=197.
    radius=np.sqrt(x+y)
    tail=np.exp(radius+197*np.log(radius)-lgamma(198))
    return dict(cut=shat,cap=dc(cap+tail),energy=dc(lower1),moment=dc(lower2),tone=dc(F1),sparse=dc(f2+tail),split=s,tail=tail)
def prefixes(b,steps=8,nodes=256):
    """MRT trajectory using numerical balanced envelope quadrature, closed positive orthant."""
    angle=(2*np.pi/nodes)*np.arange(nodes//2+1)[:,None]*np.arange(N)[None,:]
    C,S=np.cos(angle),np.sin(angle)
    w=np.full(nodes//2+1,2/nodes);w[[0,-1]]/=2
    u=b/np.linalg.norm(b,axis=1)[:,None]
    out={}
    for k in range(steps+1):
        a=b*u
        x,y=a@C.T,a@S.T
        f,df=i0(x*x+y*y)
        g=2*b*((w*x*f*df)@C+(w*y*f*df)@S)
        out['P'+str(k)]=dc(f@w)
        u=g/np.linalg.norm(g,axis=1)[:,None]
    # Purely empirical forecast. The three consecutive DC increments are not a global bound.
    d7=out['P7']-out['P6'];d8=out['P8']-out['P7']
    q=np.divide(d8,d7,out=np.zeros_like(d8),where=d7>1.e-14*out['P8'])
    q=np.clip(q,0.,1.)
    out['predict']=out['P8']+d8*q/np.maximum(1.e-14,1.-q)
    return out
def screen(b):
    return {**channel(b),**prefixes(b)}
def read(p):
    with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def write(p,rows):
    with p.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,rows[0].keys());w.writeheader();w.writerows(rows)
def save(root,group,names,b):
    fields={}
    for i in range(0,len(b),256):
        vals=screen(b[i:i+256])
        for key,v in vals.items():fields.setdefault(key,[]).extend(v)
    assert all(len(v)==len(b) for v in fields.values())
    rows=[dict(key=n,**{k:v[i] for k,v in fields.items()}) for i,n in enumerate(names)]
    write(root/(group+'_predictions.csv'),rows)
def vector(r,pre):
    return np.array([float(r[pre+str(i+1)])for i in range(N)])
def main(source,root):
    links=read(source/'mrt_recovery/stress_links.csv')
    assert len(links)==96
    names=[];b=[]
    for r in links:
        h=vector(r,'h')
        for l in range(-200,-99):
            names.append(r['link']+'_'+f'{l/10:.1f}')
            b.append(h/h.max()*10*(10**((l/10-30)/20))/V)
    save(root,'stress',names,np.array(b))
    t=read(source/'mrt_framework/study/inputs.csv')
    names=[r['name'] for r in t if r['group']!='selected']
    b=np.array([vector(r,'b')for r in t if r['group']!='selected'])
    save(root,'target',names,b)
    t=read(source/'mrt_recovery/assessment.csv')
    names=[r['shape']+'_'+r['dbm']for r in t if r['group']=='fresh']
    b=np.array([vector(r,'b')for r in t if r['group']=='fresh'])
    save(root,'fresh',names,b)
if __name__=='__main__':
    base=Path(__file__).resolve().parent
    main(Path(sys.argv[1])if len(sys.argv)>1 else base.parents[1],base)
