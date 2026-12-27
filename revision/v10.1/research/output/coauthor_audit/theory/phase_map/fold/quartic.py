"""Exact rational isolation of all three J4 thresholds on the 16-tone example.

Run python -B quartic.py in this folder with assertions enabled.
CSV displays are floating approximations. Bounds in intervals.json use rational
endpoints and include the conversion to linear RF ceiling power in watts.
"""
from fractions import Fraction as F
from pathlib import Path
from math import log10,sqrt
import csv,json

RHO=F(3,4)
TAIL=F(2,25)
V=F(27153,10**6)
N2=1+2*RHO+13*TAIL**2
L=16*(1-RHO)
CL=4*RHO-2
assert 0<RHO<1 and 16*TAIL**2<=RHO and CL>0

def shape(y,r=RHO):
    """Return z, q, maximum quartic factor G and its first two z derivatives."""
    M=y*y*(3+2*y)
    D=1+y+M
    N=(1-y*y)*(1+3*y+y*y)
    U=y*(6+y*(9+4*y))
    W=2-y*(6+y*(24+y*(22+y*(12+y*(6+2*y)))))
    z=M/(M+r*(1+y))
    E=1-(1-r)*z
    q=M/D
    R=(1-q)*(1-q)*y*y*(1+(1+y)*(2+y))
    H=1+2*R
    p=2*N/D
    pp=2*W/U
    g=E*E*H
    gp=-2*(1-r)*E*H+r*p
    gpp=2*(1-r)**2*H-2*r*(1-r)*p/E+(r/E)**2*pp
    return z,q,g,gp,gpp

def isolate(sign,lo,hi,its=95):
    assert sign(lo)>0 and sign(hi)<0
    for _ in range(its):
        m=(lo+hi)/2
        if sign(m)>0:lo=m
        else:hi=m
    return lo,hi
def kres(y):
    z,_,g,gp,_=shape(y)
    return z*gp-g+1

def brackets():
    # G'' and zG'−G+1 each have just one positive zero.
    l,h=isolate(lambda y:shape(y)[4],F(1,1000),F(1))
    a,b=isolate(kres,F(1,1000),F(1))
    assert h<a
    z,_,_,p,r=shape(l)
    z2=shape(h)[0]
    # Tangent upper bound for the concave G' over its maximum bracket.
    yield 'birth',(l,h),(z,z2),(p,p+r*(z2-z))
    # G' decreases over the tie bracket.
    yield 'exchange',(a,b),(shape(a)[0],shape(b)[0]),(shape(b)[3],shape(a)[3])
    yield 'instability',(F(0),F(0)),(F(0),F(0)),(CL,CL)

def phys(C):
    x=sqrt(float(L/C))
    return dict(x=x,S=sqrt(float(N2))*x,p_dBm=10*log10(10*float(V)**2*x*x),
                maximum_peak_V=sqrt(float(N2))*x*float(V))

def series(y,kind):
    z,q,g,gp,gpp=shape(y)
    v=float(y)
    s=float(z)
    p2=(1-s)*v*v/float(RHO)
    return dict(branch=kind,y=v,z=s,q=float(q),u1_sq=1-s,u7_sq=s-p2,u13_sq=p2,
                G=float(g),C=float(gp),Gzz=float(gpp),score_margin=float(g-1-z*gp),**phys(gp))

def write(name,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)

def critical_ratios():
    # H(q) recovered by setting rho to one in the polynomial shape factor.
    def onset(y):
        _,q,H,h,d=shape(y,F(1))
        return 2*H*d-h*h
    def exchange(y):
        _,q,H,h,d=shape(y,F(1))
        return 4*H-(2*H-q*h)**2
    def P(y):return 1+3*y+y*y
    def D(y):return 1+y+3*y*y+2*y**3
    def Z(y):return 1+2*y+10*y**2+17*y**3+27*y**4+31*y**5+15*y**6+2*y**7
    prev=F(0);proof={}
    for tag,func in [('birth',onset),('exchange',exchange)]:
        l,h=isolate(func,F(1,1000),F(1))
        dlo=(1-h*h)*P(l)*D(l)/Z(h)
        dhi=(1-l*l)*P(h)*D(h)/Z(l)
        lo=1/(1+dhi);hi=1/(1+dlo)
        assert prev<lo<hi<F(1,2) and hi-lo<F(1,10**24)
        prev=hi
        proof[tag]=dict(y=[str(l),str(h)],rho=[str(lo),str(hi)])
        print('minimum rho (strict)',tag,float(lo))
    Path('ratios.json').write_text(json.dumps(proof,indent=2)+'\n')

def phase_map():
    """Display points for plotting channel dependence, rounded only."""
    rows=[]
    for idx in range(450,1000):
        rho=idx/1000
        def values(y):
            return shape(y,rho)
        def crossing(kind):
            lo=.001;hi=1.
            for _ in range(49):
                y=(lo+hi)/2
                z,q,g,p,d=values(y)
                if (d if kind=='birth' else z*p-g+1)>0:lo=y
                else:hi=y
            return values((lo+hi)/2)
        a=crossing('birth');b=crossing('exchange')
        row=dict(rho=rho,amplitude_ratio=sqrt(rho))
        for tag,slope,z in [('birth',a[3],a[0]),('exchange',b[3],b[0]),('instability',4*rho-2,0)]:
            x=sqrt(16*(1-rho)/slope) if slope>0 else 0
            row[tag+'_x']=x if x else ''
            row[tag+'_dBm']=10*log10(10*float(V)**2*x*x) if x else ''
            row[tag+'_z']=z if x else ''
        rows.append(row)
    write('quartic_map',rows)

def main():
    if not __debug__:raise RuntimeError('Assertions required')
    critical_ratios()
    phase_map()
    proof={};events=[];roots=[];prev=None
    for label,yy,zz,cc in brackets():
        c0,c1=cc
        assert 0<c0<=c1 and c1-c0<F(1,10**24)
        if prev:assert prev>c1
        prev=c0
        xx=(L/c1,L/c0)
        obj=dict(y=yy,z=zz,C=cc,x2=xx,S2=[a*N2 for a in xx],
                 ceiling_W=[a*V*V/100 for a in xx])
        proof[label]={k:[str(v) for v in pair]for k,pair in obj.items()}
        y=sum(yy)/2;z=sum(zz)/2;C=sum(cc)/2;roots.append(y)
        event=dict(event=label,y=float(y),z=float(z),C=float(C),**phys(C))
        events.append(event)
        print(event)
    Path('intervals.json').write_text(json.dumps(proof,indent=2)+'\n')
    write('events',events)
    # Parametric branches. Each point gives a stationary waveform and drive.
    # score_margin = 64 (J4−J4_leader) / x^4.
    y0,y1=map(float,roots[:2]);cut=1/(10*float(V)**2)
    rows=[]
    for y in sorted(set([k/2000 for k in range(1,2001)]+[y0,y1])):
        c=shape(y)[3]
        if c<=0 or float(L)/c>cut:continue
        if y<y0:tag='saddle'
        elif y==y0:tag='birth'
        elif y<y1:tag='inferior maximum'
        elif y==y1:tag='exchange'
        else:tag='global maximum'
        rows.append(series(y,tag))
    write('branches',rows)
if __name__=='__main__':main()
