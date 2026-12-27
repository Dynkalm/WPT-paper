"""Integer replay of all 1% *moment vs two-tangent* clearances.
The only claims verified are the printed clearances for specified nominal inputs.
The microbenchmark and other score tables use doubles. No interval packages needed.
Run from the folder containing screen.py's outputs. Original archive root optional.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import isqrt, factorial
import csv,sys

Z=10**30
def up(a,b):return -((-a)//b)
def mult(a,b):return up(a*b,Z)
def read(p):
    with p.open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def root100(level_tenths):
    # p_max in watts is 10**((level_tenths-300)/100).
    target=10**(30*100+level_tenths-300)
    l,h=0,Z
    while h-l>1:
        m=(l+h)//2
        if m**100<=target:l=m
        else:h=m
    return l,l+1
def phi(w):
    """Bounds on I0(sqrt(w/Z)) and derivative w.r.t. w/Z."""
    a=b=p=q=r=s=Z
    # After n=96 Bessel tail is <1 unit for arguments up to sqrt(144).
    assert 0<=w<=144*Z
    for k in range(1,97):
        den=4*k*k*Z
        a=a*w//den;b=up(b*w,den)
        p+=a;q+=b
        r+=a//(k+1);s+=up(b,k+1)
    return p,q+1,r//4,up(s+1,4)
def expw(t):
    """Enclose exp(t/Z) in scale Z. Nonnegative t only."""
    assert 0<=t<=64*Z,t
    a=b=p=q=Z
    for k in range(1,301):
        a=a*t//(Z*k);b=up(b*t,Z*k)
        p+=a;q+=b
        if b<=1 and k>65:break
    # For early stop use sum of remaining terms at most 64/(k+1-64).
    return p,q+up(64*b,k+1-64)
def upper_pair(w,r):
    """r is an arbitrary proposed cut of [0,1/2], represented in units of Z."""
    y,x=sorted(w)[-2:]
    f,g,df,dg=phi(x)
    d0=max(0,up(y,4)-x*df//g)
    if not d0:return g+1
    c1=mult(g,expw(mult(d0,r))[1])
    # Outward bounds at the upper-rounded squared gains. Need arguments exactly
    # x/2, y/2; the caller chooses even integers x,y.
    assert not x%2 and not y%2 and 0<=r<=Z//2
    fp,gp,dp,ep=phi(x//2)
    fq,gq,dq,eq=phi(y//2)
    negmid=max(0,up(x*ep,fp)-y*dq//gq)
    c2=mult(mult(gp,gq),expw(mult(negmid,Z//2-r))[1])
    return max(c1,c2)+1
def lower_moment(lo,hi):
    def lag(a):
        d=[sum(y*z for y,z in zip(a,a[j:]))for j in range(16)]
        return d[0],d[0]**2+2*sum(v*v for v in d[1:])
    d,c=lag(lo);D,C=lag(hi)
    # Each b_i^2 is measured in units of 1/Z. Dimension of c is fourth power of that scale.
    arg=c//(D*sum(hi))
    f=v=Z
    for k in range(1,130):
        v=v*arg//(4*k*k*Z);f+=v
        if not v:break
    return Z+(f-Z)*d**2//C
def verify(lo,hi,pred):
    # Floating estimates only nominate a tangent cut and a trial voltage.
    # Every accepted inequality is then checked in integers.
    hi=[a+a%2 for a in hi]
    cut=int((Q(pred['cut']) * Z)//1)
    assert all(0<l<=h for l,h in zip(lo,hi))
    F=lower_moment(lo,hi)
    U=upper_pair(hi,cut)
    # Lower bound on the MRT voltage by testing slightly below the proposal.
    m=Q(pred['moment'])*1600/(10**9*Q('.027153')**2)
    y=isqrt((m.numerator*Z**2)//m.denominator)
    y-=up(y,10**10)
    # z is no larger than y/sqrt(0.99). If the diode load score exceeds U there,
    # the best two-tone voltage is no greater than z.
    z=isqrt(y*y*100//99)
    c=3394125;d=1000000
    low=expw(y)[1]*(Z*d+c*y)
    high=expw(z)[0]*(Z*d+c*z)
    assert low<=F*Z*d,(pred['key'],'lower',low/(F*Z*d))
    assert high>=U*Z*d,(pred['key'],'upper',high/(U*Z*d))
    return dict(key=pred['key'],F_M_lower_Z=F,F_pair_upper_Z=U,y_lower_Z=y,z_upper_Z=z)
def check(source,root):
    assert 2*17**197*Z<factorial(197)
    assert 2*36**97*Z<factorial(97)**2
    links=read(source/'mrt_recovery/stress_links.csv')
    power={j:root100(j)for j in range(-200,-99)}
    for group in ('stress','fresh','target'):
        rows=read(root/(group+'_predictions.csv'))
        if group=='fresh':
            data={r['shape']+'_'+r['dbm']:r for r in read(source/'mrt_recovery/assessment.csv')if r['group']=='fresh'}
        if group=='target':
            data={r['name']:r for r in read(source/'mrt_framework/study/inputs.csv')if r['group']!='selected'}
        table=[]
        for r in rows:
            if Q(r['moment'])<Q('.99')*Q(r['cap']):continue
            if group=='stress':
                name,lev=r['key'].split('_')
                h=[Q(links[int(name)]['h'+str(k+1)]) for k in range(16)]
                p0,p1=power[int(Q(lev)*10)]
                ratio=[100*(v/max(h)/Q('.027153'))**2 for v in h]
                lo=[int(p0*v)for v in ratio]
                hi=[int(p1*v)+1 for v in ratio]
            else:
                b=[Q(data[r['key']]['b'+str(k+1)]) for k in range(16)]
                lo=[int(v*v*Z) for v in b];hi=[v+1 for v in lo]
            table.append(verify(lo,hi,r))
        if table:
            with (root/(group+'_integer.csv')).open('w',newline='') as f:
                w=csv.DictWriter(f,table[0].keys());w.writeheader();w.writerows(table)
        print(group,'total',len(rows),'verified sparse clearances',len(table))
if __name__=='__main__':
    base=Path(__file__).resolve().parent
    check(Path(sys.argv[1])if len(sys.argv)>1 else base.parents[1],base)
