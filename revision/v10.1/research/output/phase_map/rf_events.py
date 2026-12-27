"""Computer-assisted existence of a fold and exchange in the true continuous RF model.
All tests use integers. NumPy supplies only a proposal for the inverse matrix."""
import json, itertools, math
from math import factorial as fac, comb
import numpy as np
from fractions import Fraction as Q
from pathlib import Path
D=10**50
class I:
    def __init__(self,l,h=None):
        self.l=int(l);self.h=int(l if h is None else h)
        assert self.l<=self.h
    def __neg__(s):return I(-s.h,-s.l)
    def __add__(s,y):
        y=num(y);return I(s.l+y.l,s.h+y.h)
    __radd__=__add__
    def __sub__(s,y):return s+-num(y)
    def __rsub__(s,y):return -s+y
    def __mul__(s,y):
        y=num(y);v=[a*b for a in [s.l,s.h] for b in [y.l,y.h]]
        return I(min(v)//D,-((-max(v))//D))
    __rmul__=__mul__
    def __truediv__(s,d):
        if isinstance(d,int):
            assert d>0
            return I(s.l//d,-((-s.h)//d))
        assert d.l>0
        return s*I(D*D//d.h,-((-D*D)//d.l))
    def __pow__(s,k):
        assert k>=0
        if k==0:return num(1)
        y=s**(k//2)
        return y*y if k%2==0 else y*y*s
    def __float__(s):return (s.l+s.h)/(2*D)
    def mag(s):return max(abs(s.l),abs(s.h))
    def ext(s,d):return I(s.l-d,s.h+d)
    def pair(s):return [s.l,s.h]
def num(x):
    if isinstance(x,I):return x
    a=Q(x)*D
    return I(math.floor(a),math.ceil(a))
def trig(a,d):
    # sin, cos for a in (0,1)
    assert 0<a.l<=a.h<D
    return sum((-1)**j*(a**(2*j+d))/fac(2*j+d) for j in range(23)).ext(1)
def bessel(v):
    assert 0<v.l<=v.h<2*D
    y=v/2;out=[]
    for i in range(37):
        t=y**i/fac(i);s=t
        for k in range(1,27):
            t=t*y*y/(k*(k+i));s=s+t
        out.append(s.ext(1))
    assert 2*D<fac(27)**2
    return out
# Sparse Taylor jets in (alpha, beta, drive), represented by sorted variable indices.
keys=[k for i in range(5) for k in itertools.combinations_with_replacement(range(3),i)]
def add(*s):return {k:sum((r.get(k,0) for r in s),num(0)) for k in set().union(*s)}
def scale(s,c):return {k:v*c for k,v in s.items()}
def mul(a,b):
    out={}
    for i,u in a.items():
        for j,v in b.items():
            if len(i)+len(j)>4:continue
            m=tuple(sorted(i+j));out[m]=out.get(m,0)+u*v
    return out
def parts(z,i):
    c=trig(z,0);s=trig(z,1)
    return [{(i,)*j:a/fac(j) for j,a in enumerate(t)} for t in [[c,-s,-c,s,c],[s,c,-s,-c,s]]]
def jets(X):
    z=dict(X);del z[()]
    p=[{():num(1)},z,mul(z,z)];p.append(mul(p[-1],z));p.append(mul(p[-1],z))
    B=bessel(X[()])
    def fun(i):
        return add(*(scale(p[k],sum(comb(k,l)*B[abs(i+k-2*l)] for l in range(k+1))/(2**k*fac(k))) for k in range(5)))
    return fun
def evaluate(p):
    a,b,x=p;ca,sa=parts(a,0);cb,sb=parts(b,1)
    t=math.isqrt(3*D*D//4);r=I(t,t+1)
    X={():x,(2,):num(1)}
    A=jets(mul(ca,X));B=jets(scale(mul(mul(sa,cb),X),r));C=jets(scale(mul(mul(sa,sb),X),r))
    # Balanced carrier/slope average, coefficients (k,-2k,k).
    S=add(*(scale(mul(mul(A(k),B(2*k)),C(k)),2 if k else 1)for k in range(17)))
    # Terms absent here have original degree >=68. Bound derivatives through order 4.
    assert 4*68**4*4**68*10**35<fac(68)
    def deriv(*k):
        h=tuple(sorted(k))
        return (S[h]*math.prod(fac(h.count(i))for i in range(3))).ext(D//10**35)
    return deriv,bessel(x)
def system(f,B,kind):
    a=f(0,0);b=f(0,1);c=f(1,1);det=a*c-b*b
    v=[f(0),f(1)];J=[[f(i,j)for j in range(3)]for i in range(2)]
    if kind=='birth':
        v.append(det);J.append([f(0,0,j)*c+f(1,1,j)*a-2*b*f(0,1,j) for j in range(3)])
    else:
        v.append(f()-B[0]);J.append([f(0),f(1),f(2)-B[1]])
    return v,J
def inner(x,y):return sum(a*b for a,b in zip(x,y))
def inv(J):
    t=np.linalg.inv(np.array(J,dtype=float))
    return [[num(str(y))for y in row]for row in t]
def certify(kind,guess):
    p=[num(s)for s in guess]
    for _ in range(3):
        f,B=evaluate(p);v,J=system(f,B,kind)
        p=[I((s.l+s.h)//2)for s in (x-inner(r,v) for x,r in zip(p,inv(J)))]
    f,B=evaluate(p);v,J=system(f,B,kind);A=inv(J)
    rad=D//10**15
    assert 0<p[0].l-rad<p[0].h+rad<D and 0<p[1].l-rad<p[1].h+rad<D and 15*D//10<p[2].l-rad<p[2].h+rad<17*D//10
    # |derivatives through 4| <= exp(3)*(3^4 + 6*3^3 + 7*3^2 + 3) < 7000
    g=lambda *k:f(*k).ext(3*7000*rad)
    W=[b.ext(3*7000*rad)for b in B]
    _,box=system(g,W,kind)
    motion=max(inner(row,v).mag() for row in A)
    lip=max(sum((int(i==j)-inner(row,col)).mag()for j,col in enumerate(zip(*box)))for i,row in enumerate(A))
    assert lip<D and D*motion+rad*lip<D*rad
    a,b,x=[z.ext(rad)for z in p]
    Fbb=g(1,1);assert Fbb.h<0
    k=g(0,1)/(-Fbb)
    trans=g(0,2)+k*g(1,2)
    third=g(0,0,0)+3*k*g(0,0,1)+3*k*k*g(0,1,1)+k**3*g(1,1,1)
    diag=g(0,0)*Fbb-g(0,1)**2
    Z=trig(a,1)**2
    item=dict(root=[t.pair() for t in (a,b,x)],z=Z.pair(),displacement=motion,lipschitz=lip,
      Fbb=Fbb.pair(),trans=trans.pair(),third=third.pair(),diff=(g()-W[0]).pair(),cross_deriv=(g(2)-W[1]).pair())
    print(kind, 'x',float(x),'off',float(Z),'Fbb',float(Fbb),'trans',float(trans),'third',float(third),'q',lip/D,'motion',motion/D)
    if kind=='birth':
        assert trans.l>0 and third.h<0 and g().h<W[0].l
    else:
        from exchange_bound import X,H,L
        assert x.h<num(X).l
        for z,t in [(a,H),(b,L)]:
            half=z/2
            assert (trig(half,1)/trig(half,0)-num(t)).mag()<D//10**11
        # Every point in the missing patch has angular distance <2.1e-6 per coordinate.
        # Hessian entries vary by <= 1200*4.2e-6 < .0051 on this rectangle.
        assert diag.l>0 and g(2).l>W[1].h
        assert max(g(0,0).h,Fbb.h)+g(0,1).mag()+2*(51*D//10000)<0
    return item
def escape():
    a=num('1.5');b=num('1.9')
    def f(x):
        h=bessel(x)
        return 8*h[1]-3*x*h[0]
    assert f(a).l>0 and f(b).h<0
    for i in range(58):
        x=(a+b)/2
        if f(x).l>0:a=x
        elif f(x).h<0:b=x
        else:break
    print('local',float(a),float(b))
    return [a.l,b.h]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions')
    r=dict(scale=D)
    r['birth']=certify('birth',['.277938733547','.63564040564','1.588003545005'])
    r['exchange']=certify('exchange',['.369216366615','.642045861333','1.602570825053'])
    r['escape']=escape()
    Path('rf_events.json').write_text(json.dumps(r,indent=2))
