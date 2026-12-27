"""Exact RF falsification test for the full dense pair restart, version 1.
Python 3.10+ and NumPy. Run with assertions enabled. See CHECKER.md.
Input JSON: {"b2": [16 exact squared gains], "challenger": [16 integer weights]}.
Gains are integers, rational strings or exact decimal strings, never binary floats.
"""
import sys, json
from fractions import Fraction as Q
from math import isqrt, factorial
from pathlib import Path
import numpy as np

D=10**44
R=10**10
J=range(16)
rad=D//10**14
local_error=D//10**29

def inner(a,b):return sum(x*y for x,y in zip(a,b))
def unit(v):
    z=isqrt(D*D*inner(v,v))+1
    u=[D*D*x//z for x in v]
    assert D*D-20*D<=inner(u,u)<=D*D and min(u)>=0
    return u

def degree(b):
    # Taylor cutoff through degree 2n. All terms of degree below 197 are balanced.
    s=(isqrt(inner(b,b))+D-1)//D
    assert 1<=s<=12
    n=1
    while 2*n<=s or 10**38 * 2*n * s**(2*n+1) >= factorial(2*n-1)*(2*n-s):
        n+=1
    assert n<=46 and 2*n<197
    return n

def jet(b,u,n):
    """Real nonnegative correlation powers. Keep the central lags needed downstream."""
    a=np.array([b[i]*u[i]//D for i in J],dtype=object)
    c=np.convolve(a,a[::-1])
    v=np.array([D],dtype=object)
    f=D
    p=np.zeros(16,object);p[0]=D
    q=np.zeros(31,object);q[0]=D//2
    # v stores the nonnegative lags. At step k we need at most 15*(n-k).
    for k in range(1,n+1):
        t=min(k,n-k)*15
        z=np.concatenate((v[:0:-1],v))
        zz=np.convolve(z,c)[len(v)+14:len(v)+15+t]
        v=zz//(4*k*k*D*D)
        f+=v[0]
        if k<n:p+=v[:16]//(k+1)
        if k<n-1:q[:min(31,len(v))]+=v[:31]//((k+1)*(k+2))
    qq=np.concatenate((q[:0:-1],q))
    alpha=np.convolve(c,qq)[45:61]
    beta=np.convolve(np.convolve(a,a),qq)[30:61]
    g=[int(b[i]*sum(a[j]*p[abs(i-j)] for j in J)//(2*D**2)) for i in J]
    h=[[int(b[i]*b[j]*(4*D**2*p[abs(i-j)]+alpha[abs(i-j)]+beta[i+j])//(8*D**4)) for j in J] for i in J]
    return int(f),g,h

def independent(b,u,n):
    """Direct differentiation of the squared norm of the one-sided polynomial."""
    a=np.array([b[i]*u[i]//D for i in J],object)
    x=np.array([D],object)
    z=None
    f=D*D
    g=[0]*16
    h=[0]*16
    w=[0]*31
    for k in range(1,n+1):
        y=np.convolve(x,a)//(2*k*D)
        f+=int(y@y)
        for i in J:
            g[i]+=int(y[i:i+len(x)]@x)
            if i<len(x):h[i]+=int(x[i:]@x[:len(x)-i])
        if z is not None:
            for i in range(31):w[i]+=int(y[i:i+len(z)]@z)
        z,x=x,y
    G=[b[i]*g[i]//D**2 for i in J]
    H=[[b[i]*b[j]*(h[abs(i-j)]+w[i+j])//(2*D**3) for j in J] for i in J]
    return f//D,G,H

def compare(b,u,n,jet_result):
    f,g,h=jet_result
    ff,gg,hh=independent(b,u,n)
    assert abs(f-ff)<10**11
    assert all(abs(g[i]-gg[i])<10**11 for i in J)
    assert all(abs(h[i][j]-hh[i][j])<10**11 for i in J for j in J)

def upper_norm(Y):
    # A numerical guess is checked by Sylvester's criterion with exact pivots.
    r=int(np.linalg.norm(np.asarray(Y,dtype=float),ord=2))+5
    A=[[r*r*int(i==j)-inner(Y[i],Y[j]) for j in J] for i in J]
    old=1
    for k in J:
        p=A[k][k]
        assert p>0
        for i in range(k+1,16):
            for j in range(i,16):
                z,rem=divmod(A[i][j]*p-A[i][k]*A[k][j],old)
                assert rem==0
                A[i][j]=A[j][i]=z
        old=p
    return r+16

def lip(u,f,g,h):
    # floor to R units after forming the exact projectors.
    U=inner(u,u);S=inner(g,g);m=isqrt(S)
    assert f>=D and 20*m>f
    hp=[[U*row[i]-u[i]*inner(row,u) for i in J] for row in h]
    w=[inner(col,g) for col in zip(*hp)]
    Y=[[(R*(S*hp[i][j]-g[i]*w[j]))//(m*S*U) for j in J] for i in J]
    return upper_norm(Y)+5000

def trace(b,n,u,tag,verbose):
    err=1000
    peak=0
    biggest=0
    for k in range(20001):
        f,g,h=jet(b,u,n)
        if k==0:compare(b,u,n,(f,g,h))
        L=lip(u,f,g,h)
        v=unit(g)
        move=isqrt(sum((x-y)**2 for x,y in zip(u,v)))+1
        if verbose and k%100==0:print(tag,k,'L',L/R,'move',move/D,flush=True,file=sys.stderr)
        assert err<rad,(tag,k,err,'error escaped')
        biggest=max(biggest,L)
        peak=max(peak,err)
        if L<R and (rad-move-local_error)*R>L*rad:
            compare(b,u,n,(f,g,h))
            return dict(steps=k,L_R=L,peakL_R=biggest,displacement_D=move,
                        peakError_D=peak,F_D=f,upperF_D=f+(f+10**12-1)//10**12,u_D=u)
        err=(L*err+R-1)//R+local_error
        u=v
    raise ArithmeticError('iteration budget exceeded')

def bracket(f):
    # Integer brackets for F/D=(1+3.394125 y) exp(y).
    assert D<=f<200000*D
    a=0;c=16*D
    for _ in range(106):
        i=(a+c)//2
        lower=upper=l=h=D
        for k in range(1,126):
            den=k*D
            l=l*i//den;h=(h*i+den-1)//den
            lower+=l;upper+=h
        # y<=16, so terms following k=125 have sum below the k=125 term.
        upper+=h
        z=10**6*D+3394125*i
        if upper*z<=f*D*10**6:a=i
        elif lower*z>=f*D*10**6:c=i
        else:break
    return a,c

def check(b2,challenger,verbose=False):
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    assert len(b2)==len(challenger)==16
    assert all(isinstance(x,(str,int,Q)) for x in b2)
    squares=[Q(x) for x in b2]
    assert min(squares)>0 and sum(squares)<=144 and max(squares)>=1
    ii=sorted(J,key=lambda i:-squares[i])
    assert squares[ii[0]]>squares[ii[1]]>squares[ii[2]],'nonunique leading indices'
    assert all(type(x)==int and x>=0 for x in challenger) and any(challenger)
    b=[isqrt(x.numerator*D*D//x.denominator) for x in squares]
    assert min(b)>0
    n=degree(b)
    pair=unit([D//1000+isqrt(D*D//2)*int(i in ii[:2]) for i in J])
    M=trace(b,n,unit(b),'MRT',verbose)
    P=trace(b,n,pair,'dense',verbose)
    # Single-tone scores and feasible challenger require no trajectory argument.
    us=[D*int(i==ii[0]) for i in J]
    v=unit([D*x for x in challenger])
    f,_,_=jet(b,us,n)
    compare(b,us,n,jet(b,us,n))
    U=f+D//10**25
    candidate=independent(b,v,n)[0]
    compare(b,v,n,jet(b,v,n))
    L=candidate-D//10**25
    top=max(M['upperF_D'],P['upperF_D'],U)
    assert top<L,('gap not resolved',top,L)
    y=bracket(top)[1];z=bracket(L)[0]
    assert y<z
    return dict(scale_D=D,scale_R=R,pair=ii[:2],degree=2*n,MRT=M,dense=P,
                tone_upper_D=U,policy_upper_D=top,challenger_lower_D=L,
                policy_y_upper_D=y,challenger_y_lower_D=z,
                loss_percent_floor_e8=10**10*(z*z-y*y)//(z*z))

if __name__=='__main__':
    args=json.loads(Path(sys.argv[1]).read_text(encoding='utf-8-sig'))
    print(json.dumps(check(args['b2'],args['challenger'],'-v' in sys.argv),indent=2))
