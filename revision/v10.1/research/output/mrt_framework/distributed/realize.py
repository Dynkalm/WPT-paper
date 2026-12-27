"""Prove the power response admits 8 (A) or 9 (B) causal taps on a 100 ns delay grid."""
from fractions import Fraction as Q
from math import isqrt
import numpy as np,csv
S=10**24
def cos_bounds(k):
    # Input k denotes multiples of pi/16. Apply 2*cos(t)^2 = 1+cos(2t).
    k=k%32
    if k>16:return cos_bounds(32-k)
    if k>8:
        a,b=cos_bounds(16-k);return -b,-a
    if k==0:return S,S
    if k==8:return 0,0
    a,b=cos_bounds(2*k)
    return isqrt((S+a)*S//2),isqrt((S+b)*S//2)+1
def verify(r,den,label):
    p=[Q(i*i,den*den)for i in r]
    d=8 if sum((-1)**j*v for j,v in enumerate(p)) else 7
    # Evaluate the real trigonometric interpolant at the 32-point grid.
    sample=min(sum(v*(S+2*sum(cos_bounds((k-2*j)*m)[0] for m in range(1,8))+
                         cos_bounds((k-2*j)*8)[0]) for j,v in enumerate(p))/(16*S)
               for k in range(32))
    # All Fourier coefficients have modulus <= mean(p)<1. Thus sup |P''|<=344.
    # Sharpen via Parseval to allow a simple uniform lower bound.
    mean=sum(p)/16
    var=sum((v-mean)**2 for v in p)/16
    assert var*2*sum(j**4 for j in range(1,9))<60**2
    lower=sample-60*Q(22,7)**2/(8*16**2)
    assert lower>Q(8,100)
    print(label,'degree',d,'sample lower',float(sample),'continuum lower',float(lower))
    # Floating illustration of one spectral factor, checked at every input tone.
    c=np.fft.ifft(np.array(p,float))
    a=np.concatenate((c[1:d+1][::-1].conj(),c[:d+1]))
    if d==8:a[0]*=.5;a[-1]*=.5
    roots=np.roots(a[::-1])
    v=np.poly(roots[np.abs(roots)<1])[::-1]
    v*=float(r[0])/den/abs(v.sum())
    assert len(v)==d+1 and max(abs(abs(np.fft.fft(v,16))**2-np.array(p,float)))<1e-10
    v*=.027153/(10*np.sqrt(.1))
    with open(label+'_taps.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['delay_ns','complex_gain_real','complex_gain_imag'])
        for j,h in enumerate(v):w.writerow([100*j,h.real,h.imag])
if __name__=='__main__':
    verify([130,130,65]+[91]*10+[65,130,130],100,'edge')
    verify([1300,1299,650]+[910]*10+[650,1298,1297],1000,'edge_distinct')
