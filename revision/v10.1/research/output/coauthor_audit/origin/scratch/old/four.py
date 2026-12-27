"""Compare a fixed feasible W23 waveform with EVERY waveform of support <= 2.
The proof uses positivity, exact integer enclosures and no local optimization.
"""
from verify import *
R=[Q(s) for s in ('0.02943041 0.029798766 0.027115486 0.0275375 0.034895912 '
                  '0.03027498 0.03257964 0.043025349 0.018910394 0.022265483 '
                  '0.039373477 0.048320103 0.006485515 0.027419541 0.028057794 '
                  '0.036658927').split()]

def i0_hi(x,H):
    # x/H <= 4. Omitted series after n=24 < 2/(25!)^2 < 1/D.
    assert x<=4*H and 2*D<math.factorial(25)**2
    t=val=D
    for k in range(1,25):
        t=up(t*x,4*k*k*H);val+=t
    return val+1

def w23():
    # In watts p_max = 10^(-189/40). Compute b_max from its 80th power.
    a=0;c=2*D
    T=Q(10*D,1)**80 / (Q('0.027153')**80*10**189)
    assert T< c**80
    while c-a>1:
        x=(a+c)//2
        if x**80<=T:a=x
        else:c=x
    B=[int(a*q/max(R)) for q in R]
    b=[int(c*q/max(R))+1 for q in R]
    i,j=sorted(J,key=lambda k:-b[k])[:2]
    assert (i,j)==(11,7) and ss(b)<(47*D)**2
    H=16384
    # r/H <= p <= (r+1)/H bounds the weaker component's power share.
    U=max(up(i0_hi(b[i]**2*(H-r),D**2*H)*i0_hi(b[j]**2*(r+1),D**2*H),D)
          for r in range(H))+1
    ray=[0]*N
    ray[3],ray[7],ray[11],ray[15]=1,8,18,4
    v,w=direction(ray);f=bounds(B,v,0)
    assert U<f
    print("Two-tone ceiling in units of 1/D",U)
    print("Four-tone floor in units of 1/D",f)
    print("log bounds",math.log(U/D),math.log(f/D))
    print("Minimum loss of any pair (%)",pct(dc_interval(U)[1],dc_interval(f)[0]))
    print("Four-tone peak (V)",sum(x*y for x,y in zip(B,v))/D**2*.027153)
if __name__=='__main__':w23()
