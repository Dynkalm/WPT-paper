"""Exact physical counterexample. Run python -B example.py in this folder."""
from verify import *
from decimal import Decimal as Dec, getcontext
getcontext().prec=70
TAPS=[(1000,0,-207,189),(958,287,-21,138),(866,501,33,174),
      (583,812,121,308),(416,909,-61,30),(62,998,23,130),(-171,985,127,30)]
X=Q(113,40)
def taps_to_b2():
    # At spacing 625 kHz the path rotation is (m-i n)/(m+i n).
    re=[Q(0)]*16
    im=re.copy()
    for m,n,c,d in TAPS:
        q=Q(m*m-n*n,m*m+n*n);s=Q(-2*m*n,m*m+n*n)
        assert q*q+s*s==1
        a,t=Q(c),Q(d)
        for j in J:
            re[j]+=a;im[j]+=t
            a,t=q*a-s*t,s*a+q*t
    h2=[p*p+q*q for p,q in zip(re,im)]
    return [X**2*h/max(h2) for h in h2]
def ray(k):return [k if j==0 else 4 if j==6 else 3 if j==12 else 0 for j in J]
def lower(b,n,k):
    v=unit([D*x for x in ray(k)])
    compare(b,v,n,jet(b,v,n))
    return independent(b,v,n)[0]-D//10**25
def all_pairs_upper(b2):
    # Bound every pair using 16384 outward power intervals for the top two.
    # For t=z^2/4 <=2, the I0 series tail after n=32 is below 1/D.
    assert max(b2)<8 and sum(b2)<36
    assert 2*D*2**33<factorial(33)**2
    assert 2*D*6**197<factorial(197)
    N=16384
    def upper(z):
        t=v=D
        for i in range(1,33):
            den=4*N*D*i*i
            t=(t*z+den-1)//den
            v+=t
        return v+1
    a,c=[-(-x.numerator*D//x.denominator) for x in sorted(b2,reverse=True)[:2]]
    assert a<=8*D
    return max((upper((N-j)*a)*upper((j+1)*c)+D-1)//D for j in range(N))+1
def loss_floor(hi,lo):
    y=bracket(hi)[1]; z=bracket(lo)[0]
    assert y<z
    return 10**10*(z*z-y*y)//(z*z)
def dc_nW(f,isupper):
    y=bracket(f)[int(isupper)]
    # Display an integer in 10^-9 nW units with directed rounding.
    a=Q(10**18,1600)*(Q(27153,10**6)*Q(y,D))**2
    return -(-a.numerator//a.denominator) if isupper else a.numerator//a.denominator
def proof():
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    b2=taps_to_b2()
    assert sorted(J,key=lambda i:-b2[i])[:4]==[0,10,12,6]
    assert sum(b2)<36
    args=dict(taps=TAPS,b2=list(map(str,b2)),challenger=ray(10))
    Path('link.json').write_text(json.dumps(args,indent=2),encoding='utf-8')
    result=check(b2,ray(10))
    print('Three-way loss floor in percent',result['loss_percent_floor_e8']/1e8,flush=True)
    b=[isqrt(x.numerator*D*D//x.denominator) for x in b2]
    n=degree(b)
    alt=unit([D//1000+isqrt(D*D//2)*int(i in [0,6]) for i in J])
    other=trace(b,n,alt,'extra',False)
    result['extra_0_6']=other
    alt_low=other['F_D']-(other['F_D']+10**12-1)//10**12
    assert alt_low>result['challenger_lower_D']+D//10**6
    assert result['dense']['F_D']-(result['dense']['F_D']+10**12-1)//10**12>result['MRT']['upperF_D']
    two=all_pairs_upper(b2)
    result['any_two_upper_D']=two
    hi=max(result['policy_upper_D'],two)
    result['stronger_loss_percent_floor_e8']=loss_floor(hi,result['challenger_lower_D'])
    result['broad_lower_D']=lower(b,n,8)
    result['broad_loss_percent_floor_e8']=loss_floor(result['policy_upper_D'],result['broad_lower_D'])
    result['extra_loss_percent_floor_e8']=loss_floor(result['policy_upper_D'],alt_low)
    print('With every two-tone allocation',result['stronger_loss_percent_floor_e8']/1e8,flush=True)
    print('8:4:3 loss floor',result['broad_loss_percent_floor_e8']/1e8,flush=True)
    print('With the 0,6 challenger',result['extra_loss_percent_floor_e8']/1e8,flush=True)
    bounds={'tone':result['tone_upper_D'],'MRT':result['MRT']['upperF_D'],
            'dense':result['dense']['upperF_D'],'every_pair':two,
            '10_4_3':result['challenger_lower_D'],'8_4_3':result['broad_lower_D'],'extra':alt_low}
    result['dc_bounds_1e_9_nW']={k:dc_nW(v,k in ('tone','MRT','dense','every_pair')) for k,v in bounds.items()}
    print('Outward bounds in units 1e-9 nW',result['dc_bounds_1e_9_nW'])
    assert result['stronger_loss_percent_floor_e8']>130000000
    assert result['broad_loss_percent_floor_e8']>100000000
    Path('certificate.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    return result
if __name__=='__main__':proof()
