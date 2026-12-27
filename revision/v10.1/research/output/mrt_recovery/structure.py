"""Independent two-phase Fourier identities and exact DC separation tests."""
from recovery import *
from enclosure import D,dc_interval,up
def ratio(x,m):
    def I(n):
        z=(x/2)**n/math.factorial(n)
        s=z
        for j in range(1,70):
            z*=x*x/(4*j*(j+n));s+=z
        return s
    return I(abs(int(m)))/I(0)
def geometry(b):
    u,_=two(b)
    a,c=map(int,np.flatnonzero(u>0))
    d=c-a;A=b[a]*u[a];C=b[c]*u[c]
    def coeff(idx,t):
        if (idx-t*a)%d:return 0.
        k=(idx-t*a)//d
        return ratio(A,t-k)*ratio(C,k)
    g=np.array([b[i]*coeff(i,1) for i in J])
    H=np.array([[.5*b[i]*b[j]*(coeff(i-j,0)+coeff(i+j,2))for j in J]for i in J])
    # An independent direct RF check at the actual allocation.
    t=(np.arange(400000)+.5)*2*np.pi/400000
    X=b[:,None]*np.cos((1457+J[:,None])*t)
    w=np.exp(u@X);w/=w.sum()
    dg=np.max(abs(X@w-g));dh=np.max(abs((X*w)@X.T-H))
    assert dg<2e-12 and dh<2e-12
    mu=g@u
    assert max(abs(g[k]-mu*u[k]) for k in (a,c))<5e-12
    unused=np.flatnonzero(u==0)
    block=H[np.ix_(unused,unused)]
    prog=J[(J-a)%d==0]
    return dict(pair=f'{a}.{c}',progression='.'.join(map(str,prog)),gcd=math.gcd(1457+a,1457+c),
        frac_left=u[a]**2,grad_missing=max(g[unused]),grad_error=dg,H_error=dh,
        block_ratio=np.linalg.eigvalsh(block)[-1]/mu,**fields(g,'g'))
def main():
    ep={(r['shape'],r['start']):r for r in read('endpoints.csv')}
    ce={(r['shape'],r['start']):r for r in read('certified.csv')}
    nb=read('neighborhoods.csv');mix=read('mixtures.csv')
    rows=[];proof=[]
    for s,x in list(centers.items())[:6]:
        m,p=ep[s,'MRT'],ep[s,'pair']
        b=level(shapes[s],x)
        g=geometry(b)
        half=(float(p['dc_nW'])+float(m['dc_nW']))/2
        switches=[float(r['pair_weight']) for r in mix if r['shape']==s and float(r['dc_nW'])>half]
        ns=[sum(r['shape']==s and float(r['sigma_dB'])==sig and float(r['restart_win_pct'])>1e-5 for r in nb) for sig in (0,.02,.1)]
        rows.append(dict(shape=s,dbm=x,observed=p['focus'],first_weight=min(switches),n_switch=len(switches),
                         wins_power=ns[0],wins_small=ns[1],wins_large=ns[2],**g))
        m,p=ce[s,'MRT'],ce[s,'pair']
        # Absolute F uncertainty <=1e-9 per terminal ball. Convert down/up.
        upper=up(int(m['F_D']),10**6)+D//10**9
        lower=int(p['F_D'])//10**6-D//10**9
        a=dc_interval(upper)[1];z=dc_interval(lower)[0]
        assert z>a
        floor=100*10**5*(z*z-a*a)//(z*z)
        proof.append(dict(shape=s,dbm=x,mrt_upper_F_D=upper,pair_lower_F_D=lower,
            mrt_y_upper_D=a,pair_y_lower_D=z,loss_floor_pct=f'{floor//100000}.{floor%100000:05d}',
            peak_L=max(int(m['peakLip_R']),int(p['peakLip_R']))/10**8))
    write('structure.csv',rows);write('limits.csv',proof)
if __name__=='__main__':main()
