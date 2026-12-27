"""Reconstruct RF objectives and local geometry directly from saved waveforms.
Python 3.10+, NumPy. Run beside the branches.csv input.
No additional search, random sample or envelope/Bessel solver is used.
"""
import csv, math
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent
def rows(name):
    with (root/(name+'.csv')).open(newline='',encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))
def save(name,vals):
    with (root/(name+'.csv')).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=vals[0].keys())
        w.writeheader()
        w.writerows(vals)
def norm(v):return v/np.linalg.norm(v)
def dc(L):
    # Bracket output voltage using the original implicit equation.
    l,h=0.,L
    for _ in range(65):
        t=(l+h)*.5
        if math.log1p(3.394125*t)+t>L:h=t
        else:l=t
    return (0.027153*t)**2*1e9/1600.
def vector(r,p):
    return np.array([float(r[p+str(j)])for j in range(16)])
def evaluate(b,u,Q,shift):
    # Real Fourier synthesis at the RF harmonics. Quadrature with and without a shift.
    k=np.arange(1457,1473)
    a=np.zeros(Q//2+1,dtype=complex)
    a[k]=b*u*Q*.5*np.exp(2j*np.pi*k*shift/Q)
    z=np.fft.irfft(a,n=Q)
    s=z.max()
    weights=np.exp(z-s)
    coeff=np.fft.rfft(weights)
    mass=coeff[0].real
    L=s+math.log(mass/Q)
    def corr(i):
        # cosine at the actual shifted grid phases
        return (coeff[i]*np.exp(-2j*np.pi*i*shift/Q)).real/mass
    g=b*corr(k)
    h=np.outer(b,b)*.5*(corr(k[:,None]+k)+corr(abs(k[:,None]-k)))-np.outer(g,g)
    q=np.linalg.qr(u[:,None],mode='complete')[0][:,1:]
    top=np.linalg.eigvalsh(q.T@h@q)[-1]-g@u
    return dc(L),np.linalg.norm(g-u*(g@u)),top,(z@z/Q)*.027153**2/50,L
def test():
    all_rows=[]
    for r in rows('branches'):
        b=vector(r,'b')
        u=vector(r,'u')
        assert u.min()>=-1e-14 and abs(np.linalg.norm(u)-1)<1e-8
        u=norm(u)
        p,dist,curv,rf,L=evaluate(b,u,400000,0)
        p2,d2,c2,r2,L2=evaluate(b,u,800000,.5)
        energy=.027153**2*np.sum((b*u)**2)/100
        err=abs(p2-float(r["nW"]))
        assert abs(r2/energy-1)<1e-12
        assert abs(p2-p)<1e-8 and err<1e-6, (r['label'],p,p2,err)
        all_rows.append(dict(label=r["label"],nW=p2,rf_dBm=10*math.log10(1000*r2),
                 peak_mV=27.153*(b@u),logF=L2,stationarity=d2,max_tangent_curvature=c2,
                 saved_error_nW=err,refinement_nW=abs(p2-p),refinement_curvature=abs(c2-curv),
                 relative_RF_error=abs(r2/energy-1)))
    save("rf_validation",all_rows)
    print('RF waveforms',len(all_rows))
    for key in ('saved_error_nW','refinement_nW','refinement_curvature','relative_RF_error'):
        print('maximum',key,max(r[key]for r in all_rows))
    for r in all_rows:
        if r["label"].startswith("B_") and 'raw' not in r['label']:
            print(r["label"],r["nW"],r['stationarity'],r['max_tangent_curvature'])
def section():
    # Actual path evaluated in the physical RF model. No search over paths.
    groups={r["label"]:r for r in rows('branches')}
    out=[]
    for case in ('B_2','B_2.1','A12','W13'):
        a,y=groups[case+'_MRT'],groups[case+'_pair']
        b=vector(a,'b')
        ua,uy=norm(vector(a,'u')),norm(vector(y,'u'))
        k=np.arange(1457,1473)
        Q=400000
        # Direct cosine matrix, independent of the FFT above.
        c=np.cos(2*np.pi*k[:,None]*((np.arange(Q)+.5)/Q))
        z0=(b*ua)@c
        z1=(b*uy)@c
        data=[]
        for step in range(101):
            t=step/100
            v=(1-t)*ua+t*uy
            z=((1-t)*z0+t*z1)/np.linalg.norm(v)
            p=dc(math.log(np.exp(z).mean()))
            data.append(dict(link=case,t=t,nW=p))
        assert abs(data[0]['nW']-float(a['nW']))<1e-7
        assert abs(data[-1]['nW']-float(y['nW']))<1e-7
        print('Chord',case, data[0]['nW'],min(data,key=lambda v:v['nW']),data[-1]['nW'])
        out.extend(data)
    save('paths',out)
if __name__=='__main__':
    if not __debug__:raise ValueError('Enable assertions.')
    test()
    section()
