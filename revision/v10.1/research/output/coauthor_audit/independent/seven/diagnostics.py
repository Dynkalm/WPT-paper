"""Independent floating point cross-checks. Run after example.py. No files from older reports required."""
from example import TAPS,taps_to_b2,ray
import numpy as np
import csv,json
from pathlib import Path
j=np.arange(16)
eye=np.eye(16)
V0=.027153
def norm(a):return a/np.linalg.norm(a)
def csv_write(name,rows):
    with open(name+'.csv','w',newline='') as stream:
        w=csv.DictWriter(stream,rows[0].keys());w.writeheader();w.writerows(rows)
def dc(f):
    L=np.log(f)
    y=L/2.
    for _ in range(12):
        y-=(y+np.log1p(3.394125*y)-L)/(1+3.394125/(1+3.394125*y))
    return (V0*y)**2*1e9/1600
def rf(b,u,N,shift):
    # Actual RF in equally spaced time samples over one 1.6 microsecond period.
    theta=2*np.pi*(np.arange(N)+shift)/N
    A=b[:,None]*np.cos(np.outer(1457+j,theta))
    F=np.exp(u@A)
    return F.mean(),A@F/N
def check():
    cert=json.loads(Path('certificate.json').read_text())
    b=np.sqrt([float(x) for x in taps_to_b2()])
    assert np.linalg.norm(b)<6 and b.max()==2.825
    h=sum((c+1j*d)*((m-1j*n)/(m+1j*n))**j for m,n,c,d in TAPS)
    k=V0*b.max()/(10*np.sqrt(.1)*abs(h[0]))
    assert np.allclose(b,10*np.sqrt(.1)*k*abs(h)/V0,atol=1e-12,rtol=0)
    csv_write('channel',[dict(offset=l,frequency_MHz=(1457+l)*.625,
        ratio=b[l]/b.max(),gain=k*abs(h[l]),b=b[l],phase_rad=np.angle(h[l]))for l in j])
    csv_write('taps',[dict(m=m,n=n,c=c,d=d,delay_ns=1600*np.arctan2(n,m)/np.pi,
        real=k*c,imag=k*d)for m,n,c,d in TAPS])
    print('k',k,'pmax dBm',10*np.log10(10*(V0*b.max())**2),'peak cap',V0*np.linalg.norm(b))
    rows=[];vectors={}
    for name in ('MRT','dense','extra_0_6'):
        vectors[name]=norm(np.array(cert[name]['u_D'],dtype=float))
    vectors.update(strongest=eye[0],raw_MRT=norm(b),fixed_10_4_3=norm(np.array(ray(10))),fixed_8_4_3=norm(np.array(ray(8))))
    for name,u in vectors.items():
        F,G=rf(b,u,400000,.5); FF,GG=rf(b,u,800000,0)
        assert abs(F-FF)<1e-11
        if name in ('MRT','dense','extra_0_6'):
            assert np.linalg.norm(norm(GG)-u)<1e-10
            assert abs(cert[name]['F_D']/cert['scale_D']-F)<1e-11
        rows.append(dict(waveform=name,RF_dBm=10*np.log10(10*V0**2*np.sum((b*u)**2)),
                     peak_V=V0*np.dot(b,u),DC_nW=dc(FF),F400k_shifted=F,F800k=FF,
                     update_norm=np.linalg.norm(norm(GG)-u),top2_power=sum(sorted(u*u)[-2:]),
                     **{f'u{l}':u[l] for l in j}))
        print(name,round(dc(FF),9),'nW')
    csv_write('waveforms',rows)
if __name__=='__main__':check()
