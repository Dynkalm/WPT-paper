"""Numerical sensitivity. The rigorous result concerns x=2.825 only."""
from diagnostics import *
from math import factorial
A=np.exp(2j*np.pi*np.outer(j,np.arange(256))/256)
p=np.array([1./factorial(k)**2 for k in range(32)])
q=p/(np.arange(len(p))+1)
def assess(b):
    C=b[:,None]*A
    def score(u):
        s=abs(u@C)**2/4
        return dc(np.mean(np.polynomial.polynomial.polyval(s,p)))
    def run(v):
        u=norm(v)
        for k in range(30000):
            a=u@C
            w=np.polynomial.polynomial.polyval(abs(a)**2/4,q)
            y=norm(np.maximum((C@(w*a.conj())).real,0))
            if np.linalg.norm(y-u)<1e-11:return score(u),k
            u=y
        raise ValueError('unresolved step tolerance')
    m,km=run(b);h,kh=run(norm(eye[0]+eye[10])+.001)
    f=score(eye[0]);c=score(norm(np.array(ray(10))))
    return dict(x=b.max(),dbm=10*np.log10(10*(V0*b.max())**2),MRT=m,dense=h,tone=f,
        triple=c,advantage_pct=100*(1-max(m,h,f)/c),km=km,kp=kh)
if __name__=='__main__':
    b=np.sqrt([float(a) for a in taps_to_b2()])
    profiles=[assess((b/b.max())*(i/1000.)) for i in range(2790,2901,5)]
    csv_write('sweep',profiles)
    for p0 in profiles:print('%.3f %.6f %.6f'%(p0['x'],p0['dbm'],p0['advantage_pct']))
