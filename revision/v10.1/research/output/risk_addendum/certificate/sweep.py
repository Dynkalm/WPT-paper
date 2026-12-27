"""Float64 nomination only. Exact >1% alarms must pass verify_sweep.py.
The cap screens see the ordered input gains and the operating power only.
The archive is joined after giving all candidates their predicted outcomes.
"""
from pathlib import Path
import csv,math,time
import numpy as np
ROOT=Path(__file__).resolve().parent
J=np.arange(16)
def rows(name):
    with (ROOT/name).open()as f:return list(csv.DictReader(f))
def norm(x):
    return np.linalg.norm(x,axis=1)
def unit(x):
    return x/norm(x)[:,None]
def dot(x,y):
    return np.sum(x*y,axis=1)
def Dc(F):
    h=np.log(F)
    y=h/2
    for i in range(9):y-=(y+np.log1p(3.394125*y)-h)/(1+3.394125/(1+3.394125*y))
    return (0.027153*y)**2*(1e9/1600)
def jet(b,u,x,second=False):
    v=(b*u)@x.T
    z=(v.real**2+v.imag**2)/4
    def series(a):
        w=np.ones_like(z)
        for n in range(29,0,-1):w=1+z*(w/(n*(n+a)))
        return w
    p=series(1)/2
    g=b*((p*v)@x.conj()).real/len(x)
    if not second:return g
    beta=series(2)/8
    m=np.fft.fft(p+2*beta*z).real/len(x)
    q=np.fft.fft((beta/2)*v*v).real/len(x)
    H=b[:,:,None]*b[:,None,:]*(m[:,abs(J[:,None]-J)]+q[:,J[:,None]+J])
    return series(0).mean(axis=1),g,H

def cap(b,u,x,wit):
    f,g,H=jet(b,u,x,True)
    m=dot(u,g)
    Cu=(H@u[:,:,None])[:,:,0]
    d=dot(Cu,u)
    h=norm(Cu-d[:,None]*u)
    e=norm(g-m[:,None]*u)
    S=norm(b)
    # Match verify.py's safe shifted-matrix majorant to remove arbitrary radius tuning.
    a=np.ceil(np.linalg.eigvalsh(H-10000*u[:,:,None]*u[:,None,:])[:,-1]*1.e6)*1.e-6+1.e-6
    c1=m-a+2*e*S/3
    c2=h+S*m/3
    r=np.round(2*np.maximum(c1,0)/(2*c2+np.sqrt(4*c2**2+3*d*np.maximum(c1,0))),5)
    delta=m-(a+r*h+r*r*d/4)/(1-r*S/3)
    valid=(r*S<3)&(r*delta>2*e)
    top=f+e**2/(2*np.where(valid,delta,1))
    loss=np.where(valid,100*(1-Dc(top)/wit),-np.inf)
    short=100*(1-Dc(f)/wit)
    return np.stack((valid,loss,short),axis=1)

def classify(b,grid=128,ks=(0,8,16),start='MRT'):
    t=2*np.pi*np.arange(grid)/grid
    x=np.exp(1j*t[:,None]*J)
    u=unit(b) if start=='MRT' else np.ones_like(b)/4
    h=np.sort(b)[:,-2:]
    tone=Dc(np.i0(h[:,1]))
    pair=Dc(np.prod(np.i0(h/np.sqrt(2)),axis=1))
    wit=np.maximum(tone,pair)
    data=[tone,pair]
    for k in range(max(ks)+1):
        if k in ks:data.extend(cap(b,u,x,wit).T)
        if k<max(ks):u=unit(jet(b,u,x))
    return np.stack(data,axis=1)

def write(path,ls):
    with (ROOT/path).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(ls[0]))
        w.writeheader()
        w.writerows(ls)
def run(grid=128,ks=(0,8,16)):
    ll=rows('stress_links.csv')
    bs=[]; ids=[]
    for i,r in enumerate(ll):
        assert i==int(r['link'])
        v=np.array([float(r['h'+str(j+1)]) for j in J])
        for n in range(101):
            dbm=(n-200)/10
            b=v/v.max()*10*10**((dbm-30)/20)/.027153
            bs.append(b);ids.append((str(i),str(dbm)))
    start=time.perf_counter()
    data=np.vstack([classify(np.array(bs[i:i+256]),grid,ks) for i in range(0,len(bs),256)])
    print('Nominations time',time.perf_counter()-start,'s',flush=True)
    observed=rows('reference.csv')
    assert ids==[(r['link'],r['dbm'])for r in observed]
    short=np.array([float(r['M_loss'])for r in observed])
    steps=np.array([int(r['MRT_steps'])for r in observed])
    print('archive',sum(short>1),'losses >1%, median ordinary steps',np.median(steps),'among misses',np.median(steps[short>1]))
    results=[]
    for t,k in enumerate(ks):
        capok,loss,early=data[:,2+3*t:5+3*t].T
        alarm=(loss>1)
        print('prefix',k,'cap exists',int(capok.sum()),'ordinary shortfall vs simple rivals',sum(early>1),'nominations',sum(alarm),'TP',sum(alarm&(short>1)),'FP',sum(alarm&(short<=1)),'FN',sum(~alarm&(short>1)),flush=True)
        if alarm.any():print('median steps on alarms',np.median(steps[alarm]),'distinct links',len({ids[i][0] for i in np.where(alarm)[0]}))
        for i in np.where(alarm)[0]:
            link,dbm=ids[i]
            results.append(dict(link=link,dbm=dbm,prefix=k,loss_nomination=loss[i],archive_loss=short[i],ordinary_steps=steps[i],witness=('tone' if data[i,0]>=data[i,1] else 'pair')))
    print('S among nominations',max([np.linalg.norm(bs[ids.index((r['link'],r['dbm']))])for r in results]))
    print('total points where witnesses can prove >1% vs saved MRT',sum(np.array([float(r["MRT"]) for r in observed])<.99*data[:,:2].max(axis=1)))
    write('nominations.csv',results)
    return results
if __name__=='__main__':run()

