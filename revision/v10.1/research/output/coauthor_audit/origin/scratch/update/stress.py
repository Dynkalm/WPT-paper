"""Independent narrow-step stress screen. This is not a prevalence estimate."""
from experiment import *
def stress(i):
    rng=np.random.default_rng(478901+i)
    # Additional links. All paths are fixed per shape and held over the power sweep.
    delays=np.r_[0,np.sort(rng.uniform(0,900,9))]
    h=abs(np.exp(-2j*np.pi*.000625*np.outer(J,delays))@(rng.normal(size=10)+1j*rng.normal(size=10)))
    rec=[]
    for z in range(-200,-99):
        x=z/10;b=level(h,x)
        u,e,w,a,ri,si,t=recovery(b)
        p,rp=solve(b,pair(b)+.001)
        vals=[dc(solve(b,v,cap=0,grid=256)[1][0]) for v in (u,e,w,a,p)]
        m,g,f,c,q=vals
        rec.append(dict(link=i,dbm=x,MRT=m,tone=g,split=f,eight=c,restart=q,
                 loss_one=loss(m,max(vals)),loss_two=loss(max(m,g),max(vals)),
                 loss_three=loss(max(m,g,f),max(vals)),loss_short=loss(max(m,g,f,c),max(vals)),
                 iter_m=int(ri[3]),iter_p=int(rp[3]),res=max(ri[1],rp[1])))
    return fields(h,'h'),rec
if __name__=='__main__':
    with ProcessPoolExecutor(4) as pool:
        allrows=[];links=[]
        for i,(h,r) in enumerate(pool.map(stress,range(96))):
            allrows.extend(r);links.append({'link':i,**h})
            if i%10==0:print(i,flush=True)
    write('stress.csv',allrows);write('stress_links.csv',links)
