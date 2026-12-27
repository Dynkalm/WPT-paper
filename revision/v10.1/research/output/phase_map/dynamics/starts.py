"""Exact continuous RF trajectories for the Triplet channel. Keep assertions enabled."""
from verify import J,R,D,degree,jet,compare,trace,unit,rad,bracket,Q,isqrt,json,Path
from concurrent.futures import ProcessPoolExecutor
from math import log10
import csv
DRIVES=['1.595','1.700']
STARTS=['MRT','uniform','near']
leader=[D*int(k==1) for k in J]
def run(job):
    drive,tag=job
    x=Q(drive)
    a=[x*x*(Q(1) if k==1 else Q(3,4) if k in (7,13) else Q('.08')**2) for k in J]
    assert sum(a)<9
    b=[isqrt(D*D*t.numerator//t.denominator) for t in a]
    n=degree(b)
    seeds={'MRT':b,'uniform':[D//4]*16,'near':[D//1000+z for z in leader]}
    t=trace(b,n,unit(seeds[tag]),drive+tag,False)
    lower=t['F_D']-(t['F_D']+10**12-1)//10**12
    t.update(lowerF_D=lower,y_low_D=bracket(lower)[0],y_high_D=bracket(t['upperF_D'])[1])
    t['off_min_D2']=sum(max(0,z-rad)**2 for j,z in enumerate(t['u_D']) if j!=1)
    t['off_max_D2']=sum((z+rad)**2 for j,z in enumerate(t['u_D']) if j!=1)
    print(drive,tag,t['steps'],t['L_R']/R,flush=True)
    return drive,tag,t
def dist(a,b):return sum((x-y)**2 for x,y in zip(a,b))
def power(y):return Q(27153*y,10**6*D)**2*10**9/1600
def finish(data):
    rows=[]
    for drive,res in data.items():
        x=Q(drive)
        assert dist(res['MRT']['u_D'],res['uniform']['u_D'])<4*rad**2
        sq=[x*x*(Q(1) if k==1 else Q(3,4) if k in (7,13) else Q('.08')**2) for k in J]
        bvec=[isqrt(D*D*t.numerator//t.denominator) for t in sq]
        fixed=trace(bvec,degree(bvec),leader,'leader',False)
        assert fixed['steps']==0
        res['near']['leader_L_R']=fixed['L_R']
        assert dist(res['near']['u_D'],leader)<4*rad**2
        assert dist(res['MRT']['u_D'],leader)>4*rad**2
        for name,t in res.items():
            t['nW_lower_e9']=int(10**9*power(t['y_low_D']))
            t['nW_upper_e9']=1+int(10**9*power(t['y_high_D']))
        a,b=res['near'],res['MRT']
        if x>Q('1.65'):a,b=b,a
        L=a['y_low_D'];U=b['y_high_D']
        assert L>U
        pct=10**10*(L*L-U*U)//(L*L)
        print(drive,'DC loss >=',pct/1e8,'percent',flush=True)
        for name in STARTS:
            t=res[name];lo=t['nW_lower_e9'];hi=t['nW_upper_e9']
            t['loss_floor_e8_pct']=pct if t['y_high_D']<L else 0
            rows.append(dict(x=drive,ceiling_dbm=10*log10(float(10*Q('.027153')**2*x*x)),start=name,
                  limit='leader' if name=='near' else 'distributed',steps=t['steps'],Lipschitz=t['L_R']/R,
                  off=float(Q(t['off_max_D2']+t['off_min_D2'],2*D**2)),DC_lo_nW=lo/1e9,DC_hi_nW=hi/1e9,
                  loss_floor_percent=t['loss_floor_e8_pct']/1e8))
    Path('starts.json').write_text(json.dumps(dict(D=D,R=R,rad=rad,drives=data),indent=2))
    with open('starts.csv','w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    data={x:{} for x in DRIVES}
    with ProcessPoolExecutor(4) as ex:
        for drive,name,t in ex.map(run,[(x,tag)for x in DRIVES for tag in STARTS]):
            data[drive][name]=t

    finish(data)
