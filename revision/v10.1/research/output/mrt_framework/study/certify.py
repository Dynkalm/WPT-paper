"""Three physical comb profiles. Exact trajectories using the integer core in verify.py."""
from verify import D,R,J,degree,trace,bracket,unit,rad,isqrt,Path,json,Q
from concurrent.futures import ProcessPoolExecutor
import sys
PROFILES={'A':(3,513),'B':(5,543),'C':(5,548)}
def records(name):
    d,r=PROFILES[name]
    b=[2*D if j%d==0 else 2*r*(D//1000) for j in J]
    assert sum(z*z for z in b)<(6*D)**2
    return b,d
def run(job):
    name,start=job
    b,d=records(name)
    if start=='MRT':v=b
    else:v=[D//1000+isqrt(D**2//2)*int(j in (0,d)) for j in J]
    data=trace(b,degree(b),unit(v),name+start,False)
    f=data['F_D']
    low=f-(f+10**12-1)//10**12
    data.update(F_low_D=low,y_lo=bracket(low)[0],y_hi=bracket(data['upperF_D'])[1])
    # Coordinate enclosures on the entire terminal ball
    lo=[max(t-rad,0) for t in data['u_D']];hi=[t+rad for t in data['u_D']]
    c=sum(t*t for t in sorted(hi)[-2:])
    assert 5*c<4*D**2 and 3*sum(t**4 for t in hi)<D**4
    assert sum(100*t*t>=D**2 for t in lo)>=4
    if name=='A':assert 2*c<D**2 and 5*sum(t**4 for t in hi)<D**4
    data['neff_min_1e6']=10**6*D**4//sum(t**4 for t in hi)
    data['c2_max_1e6']=(10**6*c+D**2-1)//D**2
    return name,start,data
def power(y):return Q(27153*y,10**6*D)**2*10**9/1600
def assemble(data):
    for name,c in data.items():
        m=c['MRT'];p=c['pair']
        a=m['y_hi'];b=p['y_lo'];z=m['y_lo'];w=p['y_hi']
        assert a<b
        c['loss_min_1e8_pct']=10**10*(b*b-a*a)//(b*b)
        c['loss_max_vs_pair_1e8_pct']=(10**10*(w*w-z*z)+w*w-1)//(w*w)
        if name=='B':assert c['loss_min_1e8_pct']>120000000
        for t in (m,p):
            t['nW_low_1e8']=int(10**8*power(t['y_lo']))
            t['nW_high_1e8']=int(10**8*power(t['y_hi']))+1
        print(name,c['loss_min_1e8_pct']/1e8,c['loss_max_vs_pair_1e8_pct']/1e8,flush=True)
    return data
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    todo=list(PROFILES);output={k:{} for k in todo}
    with ProcessPoolExecutor(3) as ex:
        for s,t,item in ex.map(run,[(k,t) for k in todo for t in ['MRT','pair']]):
            output[s][t]=item
            print(s,t,item['steps'],item['L_R']/R,flush=True)
    Path('basins.json').write_text(json.dumps(assemble(output),indent=2))
