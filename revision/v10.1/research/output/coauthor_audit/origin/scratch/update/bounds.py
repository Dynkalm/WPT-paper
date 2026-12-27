"""Construct threshold certificates for the selected method, checking RF loss
within 1%. Existing open problems use the exact archived link coefficients."""
from enclosure import *
from proof import gain
from recovery import read,write,fields,centers
import os,subprocess,io,time,sys
from concurrent.futures import ThreadPoolExecutor
def feasible_lower(B,v):
    a=np.array([s*t for s,t in zip(B,v)],dtype=object)
    h=np.array([D],dtype=object);F=D
    for n in range(1,99):
        h=np.convolve(h,a)//(2*n*D**2)
        F+=int(h@h)//D
        if not any(h):break
    return F
def construct():
    old={r['id']:r for r in read('open.csv')}
    ledger=[]
    with (HERE/'jobs.txt').open('w') as out:
        for i,r in enumerate(read('assessment.csv')):
            t=time.perf_counter()
            if r['group']=='open':
                B,b=bounds_b(old[r['id']])
            elif r['group']=='target' and r['shape'] not in ['W36','W13']:
                B=[x//10**6 for x in gain(r['shape'],float(r['dbm']))]
                b=[x+2 for x in B]
            else:
                B=[int(Q(r['b'+str(k+1)])*D) for k in J];b=[x+1 for x in B]
            ray=[r['method'+str(k+1)] for k in J]
            v,w=direction(ray)
            f=feasible_lower(B,v)
            a=dc_interval(f)[0];ys=a/D/math.sqrt(.99)
            threshold=(1+3.394125*ys)*math.exp(ys)*(1-1e-8)
            ceilF=up(Q(threshold).numerator*D,Q(threshold).denominator)+1
            assert within(a,dc_interval(ceilF)[1])
            # Upward dyadic rounding at a resolution far below kernel guards.
            bh=[up(z*2**35,D)/2**35 for z in b];rh=[(z*2**39//D)/2**39 for z in v]
            assert sum(x*x for x in bh)<47**2 and min(bh)>0
            key='K'+str(i)
            print(key,repr(threshold),*bh,*rh,file=out)
            ledger.append(dict(key=key,group=r['group'],shape=r['shape'],dbm=r['dbm'],id=r['id'],
                               lower_D=f,cap_D=ceilF,prep_ms=1000*(time.perf_counter()-t)))
    write('thresholds.csv',ledger)
def batch(lines,budget):
    p=subprocess.run([str(HERE/('bound.exe' if os.name=='nt' else 'bound')),str(budget)],
                     input=''.join(lines),capture_output=True,text=True,check=True)
    return list(csv.DictReader(io.StringIO(p.stdout)))
def run(budget):
    inp=(HERE/'jobs.txt').read_text().splitlines(True)
    meta=read('thresholds.csv')
    with ThreadPoolExecutor(4) as pool:
        done={}
        for part in pool.map(lambda j:batch(inp[j::4],budget),range(4)):
            done.update({r['key']:r for r in part})
    rows=[{**r,**done[r['key']]} for r in meta]
    write('bounds_new.csv',rows)
    for k in ['target','open','fresh']:
        rr=[r for r in rows if r['group']==k]
        print(k,len(rr),sum(int(r['closed']) for r in rr),np.median([float(r['ms']) for r in rr]))
        if k!='fresh':print([(r['shape'],r['id'],r['nodes']) for r in rr if r['closed']=='1'])
if __name__=='__main__':
    if 'reuse' not in sys.argv:construct()
    run(int(sys.argv[1]) if len(sys.argv)>1 else 3001)
