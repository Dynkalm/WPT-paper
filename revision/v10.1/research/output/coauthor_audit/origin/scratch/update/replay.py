"""Outward replay of all successful floating-point screens. No fast math."""
from bounds import *
def setup():
    old={r['id']:r for r in read('open.csv')}
    candidates=read('assessment.csv')
    rows={r['key']:r for f in ('bounds_new.csv','refine.csv','fresh_refine.csv') for r in read(f)}
    attempts={};log={}
    for i,r in enumerate(candidates):
        key='K'+str(i);entry=rows[key]
        assert entry['shape']==r['shape'] and entry['id']==r['id']
        rec={k:entry[k] for k in ('key','group','shape','dbm','id','closed','cap_D')}
        rec.update(verified=0,nodes='',live='',M='',saved_lower_D='',saved_verified='')
        log[key]=rec
        if entry['closed']!='1':continue
        if r['group']=='open':
            B,b=bounds_b(old[r['id']])
        elif r['group']=='target' and r['shape'] not in ['W36','W13']:
            B=[z//10**6 for z in gain(r['shape'],float(r['dbm']))]
            b=[z+2 for z in B]
        else:
            B=[int(Q(r['b'+str(k+1)])*D) for k in J];b=[x+1 for x in B]
        v,w=direction([r['method'+str(k+1)] for k in J])
        f=feasible_lower(B,v)
        assert f==int(entry['lower_D'])
        c=int(entry['cap_D'])
        z=dc_interval(c)[1]
        assert within(dc_interval(f)[0],z)
        if r['group']=='open':
            vs,_=direction([old[r['id']]['u'+str(k+1)] for k in J])
            saved=feasible_lower(B,vs)
            rec['saved_lower_D']=saved
            rec['saved_verified']=int(within(dc_interval(saved)[0],z))
        # Round threshold DOWN and reserve a full unit 10^-34 for RF imbalance.
        ex=math.frexp(c/D)[1]-52
        num=int(Q(c-1,D)/Q(2)**ex)
        assert 0<num<2**53 and num*Q(2)**ex<=Q(c-1,D)
        h=[up(x*2**40,D) for x in b]
        assert ss(h)<(47*2**40)**2 and min(h)>0
        a=[x*2**40//D for x in v];d=[up(x*2**40,D) for x in w]
        limit=2*int(entry['nodes'])+201
        attempts[key]=' '.join(map(str,[key,entry.get('M',49),limit,num,ex,*h,*a,*d]))+'\n'
    return attempts,log
def run(line):
    p=subprocess.run([str(HERE/('outward.exe' if os.name=='nt' else 'outward'))],input=line,
                     capture_output=True,text=True)
    if p.returncode:raise RuntimeError(p.stderr)
    return next(csv.DictReader(io.StringIO(p.stdout)))
if __name__=='__main__':
    trials,log=setup()
    jobs=sorted(trials.values(),key=lambda s:-int(s.split()[2]))
    with ThreadPoolExecutor(5) as pool,(HERE/'replayed.csv').open('w',newline='') as f:
        for i,r in enumerate(pool.map(run,jobs)):
            if not i:w=csv.DictWriter(f,r.keys());w.writeheader()
            w.writerow(r);f.flush()
            rec=log[r['key']];rec.update(r)
            if rec['group']=='open':rec['saved_verified']=int(r['verified'])*rec['saved_verified']
            if i%30==0 or r['verified']=='0':print(i,r,flush=True)
    write('status.csv',list(log.values()))
    for g in ('fresh','open','target'):
        rr=[r for r in log.values() if r['group']==g]
        print(g,sum(int(r['verified']) for r in rr),sum(int(r['saved_verified'] or 0) for r in rr),len(rr))
