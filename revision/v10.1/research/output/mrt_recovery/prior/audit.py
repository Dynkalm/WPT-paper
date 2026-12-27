"""Summarize independent upper bounds. Check exact integer decisions and
compare enclosed gradients with a second implementation of the proxy."""
from verify import *
from collections import Counter
from decimal import Decimal as R, getcontext
getcontext().prec=85

def read(name):
    with (HERE/name).open() as f:return {r['id']:r for r in csv.DictReader(f)}

def check_kernel(row,m):
    # Independent calculation via powers of the one-sided polynomial, followed
    # by differentiation of its squared norm. No autocorrelation recurrence.
    _,b=bounds_b(row)
    v,_=direction([row['u'+str(i+1)] for i in J])
    f,h,gl,gh=bounds(b,v,m)
    a=[R(b[i])*v[i]/D**2 for i in J]
    p=[R(1)]+[R(0)]*(m-1)
    F=R(1);der=[R(0)]*N
    for n in range(1,125):
        q=[sum(x*p[(k-j)%m] for j,x in enumerate(a))/(2*n) for k in range(m)]
        F+=sum(x*x for x in q)
        for i in J:
            der[i]+=sum(x*p[(k-i)%m] for k,x in enumerate(q))*b[i]/D
        p=q
    assert f<=F*D<=h
    assert all(gl[i]<=der[i]*D/F<=gh[i] for i in J)

def check_dc(f):
    y,z=dc_interval(f)
    def fun(x):
        return (D+R('3.394125')*x)*(R(x)/D).exp()
    assert fun(y)<=f<=fun(z)
    return y,z

def physical(row,prefix):
    pt=float(row['PT'])
    h=np.array([float(row['h'+str(i+1)]) for i in J])
    v=h if prefix=='raw' else np.array([float(row['u'+str(i+1)]) for i in J])
    v=np.maximum(0.,v);v=v/np.linalg.norm(v)
    return {prefix+'_dBm':10*math.log10(1000*pt*np.sum((h*v)**2)),
            prefix+'_peak_V':10*math.sqrt(pt)*float(h@v)}

def main():
    assert D*47**197*198<math.factorial(197)*(198-47)
    assert D*198*47**198*39600<4**99*math.factorial(99)**2*(39600-47**2)
    rows=read('inputs.csv');primary=read('bounds.csv')
    splits={**read('search.csv'),**read('fixed.csv')}
    assert rows.keys()==primary.keys() and len(rows)==74
    assert set(splits)=={i for i,r in primary.items() if r['optimized_1pct']=='open'}
    summary=[]
    for i,row in rows.items():
        r=primary[i];s=splits.get(i,r)
        f=int(r['candidate_lower_D']);u=int(r['global_upper_D'])
        assert f==int(s['candidate_lower_D'])
        upper=min(u,int(s['global_upper_D']))
        g=int(s.get('best_lower_D',f))
        a=check_dc(int(r['raw_lower_D']))[0];c=check_dc(int(r['raw_upper_D']))[1]
        y=check_dc(f)[0];z=check_dc(upper)[1];best=check_dc(g)[0]
        assert a<=c and a<=z and y<=best<=z
        out={k:row[k] for k in ['id','shape','mode','level','pmax_W']}
        out.update(physical(row,'raw'));out.update(physical(row,'optimized'))
        out.update({'splits':s.get('splits','0'),'raw_min_loss_pct':pct(c,best),
           'raw_max_loss_pct':pct(a,z),'optimized_max_loss_pct':pct(y,z),
           'raw':'within' if within(a,z) else 'exceeds' if not within(c,best) else 'open',
           'optimized':'within' if within(y,z) else 'open'})
        summary.append(out)
    with (HERE/'results.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,list(summary[0]));w.writeheader();w.writerows(summary)
    for lev in ['-20','-15','-10','-5','-3','0','fixed','all']:
        subset=[x for x in summary if lev in ('all',x['level'] if x['mode']=='controlled' else 'fixed')]
        print(lev,Counter(x['raw'] for x in subset),Counter(x['optimized'] for x in subset))
    print('Peaks at or above 1 V', [r['id'] for r in summary if max(r['optimized_peak_V'],r['raw_peak_V'])>=1])
    for i,m in [('1',49),('58',49),('178',243),('352',243)]:
        check_kernel(rows[i],m)
    print('Kernel and DC checks passed.')

if __name__=='__main__':main()
