"""Compare precomputed channel-only or prefix alerts with archived scores.
The 'fresh' and 'target' outcomes are distinct from the 96-link stress sweep.
No fitting is used. The thresholds are the application's requested error tolerance.
"""
from screen import *
def load(source,root,group):
    pred=read(root/(group+'_predictions.csv'))
    if group=='stress':
        ref=read(source/'mrt_recovery/bank.csv')
        names=[r['link']+'_'+f"{float(r['dbm']):.1f}" for r in ref]
        measured=np.array([[r['MRT'],r['best_nW']] for r in ref],float)
        realpair=np.array([r['split']for r in ref],float)
    elif group=='fresh':
        ref=[r for r in read(source/'mrt_recovery/assessment.csv')if r['group']=='fresh']
        names=[r['shape']+'_'+r['dbm']for r in ref]
        measured=np.array([[r['MRT_dc_nW'],r['best_dc_nW']]for r in ref],float)
        realpair=np.array([r['split_dc_nW'] for r in ref],float)
    else:
        ref=[r for r in read(source/'mrt_framework/study/policies.csv') if r['group']!='selected']
        names=[r['name']for r in ref]
        measured=np.array([[float(r['ref'])*(1.-float(r['MRT'])/100),r['ref']]for r in ref],float)
        realpair=None
    assert names==[r['key'] for r in pred]
    v={k:np.array([float(r[k])for r in pred])for k in pred[0]if k!='key'}
    v['MRT'],v['best']=measured.T
    if realpair is not None:
        print(group,'max relative pair disagreement',np.max(np.abs(realpair/v['sparse']-1)))
        assert (np.abs(realpair/v['sparse']-1)<1.e-8).all()
    for hi,lo in [('moment','energy'),('cap','sparse'),('sparse','tone'),('P0','moment'),('MRT','P8')]+[(f'P{i}',f'P{i-1}')for i in range(1,9)]:
        assert (v[hi]/v[lo]>1-1e-7).all(),(group,hi,lo,min(v[hi]/v[lo]))
    print('maximum crude unbalanced pair tail',max(v['tail']))
    return names,v
def assess(source,root):
    rec=[]
    for group in ['stress','fresh','target']:
        names,v=load(source,root,group)
        for epsilon in [.01,.005,.02]:
            actual=v['MRT']<(1-epsilon)*v['best']
            sparse=v['MRT']<(1-epsilon)*v['sparse']
            for k in ['energy','moment','P0','P2','P4','P8','predict','MRT']:
                for bound in ['cap','sparse']:
                    warn=v[k]<(1-epsilon)*v[bound]
                    miss=actual&(~warn)
                    rec.append(dict(group=group,epsilon=epsilon,lower=k,upper=bound,
                        n=len(actual),alerts=int(warn.sum()),observed=int(actual.sum()),caught=int((actual&warn).sum()),
                        sparse=int(sparse.sum()),sparseCaught=int((sparse&warn).sum()),
                        silent_worst_pct=float(max(100*(1-v['MRT'][~warn]/v['best'][~warn]),default=0))))
            if epsilon==.01:
                if group=='target':
                    print('case name, observed loss, sparse loss, unflagged-based lower metric/sparse-cap comparison')
                    for i,n in enumerate(names):print(n,'%.5f %.5f'%(100*(1-v['MRT'][i]/v['best'][i]),100*(1-v['MRT'][i]/v['sparse'][i])),*[int(v[k][i]<(1-epsilon)*v['cap'][i]) for k in ('energy','moment','P0','P2','P4','P8','predict')])
                if group=='stress':
                    print('Missed at P8',[(names[i],round(100*(1-v['MRT'][i]/v['best'][i]),4))for i in np.flatnonzero(actual&(v['P8']>=.99*v['sparse']))])
                    print('Missed at moment',[(names[i],round(100*(1-v['MRT'][i]/v['best'][i]),4))for i in np.flatnonzero(actual&(v['moment']>=.99*v['cap']))])
    write(root/'comparison.csv',rec)
    for r in rec:
        if r['epsilon']==.01 and r['group']=='stress':
            print(r['lower'],r['upper'],r['n'],r['alerts'],r['observed'],r['caught'],r['sparse'],r['sparseCaught'],'%.5f'%r['silent_worst_pct'])
if __name__=='__main__':
    base=Path(__file__).resolve().parent
    assess(Path(sys.argv[1])if len(sys.argv)>1 else base.parents[1],base)
