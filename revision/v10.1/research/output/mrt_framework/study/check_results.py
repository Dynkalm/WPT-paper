"""Fast checks of saved evidence. To regenerate enclosures use the README commands."""
import json,csv,statistics
from collections import Counter
from pathlib import Path
from fractions import Fraction as Q
from math import factorial
def read(path):
    with open(path) as f:return list(csv.DictReader(f))
def get(path):return json.loads(Path(path+'.json').read_text())
def check():
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    u=read('uniqueness/long.csv');e=read('uniqueness/entry.csv')
    assert len(u)==458 and len(e)==174
    assert all(r['unique']=='1' and r['entry'] in ('0','1') for r in e)
    assert all(r['entry']=='1' for r in e if r['key'].startswith('fresh'))
    for pre,n,w,upper in [('old',74,38,30),('fresh',384,144,144)]:
        v=[r for r in u if r['key'].startswith(pre)]
        assert len(v)==n and sum(int(r['unique'])for r in v)==w
        a=[r for r in e if r['key'].startswith(pre)]
        assert len(a)==upper
        for r in a:
            assert next(s for s in v if s['key']==r['key'])['unique']=='1'
            if pre=='fresh':assert float(r['IPR_upper'])<.2
    a=[r for r in read('upper.csv') if r['key'].startswith('fresh')]
    assert len(a)==144 and sum(float(r['max_peak'])<1 for r in a)==135
    assert [statistics.median(int(r[t+'_steps']) for r in a) for t in ('MRT','uniform')]==[7,8]
    assert sum(int(r['MRT_steps'])<int(r['uniform_steps'])for r in a)==93
    assert sum(float(r['raw_MRT_loss_pct'])>1 for r in a)==3
    B=get('basins')['B']
    assert B['loss_min_1e8_pct']>122030000
    assert get('reverse')['pair_loss_floor_pct_1e8']>222880000
    assert get('edge_distinct')['gap_percent_floor_1e8']>35489000
    assert get('anchor')['loss_pct_1e8']>63742000
    z=get('permuted')
    assert sum((i-j)**2 for i,j in zip(z['MRT']['u_D'],z['pair']['u_D']))<4*10**60
    # Every final one- or two-tone allocation in B is below 41.244 nW.
    from verify import D,bracket
    from certify import power
    upper=sum(Q(1,factorial(k)) for k in range(32))+Q(2,factorial(32))+Q(2*6**197,factorial(197))
    assert power(bracket(int(upper*D)+1)[1])<Q('41.244')
    assert B['MRT']['nW_low_1e8']>int(52.40901*1e8)
    runs=read('outcomes.csv')
    assert len(runs)==30860 and sum(r['steps']=='8000'for r in runs)==279
    for tag,x,y in [('dense',84,36),('random',8,24)]:
        assert Counter(round(float(r['nW']),4) for r in runs if r['name']=='B' and r['seed']==tag)=={53.0565:x,52.409:y}
    p=read('policies.csv')
    assert len(p)==100
    for k,n in [('guard',54),('gain1',98),('anchor',99),('score6',99),('gain6',100),('dense',100),('sparse',100)]:
        assert sum(float(r[k])<=1e-5 for r in p)==n
    q=read('audit.csv')
    assert len(q)==100 and max(abs(float(r['direct_gap_pct'])) for r in q)<8e-11
    assert max(float(r['direct_resid']) for r in q)<1.01e-11
    f=read('faces.csv')
    assert [sum(int(r[k])for r in f)for k in ('rawMRT','retained')]==[2672,2873]
    print('PASS: proof ledgers, power controls, numerical bank, sparse pruning, and direct RF checks')
if __name__=='__main__':check()
