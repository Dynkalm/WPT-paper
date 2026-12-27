"""Lightweight integrity check for a clean source build. See README.md."""
from recommend import *
import subprocess
from fractions import Fraction as Q
from enclosure import D,direction,up,bounds_b
def main():
    if not __debug__:raise RuntimeError('assertions required')
    for s,x,ref,full in [('A12',-13.75,66.54924636,True),('W23',-17.25,10.48839610,False),('W23',-17.25,10.52381884,True)]:
        a=choose(shapes[s],x,full)
        assert min(a['u'])>=0 and abs(np.linalg.norm(a['u'])-1)<1e-12 and not a['certified']
        d=a['scores'][a['choice']]['dc_nW']
        assert abs(d-ref)<2e-7
        print(s,full,a['choice'],round(d,7))
    for name,n in [('bank',9696),('uniform',9696),('assessment',422),('status',422),('limits',6),('certified',12),
                   ('pilot',74),('fresh_mrt',384),('replayed',259),('guard',6),('structure',6)]:
        assert len(read(name+'.csv'))==n
    assert sum(r['new_bound']!='open' for r in read('pilot.csv'))==65
    assert sum(int(r['mrt_verified']) for r in read('fresh_mrt.csv'))==237
    assert all(int(r['verified'])==1 for r in read('replayed.csv'))
    assert all(int(r['peakLip_R'])<10**8 for r in read('certified.csv'))
    assert all(float(r['guard_loss_floor_pct'])>0 for r in read('guard.csv'))
    assert [int(r['cases_over_1']) for r in read('summary.csv')[:5]]==[39,8,2,0,0]
    # One small independent replay of ID 1 against its recorded cap.
    r=read('assessment.csv')[384];s=read('status.csv')[384];old=read('open.csv')[0]
    assert r['id']==s['id']==old['id']=='1'
    B,b=bounds_b(old)
    v,w=direction([r['method'+str(i+1)] for i in J])
    c=int(s['cap_D']);ex=math.frexp(c/D)[1]-52
    num=int(Q(c-1,D)/Q(2)**ex)
    line=['audit',49,700,num,ex]+[up(x*2**40,D) for x in b]+[x*2**40//D for x in v]+[up(x*2**40,D)for x in w]
    proc=subprocess.run([str(HERE/('outward.exe' if os.name=='nt' else 'outward'))],
                        input=' '.join(map(str,line))+'\n',capture_output=True,text=True,check=True)
    assert 'audit,1,' in proc.stdout,proc.stdout
    print('Outward threshold replay',proc.stdout.splitlines()[-1])
    print('Interface, file counts and example outputs passed.')
if __name__=='__main__':main()
