"""Join evidence by input key and check each denominator quoted in the report."""
from bounds import *
from recovery import solve, vector, diagnostics,loss
from decimal import Decimal as R,getcontext
getcontext().prec=85
def inverse(f):
    x,y=dc_interval(f)
    def val(t):return (R(D)+R('3.394125')*t)*(R(t)/D).exp()
    assert val(x)<=f<=val(y)
    return x,y
def check_limits():
    rows=[]
    for r in read('limits.csv'):
        B=max(gain(r['shape'],float(r['dbm'])))+2
        # Upper single-tone Bessel series. x<6, n>=41 tail <=2*9^41/(41!)^2.
        assert B<6*10**40 and 2*D*9**41<math.factorial(41)**2
        s=t=D
        for n in range(1,41):
            t=up(t*B*B,4*10**80*n*n);s+=t
        tone=s+1
        p=inverse(int(r['pair_lower_F_D']))[0]
        m=inverse(int(r['mrt_upper_F_D']))[1]
        a=max(m,inverse(tone)[1])
        assert a<p and p==int(r['pair_y_lower_D']) and m==int(r['mrt_y_upper_D'])
        cut=10000000*(p*p-a*a)//(p*p)
        rows.append(dict(shape=r['shape'],dbm=r['dbm'],mrt_loss_floor_pct=r['loss_floor_pct'],
                         tone_upper_F_D=tone,guard_loss_floor_pct=f'{cut//100000}.{cut%100000:05d}'))
    write('guard.csv',rows)
def pilot(status):
    new={r['id']:r for r in status if r['group']=='open'}
    saved={r['id']:r for r in read('prior/inputs.csv')}
    p=read('prior/results.csv')
    assert len(p)==len(saved)==74 and len(new)==30 and len(set(r['id']for r in p))==74
    for r in read('open.csv'):
        assert all(saved[r['id']][k]==r[k] for k in saved[r['id']])
    assert set(new)=={r['id'] for r in p if r['optimized']=='open'}
    for r in p:
        i=r['id'];a=new.get(i,{})
        r['new_bound']='prior' if i not in new else ('verified' if a['saved_verified']=='1' else 'open')
        if r['new_bound']=='verified':
            y=inverse(int(a['saved_lower_D']))[0]
            z=inverse(int(a['cap_D']))[1]
            assert within(y,z)
            r['updated_max_loss_pct']=pct(y,z)
        else:r['updated_max_loss_pct']=r['optimized_max_loss_pct']
    print('pilot',sum(r['new_bound']!='open' for r in p),'open IDs',[r['id'] for r in p if r['new_bound']=='open'])
    write('pilot.csv',p)
def general(status):
    rays=[]
    for s,r in zip(status,read('assessment.csv'),strict=True):
        if s['group']!='fresh':continue
        b=vector(r,'b')
        # Re-solve at 256 samples. Test this MRT waveform directly against the cap.
        u,info=solve(b,b,grid=256,cap=60000,tol=2e-11)
        d=diagnostics(b,u)
        assert d['resid']<1e-7
        B=[int(Q(r['b'+str(j+1)])*D) for j in J]
        v,w=direction(u.tolist())
        f=feasible_lower(B,v)
        passed=s['verified']=='1' and within(inverse(f)[0],inverse(int(s['cap_D']))[1])
        rays.append(dict(shape=r['shape'],dbm=r['dbm'],key=s['key'],res=d['resid'],dc_nW=d['dc_nW'],
                         peak_V=d['peak_V'],loss_pct=loss(d['dc_nW'],max(d['dc_nW'],float(r['best_dc_nW']))),
                         lower_D=f,mrt_verified=int(passed),**fields(u)))
    write('fresh_mrt.csv',rays)
    print('fresh MRT',sum(r['mrt_verified'] for r in rays),'peak >1',sum(r['peak_V']>1 for r in rays),
          'max loss pct',max(r['loss_pct'] for r in rays),'max res',max(r['res'] for r in rays))
def populations():
    bank=read('bank.csv');u=read('uniform.csv')
    assert len(bank)==len(u)==9696 and len({(r['link'],r['dbm']) for r in bank})==9696
    assert all((r['link'],r['dbm'])==(s['link'],s['dbm']) for r,s in zip(bank,u))
    assert max(float(r['bank_change']) for r in u)<1e-8
    rows=[]
    for source,keys in [(bank,['loss_one','loss_two','loss_three','loss_short','loss_rich']),(u,['M_loss','U_loss','MU_loss'])]:
        for k in keys:
            values=[float(r[k]) for r in source]
            entry=dict(metric=k,maximum_pct=max(values))
            for t in [1e-5,.1,1]:
                bad=[r['link'] for r in source if float(r[k])>t]
                entry['cases_over_'+str(t)]=len(bad)
                entry['links_over_'+str(t)]=len(set(bad))
            rows.append(entry)
    write('summary.csv',rows)
    print('uniform max absolute gap difference',max(abs(float(r['M_loss'])-float(r['U_loss'])) for r in u))
    print('SCP cap hits',sum(int(r['MRT_steps'])==60000 for r in u),sum(int(r['uniform_steps'])==60000 for r in u))
    print('stress 130-start caps',sum(int(r['caps']) for r in bank))
    for k in ['base','short','full']:
        print(k,[(j,np.median([float(r[k+j])for r in read('benchmark.csv')]))for j in ['_us','_calls']])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions must be enabled')
    assert 47**197*198*10**40<34*math.factorial(197)*(198-47)
    assert 198*47**198*39600*10**36<4**99*math.factorial(99)**2*(39600-47**2)
    check_limits()
    rows=read('status.csv')
    pilot(rows);populations();general(rows)
