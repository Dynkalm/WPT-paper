"""Recheck the link-15 reversal, key comparisons and passband scores.
Run from an unpacked copy. Inputs must sit in the sibling study directories.
The passband check is independent floating-point verification, not a proof."""
from pathlib import Path
import numpy as np, csv, sys, math, statistics
from fractions import Fraction as Q
ROOT=Path(__file__).resolve().parent
sys.path[:0]=[str(ROOT/'leader'),str(ROOT/'certificate')]
import band,points,verify as v
def read(p):
    with (ROOT/p).open(encoding='utf-8-sig')as f:return list(csv.DictReader(f))
def write(p,rows):
    with (ROOT/p).open('w',newline='')as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def key(r):return int(r.get('link',r.get('profile',0))),Q(r['dbm'])
def nw(F):
    y=0
    for _ in range(18):
        y+=(math.log(F)-y-math.log1p(3.394125*y))/(1+3.394125/(1+3.394125*y))
    return (.027153*y)**2*625000
def chan(h,p):
    x=10*10**((float(p)-30)/20)/.027153
    return np.array([float(t/max(h))*x for t in h])
def unit(a):return a/np.linalg.norm(a)
def RF(b,u,C):
    z=np.exp((b*u)@C)
    return nw(z.mean()),unit(b*(C@z))
def main():
    assert __debug__
    assert 2*v.N<197 and v.D*64*8**(2*v.N-1)*(2*v.N)<math.factorial(2*v.N-1)*(2*v.N-8)
    links={int(r['link']):[Q(r['h'+str(j)]) for j in range(1,17)] for r in read('certificate/stress_links.csv')}
    qrows={r['shape']:[Q(r['q'+str(j)])for j in range(16)]for r in read('leader/ordered.csv')}
    for n,h in links.items():assert qrows['S'+str(n)]==[(a/max(h))**2 for a in h]
    q=qrows['S15'];p='-10.5'
    z=points.point('S15',q,p)
    assert z['off_power_pct']>=.193 and z['floor_pct']>3.555
    # Leader and a single exact step from the normalized channel.
    b=v.b_bounds(links[15],p)
    r=v.norm_bounds(*b)
    a=v.norm_bounds(v.jet(b[0],r[0],False,False)[1],v.jet(b[1],r[1],True,False)[1])
    yl=v.voltage(v.jet(b[0],a[0],False,False)[0])[0]
    lo=v.floor6(v.nw(yl))
    loss=v.floor6(100*(1-Q(str(z['leader_nW_hi']))/Q(str(lo))))
    assert lo>=262.773515 and loss>=6.20313
    print('S15 at -10.5 dBm. Leader <=',z['leader_nW_hi'],'nW. First MRT step >=',lo,'nW. Loss >=',loss,'%')
    print('Start within',z['off_power_pct'],'percent off-leader power tends to that leader.')
    write('reversal.csv',[dict(**z,first_mrt_step_nW_lo=lo,loss_vs_step_pct_lo=loss)])
    # Validate each band's lower score and local-stability margin separately.
    bands=read('leader/bands.csv')
    for d in bands:
        qa=qrows[d['shape']];i=qa.index(1)
        l,r=Q(d['x_L']),Q(d['x_R']);assert 0<l<r
        assert band.warning(band.candidate(qa,16,int(d['w'])),l*l,Q(d['eps_pct'])/100)
        assert band.trap(qa,i,r*r,r*r,Q(0))
    print('Checked',len(bands),'continuous loss intervals.')
    bank=read('../mrt_recovery/bank.csv')
    m={key(r):r for r in bank};bad={k for k,r in m.items() if Q(r['loss_one'])>1}
    tone={(int(r['shape'][1:]),Q(r['dbm'])) for r in read('leader/points.csv') if r['shape'].startswith('S') and Q(r['floor_pct'])>1}
    good={key(r)for r in read('bounds/fine.csv') if int(r['refined'])}
    assert len(m)==9696 and len(bad)==39 and len(tone)==58 and len(good)==711
    assert not bad&tone and not good&(bad|tone)
    print('Certified leader hazards',len(tone),'on',len({i for i,p in tone}),'links. Overlap with observed MRT misses',len(bad&tone))
    print('Links with both kinds of hazard at different powers:',sorted({i for i,p in bad}&{i for i,p in tone}))
    nlist=read('certificate/proof_sweep.csv')
    proven={key(r)for r in nlist if r['prefix']=='16'}
    assert len(proven)==12 and proven<=bad
    assert len({i for i,p in proven})==7
    print('Certified MRT alarms at step 16',len(proven),'of',len(bad),'observed misses.')
    assert len([r for r in bank if Q(r['MRT'])<Q('.99')*Q(r['split'])])==37
    # Relative to the multistart reference. These comparisons are numerical.
    for fields,expected in [(('MRT',),39),(('MRT','tone'),8),(('MRT','tone','split'),2),
                            (('MRT','tone','split','eight'),0)]:
        loss=[100*(1-max(float(row[t]) for t in fields)/float(row['best_nW'])) for row in bank]
        count=sum(v>1 for v in loss)
        assert count==expected
        print('Keep best of', fields, 'over 1%:', count,'worst observed %',round(max(loss),6))
    # The page-one example uses a fixed radius. Verify the allowed improvement.
    b=v.b_bounds(links[15],'-11')
    u=v.norm_bounds(*b)
    for _ in range(6):
        u=v.norm_bounds(v.jet(b[0],u[0],False,False)[1],v.jet(b[1],u[1],True,False)[1])
    low=v.jet(b[0],u[0],False,True)
    cap=v.wall(b,u,low,v.jet(b[1],u[1],True,True),Q('.06'))
    now=v.nw(v.voltage(low[0])[0])
    later=v.nw(v.voltage(cap['upper'])[1])
    assert now>=Q('191.5988') and later<=Q('191.668975') and later-now<Q('.071')
    print('S15 step 6 lower and future upper (nW)',v.floor6(now),v.ceil6(later))
    assert len(read('warnings/stress_integer.csv'))==2599
    for group in ['stress','fresh']:
        rows=read('warnings/'+group+'_timing.csv')
        print('Median microseconds',group,{k:statistics.median(float(r[k])for r in rows)for k in ['screen_us','pair_us','gated_us','mrt_us']})
    # A separate direct-RF grid used only as a numerical cross-check.
    n=65537
    C=np.cos((1457+np.arange(16))[:,None]*((np.arange(n)+.375)*2*np.pi/n))
    checks=[]
    for r in nlist:
        i,p=key(r);b=chan(links[i],p);u=unit(b)
        rival=np.eye(16)[b.argmax()]
        pw=RF(b,rival,C)[0]
        k=int(r['prefix'])
        for _ in range(k):_,u=RF(b,u,C)
        now=RF(b,u,C)[0]
        assert now<=float(r['cap_nW_upper'])+1e-9 and pw>=float(r['witness_nW_lower'])-1e-9
        checks.append(dict(profile=i,dbm=float(p),step=k,RF_nW=now,RF_tone=pw))
    write('rf_recheck.csv',checks)
    for i,p in tone:
        b=chan(links[i],p)
        e=np.eye(16)[b.argmax()]
        a=b.copy();a[b.argmax()]*=2
        pw=max(RF(b,unit(w),C)[0] for w in [a,b])
        assert RF(b,e,C)[0]<.99*pw
    print('Independent direct-RF numerical checks passed for all 14 prefix records and all 58 fine-grid leader hazards.')
if __name__=='__main__':main()
