"""Short consistency checks and independent numerical RF comparisons.
Run from this folder. The original interval proofs must be replayed separately.
"""
import csv, json, math, subprocess, sys
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
import numpy as np
if not __debug__:raise RuntimeError('Keep assertions enabled')
def table(p):
    with open(p) as f:return list(csv.DictReader(f))
def ledger(p):return {r['name']:r for r in table(p)}
def read(p):return json.loads(Path(p).read_text())
def db(x):return 10*math.log10(10*(.027153*x)**2)
subprocess.run([sys.executable,'-B','peak/audit.py'],check=True)
p=table('onset/passes.csv')
assert len(p)==498 and [sum(int(t[k]) for t in p)for k in ('closed','series')]==[11,38]
r=read('rf_events.json');sc=r['scale']
b,e,l=[[Q(t,sc) for t in z]for z in (r['birth']['root'][-1],r['exchange']['root'][-1],r['escape'])]
assert b[1]<Q('1.595')<e[0]<e[1]<Q('1.7')<l[0] and e[1]<Q(read('exclusion.json')['x'])
assert r['birth']['third'][1]<0<r['birth']['trans'][0] and r['exchange']['cross_deriv'][0]>0
steps=read('continuation.json')
assert len(steps)==93
for c in steps:
    assert c['third_upper']<0<c['trans_lower'] and c['Fbb_upper']<0 and c['lip']<sc
for c,d in zip(steps,steps[1:]):
    assert d['a']-c['a']==sc//1000
    assert max(abs(c[t]-d[t])for t in ('b','x'))+c['reach']<d['r']
for file,n,m in [('exclusion',84,4),('winner',53,2)]:
    v=read(file+'.json')
    assert sum(v['positive'].values())==n and len(v['patch'])==m
    assert sum(Q(y,4**int(k)) for k,y in v['positive'].items())+sum(Q(1,4**z)for a,t,z in v['patch'])==1
for key,bounds,q in zip(['birth','exchange','instability'],(b,e,l),table('fold/events.csv')):
    x=float(sum(bounds)/2);assert q['event']==key and x<float(q['x'])
    print(key,'full RF ceiling',round(db(x),9),'dBm, quartic',round(float(q['p_dBm']),9))
assert all(abs(v/sc-.13023777981232)<1e-12 for v in r['exchange']['z'])
sol=read('dynamics/starts.json');D=sol['D'];R=sol['R'];rad=sol['rad']
def gap(u,v):return sum((a-b)**2 for a,b in zip(u,v))
for name,c in sol['drives'].items():
    u,w,n=[c[k] for k in ('MRT','uniform','near')]
    assert gap(u['u_D'],w['u_D'])<4*rad**2
    assert gap(n['u_D'],[int(j==1)*D for j in range(16)])<4*rad**2
    assert n['leader_L_R']<R
    for v in c.values():
        assert v['L_R']<R and v['peakError_D']<rad
        assert (rad-v['displacement_D']-D//10**29)*R>v['L_R']*rad
    for t in (u,w):
        a,best=(t,n) if name=='1.595' else (n,t)
        assert a['nW_upper_e9']<best['nW_lower_e9']
        print(name,'loss floor (%)',a['loss_floor_e8_pct']/1e8)
prior=table('prior_B.csv')
for tag,lo,hi,total,high in [('random',0,16,16,0),('random',16,32,16,8),('dense',0,16,120,84)]:
    sub=[r for r in prior if r['seed']==tag and lo<=int(r['i'])<hi]
    assert len(sub)==total and sum(float(r['nW'])>53 for r in sub)==high
    assert all(min(abs(float(r['nW'])-v)for v in (52.409018,53.056478))<1e-5 for r in sub)
data=ledger('peak/shapes.csv');channels=ledger('channel_map.csv');jump=ledger('resonance.csv')
assert data.keys()==channels.keys()==jump.keys() and len(data)==68
assert {k for k,r in channels.items() if r['x_rival']}=={'W13','W36','Triplet','E'}
assert {k for k,r in jump.items() if r['status']=='quartic'}=={'W19','W36','H45'}
assert jump['Triplet']['status']=='cubic'
group=ledger('peak/uniform_summary.csv')
for k,t in channels.items():
    assert Q(t['x_joint'])==Q(group[k]['lower'])
    if t['x_rival']:assert Q(t['x_rival'])<Q(t['x_stable'])
    if t['x_unstable']:assert Q(t['x_stable'])<Q(t['x_unstable'])
# Independent direct RF quadrature for the three positive fourth derivatives.
# This is a sanity check. The sign proofs are in resonance.py.
J=np.arange(16)
C=np.cos(np.outer(1457+J,np.arange(131072)*2*np.pi/131072))
for k,r in jump.items():
    if r['status']!='quartic':continue
    s=np.array([float(Q(data[k]['r2_'+str(j)]))for j in J]);i=s.argmax()
    d=int(r['lag']);x=float(Q(r['low_x']));c=x*C[i];m=np.exp(c);m/=m.sum()
    V=np.where(abs(J-i)==d)[0];W=np.where(abs(J-i)==2*d)[0]
    P=x*np.sqrt(s)[:,None]*C;H=(P*m)@P.T-np.eye(16)*(c@m)
    eig,v=np.linalg.eigh(H[np.ix_(V,V)])
    Z=v[:,-1]@P[V];z=(P[W]@(Z**2*m))/2
    gain=-z@np.linalg.solve(H[np.ix_(W,W)],z)/2/x**4
    raw=m@(Z**4/24-c*Z**2/4+(c**2-c)/8)/x**4
    assert abs(eig[-1])<1e-9 and abs(raw+gain-float(r['approx_coeff']))<1e-8
    ray=np.array(list(map(int,r['received_ratios'].split())));y=float(Q(r['rival_x']))
    delta=np.mean(np.exp(y*ray@C/np.linalg.norm(ray/np.sqrt(s)))-np.exp(y*C[i]))
    assert y<x and delta>0
    print(k,'direct RF coefficient',raw+gain,'rival advantage',delta)
swap=table('order_check.csv')
assert swap[0]['low_x']==swap[1]['low_x'] and Q(swap[1]['coefficient_upper'])<0<Q(swap[0]['coefficient_lower'])
print('PASS. The ledgers agree. Full proof replay is a separate step in README.md.')
