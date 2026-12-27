"""Summarize saved solver returns from WPT-paper; this does not rerun the optimizers."""
from pathlib import Path
import csv, statistics as st, collections as co, math
D=Path(__file__).resolve().parent
root=D.parents[2]
def read(f):
 with (root/f).open(encoding='utf-8-sig') as fh: return list(csv.DictReader(fh))
def save(f,data):
 with (D/f).open('w',newline='') as fh:
  w=csv.DictWriter(fh, fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def stats(values):
 a=list(values);return [min(a),st.median(a),max(a)]
p=[r for r in read('output/synthesis_build/data/pilot_runs.csv') if r['phase']=='primary']
assert len(p)==1824
meta={r['id']:r for r in read('output/synthesis_build/data/pilot_summary.csv')}
info={(r['id'],r['run']):r for r in read('output/coauthor_audit/origin/scratch/rematlab/endpoints.csv') if r['phase']=='primary'}
pairs=[];failures=[]
for r in p:
 a=info[r['id'],r['run']]
 for k in ('solver','start','stationary','matched'): assert r[k]==a[k]
 for k in ('L','pg','feas','kkt'):assert abs(float(r[k])-float(a[k]))<1e-9
 if r['stationary']=='0':
  failures.append(dict(case_id=r['id'],run=r['run'],shape=meta[r['id']]['shape'],solver=r['solver'],start=r['start'],stop=a['stop'],feas=r['feas'],pg=r['pg'],kkt=r['kkt'],L=r['L'],bestL=a['bestL'],gap_L=a['gap'],dc_W=r['dc_W']))
assert len(failures)==6
save('failed_runs.csv',failures)
for solver in ('SCP','PGA','SQP'):
 S=[r for r in p if r['solver']==solver]
 print(solver,'pass/matches',sum(int(r['stationary']) for r in S),sum(int(r['matched']) for r in S))
 b=len(pairs)
 for i,c in meta.items():
  a,u=[next(r for r in S if r['id']==i and r['start']==s) for s in ('MRT','uniform')]
  assert a['stationary']==u['stationary']==a['matched']==u['matched']=='1'
  sel=max(float(r['kkt']) for r in (a,u))<=1e-6
  out=dict(case_id=i,shape=c['shape'],mode=c['mode'],level=c['level'],solver=solver,both_kkt_le_1e_6=int(sel))
  for r in [a,u]:
   for k in ('L','dc_W','iterations','nf','ng','seconds','feas','pg','kkt'):
    out[r['start']+'_'+k]=r[k]
  for k in ('L','dc_W','iterations','seconds'):
   out['MRT_minus_uniform_'+k]=float(a[k])-float(u[k])
  pairs.append(out)
 t=pairs[b:]
 for v in [t,[r for r in t if r['both_kkt_le_1e_6']]]:
  print(solver,len(v),'max_abs_Ldiff',max(abs(r['MRT_minus_uniform_L']) for r in v),'max_feas',max(float(r[s+'_feas']) for r in v for s in ('MRT','uniform')))
  for s in ('MRT','uniform'):
   print(s,'median ms',st.median(float(r[s+'_seconds'])*1e3 for r in v),'median iters',st.median(float(r[s+'_iterations']) for r in v),'KKT range',stats(float(r[s+'_kkt']) for r in v))
  print('paired median delta ms',st.median(r['MRT_minus_uniform_seconds']*1000 for r in v),'MRT faster',sum(r['MRT_minus_uniform_seconds']<0 for r in v))
assert len(pairs)==228
save('pilot_pairs.csv',pairs)
R=read('WPT-paper/baseline/adversarial_raw_runs_multisolver_corrected.csv')
counts=[]
for sol in ['SCP_QCLP','PGA','SQP']:
 S=[r for r in R if r['solver']==sol]
 print(sol,co.Counter(r['exitflag'] for r in S),'max iterations',max(int(r['iters']) for r in S))
 for flag,group in [('all',S),('PG_pass',[r for r in S if r['stationarity_pass']=='1']),('PG_fail',[r for r in S if r['stationarity_pass']=='0'])]+[('exit_'+f,[r for r in S if r['exitflag']==f]) for f in sorted(set(r['exitflag'] for r in S))]:
  print(flag,sum(int(r['same_as_mrt']) for r in group),len(group))
  counts.append(dict(solver=sol,subset=flag,agreed_with_MRT=sum(int(r['same_as_mrt']) for r in group),total=len(group)))
save('legacy_counts.csv',counts)
T=read('WPT-paper/baseline/sqp_basin_crosssolver_test_corrected.csv')
assert len(T)==28
for r in T:
 for s in ['scp','pga']:r[s+'_rel_obj_gap']=abs(float(r[s+'_final_obj'])/float(r['mrt_obj'])-1)
save('legacy_transfers.csv',T)
for k in ['rel_gap_from_best','scp_rel_obj_gap','pga_rel_obj_gap','pga_cosine_to_reference','pga_pg_norm','sqp_pg_norm','sqp_replay_relative_gap']:
 print(k,stats(float(r[k]) for r in T))
print(co.Counter(r['pga_stop_reason'] for r in T))

from pathlib import Path
import zlib,struct
import numpy as np
def mfile(f):
 d=f.read_bytes()
 if b'MATLAB 5' not in d[:20]: print(d[:20]);return
 o=128
 while o<len(d):
  typ,size=struct.unpack('<II',d[o:o+8])
  h=d[o+8:o+8+size]
  o+=8+size
  if typ==15:h=zlib.decompress(h)[8:]
  if len(h)<24: continue
  dim=struct.unpack('<I', h[20:24])[0]
  if dim>20 or dim%4: continue
  shape=struct.unpack('<'+'I'*(dim//4),h[24:24+dim])
  p=24+(dim+7)//8*8
  if len(h)<p+8:continue
  t,n=struct.unpack('<II',h[p:p+8])
  if t>65535:name=h[p+4:p+4+(t>>16)].decode();offset=p+8
  else:name=h[p+8:p+8+n].decode();offset=p+8+(n+7)//8*8
  if len(h)<offset+8:continue
  tt,sz=struct.unpack('<II', h[offset:offset+8])
  arr=np.frombuffer(h[offset+8:offset+8+sz],dtype='<d').reshape(shape,order='F') if tt==9 else None
  yield name,shape,arr

X={key:a for key,s,a in mfile(root/'WPT-paper/baseline/crosssolver_endpoints_corrected.mat')}
for solver in ('scp','pga','sqp'):
 y=X['S_'+solver]
 z=X['S_reference']
 distances=np.linalg.norm(y-z,axis=1)
 print('distance',solver,stats(distances), 'power',stats(np.linalg.norm(y,axis=1)**2))
 for r,d in zip(T,distances,strict=True):
  r[solver+'_distance']=float(d)
save('legacy_transfers.csv',T)
C=read('WPT-paper/revision/physical-regime/results/historical.csv')
summ=[]
for cohort in sorted({r['cohort'] for r in C}):
 t=[r for r in C if r['cohort']==cohort]
 summ.append(dict(legacy_cohort=cohort,count=len(t),P_T_W=t[0]['PT'],Q=t[0]['Q'],S_low=min(float(r['S']) for r in t),S_high=max(float(r['S']) for r in t),min_Phi_bound=min(float(r['minPhi']) for r in t),max_chi=max(float(r['chi']) for r in t),pass95=sum(int(r['pass95']) for r in t)))
save('legacy_certificates.csv',summ)
save('pilot_corrections.csv',[{k:v[k] for k in ['id','shape','mode','level','S','cosMRT','active','phiCV','peak_V']} for v in meta.values()])
