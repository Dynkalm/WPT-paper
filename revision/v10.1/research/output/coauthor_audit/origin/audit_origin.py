"""Independent summary of historical and physical WPT results.
Run with Python 3.10+, NumPy, and openpyxl. No solver is invoked here.
Pass workspace path as argument 1 if this folder has been moved.
"""
from pathlib import Path
from collections import Counter,defaultdict
import sys,csv,math,statistics
import numpy as np
import openpyxl

here = Path(__file__).resolve().parent
root = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else here.parents[2]
base = root/'WPT-paper/baseline'
study = root/'WPT-paper/revision/physical-regime/results'
old = root/'output/mrt_global'
updated = root/'output/mrt_recovery'
if not __debug__:raise RuntimeError("Keep assertions enabled")
def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def vals(row,col):
    return np.array([float(row[col+str(i)]) for i in range(1,17)])
def add(x): return sum(x)
def rates(rows,column):return sum(int(r[column]) for r in rows)
def report(*parts):print(*parts,flush=True)
ad=read(base/'adversarial_raw_runs_multisolver_corrected.csv')
summary=read(base/'adversarial_solver_channel_summary_corrected.csv')
best={(r['channel'],r['solver']):float(r['best_obj_found']) for r in summary}
sparse=set(('unit_basis','two_channel','worst_1','worst_2','worst_4','worst_8'))
assert len(ad)==10020
for s in ('SCP_QCLP','PGA','SQP'):
    r=[a for a in ad if a['solver']==s]
    group=defaultdict(list)
    for a in r:
        if not int(a['same_as_mrt']):group[(a['channel'],a['basin_id'])].append(a)
    labels=Counter()
    for (c,key),rows in group.items():
        gap=1-max(float(a['final_obj']) for a in rows)/best[c,s]
        letters=any(a['family'] not in sparse for a in rows)
        labels['nonsparse' if letters else 'sparse',('kept' if gap>0.01 else 'filtered')]+=1
        if letters and gap<=.01 and s=='SQP':
            assert len(rows)==1 and float(rows[0]['pg_norm'])>1
    report(s,len(r),'MRT class',rates(r,'same_as_mrt'),'stationarity',rates(r,'stationarity_pass'),dict(labels))
cross=read(base/'sqp_basin_crosssolver_test_corrected.csv')
report("Transfer",len(cross),rates(cross,'scp_converged_to_mrt'),rates(cross,'pga_converged_to_mrt'),"PGA stationarity",rates(cross,'pga_stationarity_pass'))
wb=openpyxl.load_workbook(base/'H_fulldata_expt.xlsx',read_only=True,data_only=True)
H=np.array(list(wb.active.values),float)
assert H.shape==(36,16) and np.all(H>0)
raw={r["id"]:r for r in read(study/'cases.csv')}
S=0
for r in raw.values():
    h=vals(r,'h')
    q=vals(r,'raw')
    if r["shape"][0]=='W':assert np.allclose(q,H[int(r['shape'][1:])-1],rtol=2e-14,atol=1e-17)
    pt=float(r['PT'])
    if r["mode"]=='controlled':
        assert abs(10*math.log10(1000*pt*max(h)**2)-float(r['level']))<1e-11
        assert np.max(abs(h/max(h)-q/max(q)))<1e-13
    else:
        assert np.all(q==h) and abs(float(r['level'])/1000-pt)<1e-12
    S=max(S,10*math.sqrt(pt)*np.linalg.norm(h)/.027153)
report("Workbook magnitude range",H.min(),H.max(),"normalization gain range in dB",(-20*np.log10(H.max(axis=1))).min(),(-20*np.log10(H.max(axis=1))).max())
report("Maximum exponent",S,"Bessel log ratio",math.log(np.i0(S))/S)
h=read(study/'historical.csv')
report("Historical theorem, population and passes",[(name,len(a:=[r for r in h if r['cohort']==name]),rates(a,'pass95')) for name in sorted(set(r['cohort'] for r in h))])
returns=read(study/'endpoints.csv')
primary=[r for r in returns if r['phase']=='primary']
report("Primary PG+feasible and matched",len(primary),rates(primary,"stationary"),rates(primary,"matched"))
report("Feasible PG passes and matches by start")
for name in sorted(set(r['start'] for r in primary)):
    rows=[r for r in primary if r["start"]==name]
    report(name,rates(rows,'stationary'),rates(rows,'matched'),"KKT",sum(float(r['kkt'])<=1e-6 for r in rows))
report("Infeasible, zero, stationary inferior 1-active",sum(float(r['feas'])>1e-8 for r in primary),sum(np.all(vals(r,'u')==0) for r in primary),sum(r['active']=='1' and r['stationary']=='1' and r['matched']=='0' for r in primary))
# Separate lower vs upper evidence under the pilot's amplitude convention.
saved={r['id']:r for r in primary if r["start"]=="MRT" and r["solver"]=="SCP"}
design={r['id']:r for r in read(old/'inputs.csv')}
assert len(saved)==76 and len(design)==74 and set(saved)-set(design)=={'373','387'}
for key,r in design.items():
    assert all(raw[key][k]==r[k] for k in ('PT','pmax_W','shape','level'))
    assert np.all(vals(r,'h')==vals(raw[key],'h')) and np.all(vals(r,'u')==vals(saved[key],'u'))
report("74 saved rays agree with SCP and original inputs. Excluded ceilings",[(k,10*math.log10(float(raw[k]['pmax_W'])*1000)) for k in sorted(set(saved)-set(design))])
# Independent direct RF quadrature on the actual pilot and W13 returns. Uniform grid midpoint with 300011 samples.
# This avoids aliasing through degree 196 (196 * 1472 < 300011).
Q=300011
k=np.arange(1457,1473)[None,:]
C=np.cos(2*np.pi*((np.arange(Q)[:,None]+.5)*k % Q)/Q)
errors=np.zeros(5)
allrows=returns+read(study/'witness.csv')
for offset in range(0,len(allrows),12):
    r=allrows[offset:offset+12]
    b=np.array([10*math.sqrt(float(raw[row['id']]['PT']))*vals(raw[row['id']],'h')/.027153 for row in r])
    u=np.array([vals(row,'u') for row in r])
    x=(b*u)@C.T
    rf=np.einsum('ij,ij->i',x,x)*.027153**2/(50*Q)
    expx=np.exp(x)
    L=np.log(expx.mean(axis=1))
    g=(expx@C)*b/(expx.sum(axis=1)*np.log(np.i0(b.max(axis=1))))[:,None]
    d=np.maximum(0.,u+g)
    pg=np.linalg.norm(d/np.maximum(np.linalg.norm(d,axis=1),1.)[:,None]-u,axis=1)
    v=np.array([float(z['dc_V']) for z in r])
    Vgap=np.abs(v/.027153+np.log1p(v/.008)-L)
    metrics=(L,rf,pg,v*v/1600)
    errors=np.maximum(errors,[max(abs(m-np.array([float(z[key])for z in r]))) for m,key in zip(metrics,['L','rf_W','pg','dc_W'])]+[Vgap.max()])
report("Independent RF check, Q=300011, rows",len(allrows),"max absolute errors [L, RF W, PG, DC W, inverse]",errors)
assert errors.max()<1e-10
# Check a fresh solver rerun if available.
folder=here/'scratch'/'rematlab'
if (folder/'endpoints.csv').exists():
    replay=read(folder/'endpoints.csv')
    assert len(replay)==len(returns)
    for a,b in zip(returns,replay):
        assert all(a[k]==b[k] for k in ['id','run','phase','solver','start'])
    report("Fresh MATLAB rerun",len(replay),"stationary labels changed",sum(a['stationary']!=b['stationary'] for a,b in zip(returns,replay)),"matches changed",sum(a['matched']!=b['matched'] for a,b in zip(returns,replay)))
    report("Maximum fresh objective delta",max(abs(float(a['L'])-float(b['L'])) for a,b in zip(returns,replay)))
    report("Maximum fresh component delta",max(max(abs(vals(a,'u')-vals(b,'u'))) for a,b in zip(returns,replay)))

