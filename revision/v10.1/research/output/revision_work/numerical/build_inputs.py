"""Rebuild compact standalone input file from archived WPT project tables."""
from robustness import *
data=HERE.parents[1]/'synthesis_build'/'data'
shapes=read(HERE.parents[1]/'mrt_recovery'/'shapes.csv')
r={rec['shape']:np.array([float(rec[f'raw{j+1}']) for j in J]) for rec in shapes}
endpoints=read(HERE.parents[1]/'mrt_recovery'/'endpoints.csv')
B=read(data/'B_power_fractions.csv')
uB=np.sqrt(np.array([[float(rec[s+'_pct']) for rec in B] for s in ['MRT','pair']])/100)
out=[]
def row(tag,b,u):
    rec={'case':tag,**{f'b{j}':b[j] for j in J}}
    for i,s in enumerate(['MRT','pair']):
        for j in J:rec[s+str(j)]=u[i,j]
    out.append(rec)
rB=np.where(J%5==0,1.,.543)
row('B2.0',2*rB,uB)
b=2.1*rB
init=[rB/np.linalg.norm(rB),np.isin(J,[0,5])/np.sqrt(2)]
u=np.array([solve(b,z)[0] for z in init])
print(eval_env(b*u))
if abs(eval_env(b*u)[1]-68.452)>.001:
    # Continue from x=2 if initialization used for saved trajectories differs.
    u=np.array([solve(b,z)[0] for z in uB])
assert np.max(abs(eval_env(b*u)-[70.012,68.452]))<.001
row('B2.1',b,u)
for tag in ['A12','W23','W22','A03','W16','W17']:
    p=[next(z for z in endpoints if z['shape']==tag and z['start']==s) for s in ['MRT','pair']]
    x=math.sqrt(2*Rs*10**(float(p[0]['dbm'])/10-3))/Vd
    b=x*r[tag]/r[tag].max()
    u=np.array([[float(z[f'u{j+1}']) for j in J] for z in p])
    assert np.max(abs(eval_env(b*u)-np.array([float(z['dc_nW']) for z in p])))<1e-8
    row(tag,b,u)
save('inputs.csv',out)
