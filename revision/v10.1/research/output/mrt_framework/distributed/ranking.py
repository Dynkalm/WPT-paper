"""Optional numerical challenge bank. Needs recovery.py and compiled engine from Report 4."""
from combs import *
def run(b,name):
    starts=[('MRT',b),('uniform',np.ones(16))]
    starts.extend((f'single_{i}',I[i])for i in J)
    for i,j in itertools.combinations(J,2):
        for k in [0,1]:
            starts.append((f'pair_{i}_{j}_dense{k}',unit(I[i]+I[j])+k*.001))
    rng=np.random.default_rng(772934)
    starts.extend((f'random_{k}',abs(rng.normal(size=16)))for k in range(50))
    rows=[]
    for tag,seed in starts:
        u,v=solve(b,seed,grid=256,tol=1e-10,cap=30000)
        info=diagnostics(b,u)
        rows.append(dict(start=tag,dc_nW=info['dc_nW'],resid=info['resid'],rho=info['rho'],effective=1/sum(u**4),c2=sum(sorted(u*u)[-2:]),steps=int(v[3]),**fields(u)))
    with open(name+'_bank.csv','w',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    peak=max(r['dc_nW'] for r in rows)
    print(name,'peak',peak,'MRT',rows[0]['dc_nW'],'pair',rows[19]['dc_nW'],'n',len(rows),'resid',max(r['resid'] for r in rows))
    for prefix in ['pair','random','uniform']:
        rr=[r for r in rows if r['start'].startswith(prefix)]
        print(prefix,sum(r['dc_nW']>peak-1e-8 for r in rr),len(rr))
if __name__=='__main__':
    run(np.array([130,130,65]+[91]*10+[65,130,130])/100,'edge')
    run(np.array([1300,1299,650]+[910]*10+[650,1298,1297])/1000,'edge_distinct')
