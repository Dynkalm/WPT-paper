"""Power and gain-order checks. Only the three points with separate JSON proofs are certified."""
from recovery import *
def study(x,leaders):
    b=x*np.array([1 if j in leaders else .543 for j in J])
    w=dict(x=x,leaders='-'.join(map(str,leaders)),dbm=10*math.log10(10*V*V*x*x),max_peak=V*np.linalg.norm(b))
    for tag,z in [('raw',b),('MRT',b),('pair',unit(I[0]+I[5])+.001)]:
        u,s=solve(b,z,grid=256,tol=1e-12,cap=0 if tag=='raw' else 60000)
        a=diagnostics(b,u)
        w.update({tag+'_'+k:v for k,v in a.items()})
        w[tag+'_neff']=1/sum(u**4)
        w[tag+'_c2']=sum(sorted(u**2)[-2:])
        w.update(fields(u,tag+'_u'))
    w['pair_advantage_pct']=loss(w['MRT_dc_nW'],w['pair_dc_nW'])
    return w
if __name__=='__main__':
    rows=[study(i/1000,(0,5,10,15))for i in range(1960,2101,2)]
    rows.append(study(2.,(0,5,11,15)))
    write('sensitivity.csv',rows)
    print('max numerical residual',max(max(r['MRT_resid'],r['pair_resid']) for r in rows))
    print('largest tangent ratio',max(max(r['MRT_rho'],r['pair_rho']) for r in rows))
    print('observed stronger pair at x', [r['x'] for r in rows if r['pair_advantage_pct']>1e-5])
