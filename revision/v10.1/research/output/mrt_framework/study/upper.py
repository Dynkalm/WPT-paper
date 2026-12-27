"""Separate finite-solver comparison on the three high levels. Uses the same nominal inputs."""
from recovery import *
from fractions import Fraction as Q
if __name__=='__main__':
    out=[]
    for r in read('uniqueness/cases.csv'):
        if r['level'] not in ('-5','-3','0'):continue
        b=np.sqrt([float(Q(r['q'+str(i)])) for i in J])
        w=dict(key=r['key'],name=r['name'],level=r['level'],max_peak=V*np.linalg.norm(b))
        for name,z in [('MRT',b),('uniform',np.ones(16))]:
            u,s=solve(b,z,tol=1e-10,cap=10000,grid=256)
            w[name+'_steps']=int(s[3]);w[name+'_move']=s[1]
            w[name+'_nW']=diagnostics(b,u)['dc_nW']
            w[name+'_raw']=diagnostics(b,unit(z))['dc_nW']
        w['raw_MRT_loss_pct']=loss(w['MRT_raw'],w['MRT_nW'])
        w['signed_gap_pct']=loss(w['uniform_nW'],w['MRT_nW'])
        out.append(w)
    write('upper.csv',out)
    for prefix in ('fresh','old'):
        rows=[r for r in out if r['key'].startswith(prefix)]
        print(prefix,len(rows))
        for k in ('MRT_steps','uniform_steps','MRT_move','uniform_move','raw_MRT_loss_pct','signed_gap_pct'):
            a=np.array([r[k] for r in rows])
            print(k,a.min(),np.median(a),a.max(),(a>1).sum())
        print('fewer, tied, more',*[sum(np.sign(r['MRT_steps']-r['uniform_steps'])==i for r in rows) for i in (-1,0,1)])
