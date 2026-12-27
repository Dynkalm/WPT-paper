"""High-resolution follow-up on solver residuals. Original data remain untouched."""
from recovery import *
def verify(b,name,dbm,group,oldm,oldp,ref):
    info={}
    for k,x,original in [('MRT',b,oldm),('restart',pair(b)+.001,oldp)]:
        u,r=solve(b,x,cap=300000,tol=5e-12,grid=256)
        d=diagnostics(b,u)
        info.update({k+'_iters':int(r[3]),k+'_res':d['resid'],k+'_nW':d['dc_nW'],
                     k+'_change_pct':loss(float(original),d['dc_nW'])})
    return dict(group=group,name=name,dbm=dbm,**info,
                gap_pct=loss(info['MRT_nW'],max(float(ref),info['MRT_nW'],info['restart_nW'])))
if __name__=='__main__':
    out=[]
    for r in read('assessment.csv'):
        if max(float(r[k+'_resid'])for k in ('MRT','restart'))>1e-7:
            out.append(verify(vector(r,'b'),r['shape'],r['dbm'],r['group'],r['MRT_dc_nW'],r['restart_dc_nW'],r['best_dc_nW']))
    for r in read('neighborhoods.csv'):
        if float(r['res'])>1e-7:
            out.append(verify(vector(r,'b'),r['shape']+'_'+r['trial'],r['dbm'],'near',r['mrt'],r['restart'],r['restart']))
    for r in read('bank.csv'):
        if float(r['resid'])>1e-7:
            b=level(vector(read('stress_links.csv')[int(r['link'])],'h'),float(r['dbm']))
            out.append(verify(b,r['link'],r['dbm'],'bank',r['MRT'],r['restart'],r['best_nW']))
    write('polish.csv',out)
    for g in ('fresh','near','bank'):
        rows=[r for r in out if r['group']==g]
        print(g,len(rows),max(max(r['MRT_res'],r['restart_res']) for r in rows),max(abs(r['MRT_change_pct']) for r in rows),max(r['gap_pct'] for r in rows))
