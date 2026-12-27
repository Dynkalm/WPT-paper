"""Build the standalone manuscript, including its diagram data."""
from pathlib import Path
import csv
d=Path(__file__).resolve().parent
def rows(f):
    with f.open(encoding="utf-8-sig")as h:return list(csv.DictReader(h))
src=(d/'../../pdf/WPT_optimization_landscape.tex').read_text(encoding='utf-8-sig')
header=src.split('\\begin{document}')[0].replace('editorial note for the reading order, page composition and audit references.','README for the reading order, page composition and audit references.')
header=header.replace('The Optimization Landscape of Rectenna-Aware Multisine Wireless Power Transfer','Predicting Consequential DC Loss in Multisine Wireless Power Transfer').replace('OPTIMIZATION LANDSCAPE OF RECTENNA-AWARE MULTISINE WPT','MULTISINE WPT     /     PREDICTING DC LOSS UNDER LOCAL OPTIMIZATION')
s=header+'\\begin{document}\n'+'\n'.join((d/f'p{i}.tex').read_text(encoding='utf-8-sig')for i in range(1,6))+'\n\\end{document}\n'
data=rows(d/'../certificate/reference.csv')
points=[]
for r in data:
    if r['link']=='15' and -11.5<=float(r['dbm'])<=-10.0:
        p=float(r['dbm'])
        a=float(r['MRT'])
        points.append((p,a))
assert len(points)==16
bank=rows(d/'../../mrt_recovery/bank.csv')
v=[(float(z['dbm']),float(z['MRT']),float(z['tone'])) for z in bank if z['link']=='15' and -11.5<=float(z['dbm'])<=-10]
assert len(v)==16
for key,j in [('LOCAL',1),('TONE',2)]:
    s=s.replace('@'+key+'@',' '.join('({:.4f},{:.4f})'.format(12+(r[0]+11.5)*52,9+(r[j]-145)*.185)for r in v))
s=s.replace('@DELTA@',' '.join('({:.4f},{:.4f})'.format(105+(r[0]+11.5)*44,21+1.6*100*(r[1]-r[2])/max(r[1],r[2]))for r in v))
stages=[]
for z in bank:
    if float(z['loss_one'])>1:stages.append((int(z['link']),float(z['dbm']),float(z['loss_one'])))
assert len(stages)==39
cert={(int(z['profile']),float(z['dbm'])) for z in rows(d/'../certificate/proof_sweep.csv')if z['prefix']=='16'}
assert len(cert)==12
markers=[]
for i,p,l in stages:
    style=r'\fill[black]' if (i,p)in cert else r'\draw[thin,fill=white]'
    markers.append(style+' ({:.4f},{:.4f}) circle(.81);'.format(12+(p+20)*9,9+7.6*(l-1)))
s=s.replace('@SCATTER@','\n'.join(markers))
(d/'WPT_predicting_DC_loss.tex').write_text(s,encoding='utf-8')
