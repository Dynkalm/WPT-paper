"""Dyadic interval replay of the continuous RF high-score test."""
from pathlib import Path
import os,csv,sys,subprocess,math,time
from fractions import Fraction as Q
from concurrent.futures import ThreadPoolExecutor
root=Path(__file__).resolve().parent
def read(p):
    with (root/p).open() as f:return list(csv.DictReader(f))
def write(p,rows):
    with (root/p).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def run(r):
    t=time.time();row=r['name']
    exe=stem+('.exe' if os.name=='nt' else '')
    a=[Q(r['r2_'+str(j)]) for j in range(16)]
    assert min(a)>0 and max(a)==1
    def point(x):return math.isqrt(x.numerator*144*(1<<84)//x.denominator)
    b=[point(x) for x in a]
    data=' '.join(map(str,b+[z+1 for z in b]))
    cells=[]
    with subprocess.Popen([str(root/exe)],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True) as p:
        def call(x,y):
            nonlocal data
            print(row,x,y,data,file=p.stdin,flush=True);data=''
            line=p.stdout.readline()
            assert line,(row,x,y)
            name,s,t,k,u,ip,ml=line.strip().split(',')
            assert name==row and x==float(s) and y==float(t)
            return dict(name=name,lo=x,hi=y,it=int(k),ratio=float(u),ipr=float(ip),min_amplitude=float(ml))
        x=12.;step=2.;calls=0
        while x>1:
            step=min(step,x-1)
            cell=call(x-step,x)
            calls+=1
            if cell['it']>0:
                cells.append(cell)
                x-=step
                if cell['ratio']<.35:step=min(2.,step*2)
            elif step<=1/64:break
            else:step/=2
        p.stdin.close()
        assert p.wait()==0
    y=math.sqrt(float(sum(a)))
    dbm=10*math.log10(10*.027153**2*x*x)
    info=dict(name=row,group=r['group'],lower=x,upper=12.,ceiling_dbm=dbm,S_lower=y*x,peak_at_start=.027153*x*y,
              cells=len(cells),calls=calls,max_bound=max((c['ratio']for c in cells),default=1e50))
    print('%s  x>=%.5f (%.3fdBm) %d cells %d calls %.2fs'%(row,x,dbm,len(cells),calls,time.time()-t),flush=True)
    return info,cells
if __name__=='__main__':
    stem='uniform' if '--uniform' in sys.argv else 'band'
    if '--uniform' in sys.argv:sys.argv.remove('--uniform')
    prefix='' if stem=='band' else stem+'_'
    rows={r['name']:r for r in read('shapes.csv')}
    todo=list(rows) if len(sys.argv)<2 else sys.argv[1:]
    summary=[];cells=[]
    with ThreadPoolExecutor(3) as ex:
        for a,b in ex.map(run,[rows[k]for k in todo]):
            summary.append(a);cells.extend(b)
            write(prefix+'summary.csv',summary)
            if cells:write(prefix+'cells.csv',cells)
