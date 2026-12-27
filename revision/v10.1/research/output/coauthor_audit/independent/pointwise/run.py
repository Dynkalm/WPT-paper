"""Replay exact uniqueness checks from nominal b_i². Run after compiling unique.cpp."""
import csv,math,sys,io,subprocess,os
from fractions import Fraction as Q
from pathlib import Path
here=Path(__file__).resolve().parent
N=16
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
def write(p,rows):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,rows[0].keys());w.writeheader();w.writerows(rows)
def dyadic(x):
    return math.isqrt(x.numerator*2**84//x.denominator)
def run():
    extended='extended' in sys.argv
    stem='long' if extended else 'unique'
    if 'both' in sys.argv:stem='both'
    if 'entry' in sys.argv:stem='entry'
    rows=read(here/'cases.csv')
    if stem in ('both','entry'):rows=[r for r in rows if r['level'] in ('-5','-3','0')]
    def encode(r):
        a=[dyadic(Q(r['q'+str(j)])) for j in range(N)]
        return ' '.join([r['key'],*map(str,a),*map(str,[z+1 for z in a])])+'\n'
    s=''.join(map(encode,rows))
    import tempfile
    with tempfile.TemporaryFile('w+t') as f:
        f.write(s);f.seek(0)
        t=subprocess.run([str(here/(stem+'.exe' if os.name=='nt' else stem))],stdin=f,capture_output=True,text=True,timeout=600)
    if t.returncode:print(t.stderr,t.stdout[-300:]);raise RuntimeError(t.returncode)
    res=list(csv.DictReader(io.StringIO(t.stdout)))
    output=[]
    for a,b in zip(rows,res,strict=True):
        assert a['key']==b['key']
        output.append(dict(name=a['name'],level=a['level'],**b))
    write(here/('uniqueness.csv' if stem=='unique' else stem+'.csv'),output)
    for group in ('old','fresh'):
        selected=[r for r in output if r['key'].startswith(group)]
        for level in list(dict.fromkeys(r['level'] for r in selected))+['all']:
            rr=[r for r in selected if level in (r['level'],'all')]
            ok=[r for r in rr if r['unique']=='1']
            broad=[r for r in ok if float(r['IPR_upper'])<1/3 and float(r['C2_upper'])<.8]
            print(group,level,len(rr),len(ok),len(broad),sum(float(r['IPR_upper'])<.25 for r in ok))
if __name__=='__main__':
    run()
