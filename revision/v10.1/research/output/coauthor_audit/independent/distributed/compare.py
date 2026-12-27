"""Compare policies against the highest observed modeled DC on each fixed input."""
from recovery import *
from collections import defaultdict
def main():
    x=defaultdict(list)
    for r in read('outcomes.csv'):x[r['name']].append(r)
    rows=[]
    for r,s in zip(read('inputs.csv'),read('best.csv'),strict=True):
        name=r['name'];assert name==s['name']
        b=vector(r,'b');t=int(b.argmax());a=x[name]
        ref=max(float(r['old_nW']),float(s['dc_nW']),float(s['bank']))
        base=max(float(y['nW']) for y in a[:2]);d=[z for z in a if z['seed']=='dense']
        p=[z for z in a if z['seed']=='sparse'];assert len(d)==len(p)==120
        def gap(z):return max(0,loss(z,ref))
        def ok(z):return gap(float(z['nW']))<=1e-5
        def add(z):return gap(max([base]+[float(y['nW'])for y in z]))
        q=dict(name=name,group=r['group'],ref=ref,MRT=gap(float(a[0]['nW'])),uniform=gap(float(a[2]['nW'])),guard=gap(base),
               dense=add(d),sparse=add(p),anchor=add([z for z in d if t in [int(z['i']),int(z['j'])]]))
        gain=sorted(d,key=lambda z:-b[int(z['i'])]*b[int(z['j'])])
        rank=sorted(d,key=lambda z:-float(z['score']))
        for k in (1,3,6,12):
            q['gain'+str(k)]=add(gain[:k]);q['score'+str(k)]=add(rank[:k])
        q.update(hits_d=sum(map(ok,d)),hits_s=sum(map(ok,p)),hits_random=sum(map(ok,a[243:275])),
                 hits_trip=sum(map(ok,a[275:])),hits_cap=sum(int(z['steps'])==8000 for z in a),
                 gain_winner=gain[0]['i']+'-'+gain[0]['j'],score_winner=rank[0]['i']+'-'+rank[0]['j'])
        rows.append(q)
    write('policies.csv',rows)
    print('starts',sum(map(len,x.values())),'capped',sum(r['hits_cap'] for r in rows))
    for col in list(rows[0])[3:17]:
        print(col,*[(len(g),sum(r[col]<=1e-5 for r in g),round(max(r[col] for r in g),6))for g in [rows[:86],rows[86:],rows]])
    for r in rows:
        if r['group']!='selected' or max(r['dense'],r['sparse'],r['gain1'],r['score1'])>1e-5:
            print(*[r[k] if not isinstance(r[k],float) else round(r[k],6) for k in ('name','ref','MRT','uniform','guard','dense','sparse','anchor','gain1','score1','hits_d','hits_s','hits_random','hits_trip','gain_winner','score_winner')])
    print('worst winner residual',max(float(r['resid'])for r in read('best.csv')))
if __name__=='__main__':main()
