from pathlib import Path
import pandas as pd, numpy as np
from collections import Counter
O=Path("output");S=O/"synthesis_build/data";R=O/"risk_addendum"
M=O/"coauthor_audit/origin/scratch/rematlab"; D=Path('WPT_coauthor_draft/figures')
old=(O/'pdf/WPT_optimization_landscape.tex').read_text(encoding='utf8').splitlines()
(D/'envelopes.tex').write_text('\n'.join(old[142:193]))
(D/'bands.tex').write_text('\n'.join(old[248:267]).replace('Unique at the top','Accessible optimum'))
def init():
 global out
 out=[r'\plotstart']
def save(n):
 (D/(n+'.tex')).write_text('\n'.join(out+[r'\plotend'])+'\n',encoding='utf-8')
def xy(x,y):return '(%0.4f,%0.4f)'%(x,y)
def line(ps,s='black'):
 out.append(r'\draw['+s+']'+'--'.join(xy(x,y) for x,y in ps)+';')
def lab(x,y,s,o=''):
 out.append(r'\node['+o+'] at '+xy(x,y)+'{'+str(s)+'};')
def dot(x,y,r=.6,fill='black',shape='circle'):
 out.append(r'\filldraw[draw=black,line width=.35pt,fill='+fill+'] '+(xy(x,y)+' circle ('+str(r)+'mm)' if shape=='circle' else xy(x-r,y-r)+' rectangle '+xy(x+r,y+r))+';')
def rect(x,y,w,h,c):
 out.append(r'\fill['+c+'] '+xy(x,y)+' rectangle '+xy(x+w,y+h)+';')
def axes(x,y,w,h,x0,x1,y0,y1,xt,yt,tx,ty):
 X=lambda t:x+(t-x0)*w/(x1-x0)
 Y=lambda t:y+(t-y0)*h/(y1-y0)
 for v in yt:
  line([(x,Y(v)),(x+w,Y(v))],'black!22,line width=.25pt')
  lab(x-1,Y(v),'$%g$'%v,'left,font=\\tinyplot')
 for v in xt:
  line([(X(v),y),(X(v),y-.7)])
  lab(X(v),y-1,'$%g$'%v,'below,font=\\tinyplot')
 line([(x,y+h),(x,y),(x+w,y)])
 lab(x+w/2,y-8.5,tx)
 lab(x-11.4,y+h/2,ty,'rotate=90')
 return X,Y
d=pd.read_csv(S/'sweep.csv')
k=d[(d.link==15)&(d.dbm>=-11.5)&(d.dbm<=-10.1)]
init()
X,Y=axes(13,10,69,41,-11.5,-10.1,140,355,[-11.5,-11,-10.5,-10.1],[150,200,250,300,350],r'RF ceiling (dBm)','DC (nW)')
for pl in [-11,-10.5]:line([(X(pl),10),(X(pl),51)],'densely dotted')
for col,sty,name,y in [('MRT','line width=.95pt','SCP from MRT',47),('tone','dashed,line width=.65pt','Tone 8',42)]:
 line([(X(t),Y(p)) for t,p in zip(k.dbm,k[col])],sty)
 line([(16,y),(24,y)],sty);lab(25,y,name,'right')
 for pl in [-11,-10.5]:dot(X(pl),Y(k[k.dbm==pl][col].iloc[0]),.70,'black' if col=='MRT' else 'white')
lab(67,15.4,r'Link 15')
lab(23,35.5,r'Tone wins',r'font=\tinyplot')
line([(27,34),(X(-11)-.7,Y(195.17)+.8)],'->')
lab(52,21.5,r'SCP wins',r'font=\tinyplot')
line([(55,23.5),(X(-10.5)-.6,Y(265.67)-.7)],'->')
save('link15')
init()
tr=pd.read_csv(S/'triplet.csv');tr=tr[tr.dbm< -16.45]
X,Y=axes(13,11,40,42,-17.38,-16.45,0,32,[-17.3,-17,-16.7,-16.5],[0,10,20,30],r'RF ceiling (dBm)',r'Power off tone 1 (\%)')
for z in [-17.307,-17.227,-16.583]:line([(X(z),11),(X(z),53)],'black!53,densely dotted')
for q,sty in [(tr[tr.det<0],'dashed'),(tr[(tr.det>=0)&(tr.Fdiff<=0)],'black!60,thick'),(tr[(tr.det>=0)&(tr.Fdiff>=0)],'black,very thick')]:
 ps=list(zip(map(X,q.dbm),map(Y,q.off*100)))
 if sty=='dashed':ps.insert(0,(X(-16.583),11))
 if sty=='black!60,thick':ps.append((X(-17.227),Y(13.02)))
 if sty=='black,very thick':ps.insert(0,(X(-17.227),Y(13.02)))
 line(ps,sty)
line([(X(-17.38),11),(X(-17.227),11)],'very thick')
line([(X(-17.227),11),(X(-16.583),11)],'black!60,thick')
line([(X(-16.583),11),(X(-16.45),11)],'dashed')
for x,y in [(-17.307,7.53),(-17.227,13.02),(-17.227,0),(-16.583,0)]:dot(X(x),Y(y))
lab(11,58,r'\textbf{(a) Triplet allocation}','right')
lab(24,46,r'Tie',r'font=\tinyplot');line([(23,44),(X(-17.227)+.2,Y(13.02)+1)],'->')
lab(30.5,18.6,r'Birth',r'font=\tinyplot');line([(26,18.9),(X(-17.307)+1,Y(7.53))],'->')
lab(43,26,r'Instability',r'font=\tinyplot');line([(44,24),(X(-16.583),12.3)],'->')
def dc(f):
 y=np.log(f)
 for _ in range(14):y-=(y+np.log1p(3.394125*y)-np.log(f))/(1+3.394125/(1+3.394125*y))
 return (y*.027153)**2/1600
a=tr[tr.det>=0];x=a.x.to_numpy();f=np.i0(x);alt=dc(f+a.Fdiff.to_numpy());z=100*(1-dc(f)/alt)
assert abs(np.interp(1.7,x,z)-1.1434)<.001
X,Y=axes(72,11,40,42,-17.38,-16.45,-.25,2,[-17.3,-17,-16.7,-16.5],[0,.5,1,1.5,2],r'RF ceiling (dBm)',r'DC advantage (\%)')
lab(69,58,r'\textbf{(b) Triplet power gap}','right')
for k2 in [-17.227,-16.583]:line([(X(k2),Y(-.25)),(X(k2),Y(2))],'densely dotted,black!65')
line([(72,Y(0)),(112,Y(0))],'black!65')
line(list(zip(map(X,a.dbm),map(Y,z))),'thick')
dot(X(-17.227),Y(0));lab(83,26,r'Tie',r'font=\tinyplot');line([(82,24),(X(-17.227)+.2,Y(0)+1.1)],'->')
lab(83,47,r'Multitone',r'font=\tinyplot');lab(83,43,r'wins',r'font=\tinyplot')

lab(121,58,r'\textbf{(c) Multitone maxima on B}','right')
bf=pd.read_csv(S/'B_power_fractions.csv')
for j,(key,s) in enumerate([('MRT_pct','Broad, 52.41 nW'),('pair_pct','Concentrated, 53.06 nW')]):
 y=35-24*j
 line([(131,y),(173,y)])
 for i,p in enumerate(bf[key]):rect(131.5+2.6*i,y,1.75,.50*p,'black' if j==0 else 'black!65')
 for v in [0,5,10,15]:lab(132.4+v*2.6,y-.4,v,'below,font=\\tinyplot')
 lab(130,y+17.4,s,'right,font=\\tinyplot')
lab(152,2.5,'Frequency offset');lab(120,31,r'Transmit power (\%)','rotate=90')
for y in [11,35]:
 for v in [0,20]:lab(131,y+v*.50,v,'left,font=\\tinyplot')
save('exchange')
w=pd.read_csv(R/'leader/points.csv');w=w[w['shape'].str.startswith('S')&(w.dbm<=-10)&(w.floor_pct>1)].copy();w['link']=[int(i[1:]) for i in w['shape']]
q=d[d.loss_one>1]
proof=pd.read_csv(R/'certificate/proof_sweep.csv');proof=proof[proof.prefix==16]
pts=set(zip(proof.profile,proof.dbm));qp=set(zip(q.link,q.dbm));wp=set(zip(w.link,w.dbm))
assert len(qp)==39 and len(wp)==58 and not (qp & wp) and len(pts)==12 and pts.issubset(qp)
ls=sorted(set(q.link)|set(w.link),key=lambda a:min(t for l,t in wp|qp if l==a))
print('Display',len(ls),'links',ls)
init()
for k1 in [-20,-18,-16,-14,-12,-10]:
 x=14+14.9*(k1+20);line([(x,9),(x,57)],'black!45' if k1 in [-20,-10] else 'black!15');lab(x,6.3,'$%s$'%k1)
line([(88.5,9),(88.5,57)],'dashed,black!70')
for i,l in enumerate(ls):
 y=56-i*2.06
 if i%2==0:rect(14,y-.95,149,1.9,'black!5')
 if l in ls:
  lab(13 if i%2 else 164,y,str(l),'left,font=\\tinyplot' if i%2 else 'right,font=\\tinyplot')
 for ll,t in qp|wp:
  if l!=ll:continue
  x=14+14.9*(t+20)
  if (l,t) in wp:dot(x,y,.52,'black!55','square')
  else:dot(x,y,.64,'black' if (l,t) in pts else 'white')
for x,fill,shape,s in [(4,'white','circle','SCP shortfall'),(45,'black','circle','Continuation bound also proves loss'),(119,'black!55','square','Stable tone loses')]:
 dot(x,62,.77,fill,shape);lab(x+1.8,62,s,'right')
lab(88.5,1,'RF ceiling (dBm)');lab(2,33,'Simulated link','rotate=90')
save('misses')
init()
p=pd.read_csv(S/'pilot.csv')
for z in range(2):
 j=90*z
 lab(j+10,60,r'\textbf{(a) Observed gap, 9,696 points}' if not z else r'\textbf{(b) Global bound, 74 pilot inputs}','right')
 X,Y=axes(13+j,11,66,43,0,6,0,1 if not z else 100,[0,1,2,3,4,5,6],[0,.25,.5,.75,1] if not z else [0,25,50,75,100],r'Allowed DC loss $\epsilon$ (\%)',r'Exceeding (\%)' if not z else r'Certified within (\%)')
 line([(X(1),11),(X(1),54)],'densely dotted')
 for col,style,name,y in ([('loss_one','thick','SCP alone',50),('loss_two','dashed','Add tone',45),('loss_three','densely dotted,thick','Add split',40),('loss_short','black!55,thick','Add updates',35)] if not z else [('raw_max_loss_pct','dashed','Raw MRT',26),('updated_max_loss_pct','thick','SCP output',21)]):
  values=np.sort((p if z else d)[col].to_numpy())
  samples=sorted(set([.05,6.]+[float(a) for a in values if .05<a<6.]))
  pairs=[]
  for t in samples:
   for side in ['left','right']:
    h=np.searchsorted(values,t,side=side)/len(values)
    y1=(h if z else 1-h)*100
    if y1<=(100 if z else 2)+1e-7:pairs.append((X(t),Y(y1)))
  if not z:
   pairs=[(X(.05),Y(min(2,100*(values>.05).mean())))]+pairs
  line(pairs,style)
  line([(j+44,y),(j+51,y)],style);lab(j+52,y,name,'right')
  print(col,len(pairs),(values>.05).sum(),(values>1).sum(),values.max())
save('reliability')

init()
cases=pd.read_csv(M/'cases.csv');t=pd.read_csv(M/'theory.csv')
f=t[(t['mode']=='controlled')&t['shape'].str.startswith('W')];assert len(f)==216
v=pd.read_csv(M/'witness.csv').iloc[0];assert v.id==92
lab(0,57,r'\textbf{(a) Position 13, $-15$ dBm ceiling}','right')
for j,key in enumerate(['tone','rival']):
 y=32-23*j
 line([(5,y),(70,y)])
 for i in range(16):
  a=v['u'+str(i+1)]**2 if j else int(i==0)
  rect(5.6+i*4.05,y,2.85,16*a,'black')
 lab(15,y+12,r'Tone 0 only, 29.58 nW' if j==0 else 'Feasible alternative, 38.21 nW','right')
 for k in [0,5,10,15]:lab(7+k*4.05,y-.35,k,'below,font=\\tinyplot')
lab(37,0,'Frequency offset');lab(0,29,r'Power fraction','rotate=90')
lab(79,57,r'\textbf{(b) Local test across all 36 positions}','right')
for l,y in enumerate([-20,-15,-10,-5,-3,0]):
 row=f[f.level==y].sort_values('shape')
 y0=42-5.5*l
 lab(88,y0,'$%s$'%y,'left')
 for i,s in enumerate(row.local):
  rect(89+2.12*i,y0-2,1.96,4,'black' if s=='strict' else 'black!12')
 lab(166,y0,str((row.local=='strict').sum()),'right')
for i in [1,6,13,18,24,30,36]:
 lab(90+2.12*(i-1),45,i,'above,font=\\tinyplot')
lab(127,52,'Receiver position');lab(169,47,'Count',r'font=\tinyplot')
lab(77,28,'RF ceiling (dBm)','rotate=90')
for x,c,s in [(87,'black','Strict local maximum'),(130,'black!12','Improving direction')]:
 rect(x,5,3.1,3.1,c);lab(x+4,6.55,s,'right')
save('positions')
for l in sorted(q.link.unique()):pass
print(f.groupby('level').local.value_counts().to_string())
print(t[t['shape'].eq('W13') & t.level.eq(-15)].iloc[0]['local'])
print('time triplet',tr.iloc[[0,-1]][['dbm','off','det','Fdiff']])
