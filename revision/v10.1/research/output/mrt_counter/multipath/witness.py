"""Exact rational 12-path link. H_j = sum (c+i d) ((m−i n)/(m+i n))^j."""
from tapcheck import *
taps = [(10000, 0, 7984, -6551), (4891, 8723, 8164, 14646), (1177, 9930, -8536, 7018), (9474, 3201, 18372, 5471), (6888, 7249, -4263, -7233), (2587, 9660, 11379, 15423), (4361, 8999, -2624, -15346), (2295, 9733, -514, -3426), (2885, 9575, -8559, -8629), (5528, 8333, -1404, 13450), (6545, 7560, 18086, 4966), (5560, 8312, 13314, 9631)]
x=Q(1307,1000)
b2=[x*x*t for t in square(taps)]
ray=[0,836,0,0,33,0,0,139,0,0,529,0,0,1,0,0]
if __name__=='__main__':
    b=np.sqrt([float(x) for x in b2])
    print(10*math.log10(10*(float(x)*.027153)**2))
    print('Delays ns', [1600*math.atan2(n,m)/math.pi for m,n,_,_ in taps])
    for name in ('M','P','S','13'):
        u,t=solve(b,starts(b)[name],cap=50000,grid=256,tol=1e-13)
        print(name,u,t,diagnostics(b,u,True))
    print('challenger',ray, diagnostics(b,unit(np.array(ray)),True))
    Path('witness.json').write_text(json.dumps(dict(taps=taps,x=str(x),b2=list(map(str,b2)),ray=ray),indent=1))
