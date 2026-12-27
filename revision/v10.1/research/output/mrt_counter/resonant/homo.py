from find import *
def trial(r,x=3):
    b=r*x
    m=solve(b,b,cap=120,tol=1.e-7,grid=64)[1]
    a=solve(b,I[0]+I[6],cap=160,tol=1.e-7,grid=64)[1]
    if loss(dc(m[0]),dc(a[0]))<1:return
    p=solve(b,pair(b)+.001,cap=260,tol=1.e-7,grid=64)[1]
    if loss(dc(p[0]),dc(a[0]))<1:return
    q=[solve(b,v,cap=2000,tol=1.e-9,grid=128)for v in [b,pair(b)+.001,I[0]+I[6]+.001]]
    if max(x[1][1] for x in q[:2])>1e-8:return
    n=[dc(x[1][0])for x in q]
    gap=loss(max(n[:2]),n[2])
    if gap<1:return
    score=gap/(1+.002*max(0,max(x[1][3] for x in q[:2])-240))
    return gap,score
def run():
    rng=np.random.default_rng(1876339)
    best=.15
    for i in range(17000):
        x=np.round(rng.uniform(2.4,4.0),2)
        y0=math.sqrt(2*sum((x/2)**(2*n+1)/(math.factorial(n)*math.factorial(n+1)) for n in range(20))/x/np.i0(x))
        z=np.round(rng.uniform(.24,.45),2)
        c=np.round(y0+rng.uniform(-.02,.04),3)
        t=rng.choice([7,9,10,11,13,14,15])
        r=np.repeat(z,16)
        r[0]=1;r[6]=c;r[t]=np.round(c+rng.uniform(.001,.027),3);r[12]=np.round(c-rng.uniform(0,.03),3)
        result=trial(r,x)
        if result and result[1]>best:
            best=result[1]
            print('high',i,'score',best,'loss',result[0],flush=True)
            problem(r,x)
if __name__=='__main__':run()
