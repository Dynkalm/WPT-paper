from find import *
def run(seed):
    rng=np.random.default_rng(seed)
    best=0.
    for i in range(25000):
        dbm=rng.choice(np.arange(-20,-10,.25))
        x=10*10**((dbm-30)/20)/V
        y0=math.sqrt(2*sum((x/2)**(2*n+1)/(math.factorial(n)*math.factorial(n+1)) for n in range(20))/x/np.i0(x))
        k=rng.integers(3,7)
        j=rng.integers(16-2*k)
        ids=np.sort([j,j+k,j+2*k])
        t=rng.choice([l for l in range(16) if (l-j)%k!=0])
        y=y0+rng.uniform(-.02,.02)
        z=rng.uniform(.35,.82)
        r=np.minimum(y-.05,rng.uniform(.45*z,1.3*z,size=16))
        r[j]=1;r[t]=y+rng.uniform(.0005,.015);r[j+k]=y;r[j+2*k]=y-rng.uniform(0,.028)
        if r[t]>=1:continue
        r=np.round(r,3)
        s=case(r,x,I[j]+I[j+k])
        if s>max(.005,best):
            best=s
            print('found',i,dbm,s,flush=True)
            problem(r,x)
if __name__=='__main__':run(491)
