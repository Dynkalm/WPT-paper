// Standalone timings for the warning alongside the existing CPU reference kernels.
// Build in this folder: g++ -O3 -std=c++17 -fno-fast-math benchmark.cpp -o benchmark
// ./benchmark < stress_drives.csv > benchmark.csv
#include "../../mrt_recovery/engine.cpp"
#include <iostream>
#include <cstdio>
#include <numeric>
#include <random>
#include <array>
#include <vector>
#include <iomanip>
#include <string>
using Row=array<double,16>;
struct II{double f,d;};
inline II phi(double s){
    double a=1.,q=1.,g=1.;
    for(int j=1;j<=100;j++){
        a*=s/(4*j*j);q+=a;g+=a/(j+1);
        if(a<1e-17*q) break;
    }
    return {q,.25*g/q};
}
inline double output(double L){
    double y=L/2;
    for(int i=0;i<12;i++){
        double d=(y+log1p(3.394125*y)-L)/(1.+3.394125/(1.+3.394125*y));
        y-=d;
        if(abs(d)<1e-14) break;
    }
    return y*y;
}
inline bool alert(const Row& b){
    double W=0.,x=0.,y=0.,D=0.;
    Row w;
    for(int i=0;i<16;i++){
        double z=w[i]=b[i]*b[i];
        W+=z;D+=z*z;
        if(z>x)y=x,x=z;
        else if(z>y)y=z;
    }
    double C=D*D;
    for(int m=1;m<16;m++){
        double h=0.;
        for(int i=0;i<16-m;i++) h+=w[i]*w[i+m];
        C+=2*h*h;
    }
    double lower=log1p(D*D/C*(phi(C/(W*D)).f-1));
    auto X=phi(x);
    double d=y/4-x*X.d;
    double cap=log(X.f);
    if(d>0.){
        auto MX=phi(x/2),MY=phi(y/2);
        double e=y*MY.d-x*MX.d;
        cap+=d*clamp((log(MX.f*MY.f/X.f)-.5*e)/(d-e),0.,.5);
    }
    return output(lower)<.99*output(cap);
}
inline double bestpair(const Row& b){
    double u[16];allocate(b.data(),u);
    double L=0;
    for(int j=0;j<16;j++)if(u[j]>0)L+=log(phi((u[j]*b[j])*(u[j]*b[j])).f);
    return output(L);
}
int main(int argc,char** argv){
    vector<Row> B;
    double z;
    while(cin>>z){
        Row v;
        v[0]=z;
        for(int j=1;j<16;j++)cin>>v[j];
        B.push_back(v);
    }
    if(B.empty())return 1;
    vector<int> ix(B.size());iota(ix.begin(),ix.end(),0);
    cout<<setprecision(11)<<"round,n,alerts,screen_us,pair_us,gated_us,mrt_us,mean_steps,checksum\n";
    for(int rep=-1;rep<7;rep++){
        mt19937 gen(90132+rep);
        shuffle(ix.begin(),ix.end(),gen);
        double guard=0,steps=0;int flags=0;
        const int cycles=10;
        auto measure=[&](auto op,int loops){
            auto start=chrono::steady_clock::now();
            for(int k=0;k<loops;k++)for(auto id:ix)guard+=op(B[id]);
            return chrono::duration<double>(chrono::steady_clock::now()-start).count()*1.e6/B.size()/loops;
        };
        double s=measure([&](const Row& v){bool a=alert(v);flags+=int(a);return double(a);},cycles);
        double p=measure([](const Row& v){return bestpair(v);},cycles);
        double c=measure([](const Row& v){return alert(v)?bestpair(v):0.;},cycles);
        double m=measure([&](const Row& v){Row u=v;double r[5];solve(v.data(),u.data(),r,12000,2.e-11,128,65535);steps+=r[3];return output(r[0]);},1);
        if(rep>=0)cout<<rep<<","<<B.size()<<","<<flags/cycles<<","<<s<<","<<p<<","<<c<<","<<m<<","<<steps/B.size()<<","<<guard<<endl;
    }
}
