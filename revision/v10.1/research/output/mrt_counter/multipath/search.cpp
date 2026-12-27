// Numerical witness search over fixed tapped-delay links at physical levels.
// Build from this folder with g++ -O3 -std=c++17 -ffast-math -march=native -static search.cpp -o search.exe
#include "../../mrt_recovery/engine.cpp"
#include <random>
#include <complex>
#include <array>
#include <thread>
#include <fstream>
#include <iomanip>
#include <numeric>
using V=array<double,16>;
using C=complex<double>;
using namespace std;
double sq(double a){return a*a;}
double dc(double z){double y=z/2;for(int i=0;i<7;i++)y-=(y+log1p(3.394125*y)-z)/(1+3.394125/(1+3.394125*y));return y*y;}
double run(const V& b,V& u,int cap,int grid=64,double tol=1e-6){
 double r[5];solve(b.data(),u.data(),r,cap,tol,grid,65535);
 return r[0];
}
V pairseed(int i,int j){V p;p.fill(.001);p[i]+=sqrt(.5);p[j]+=sqrt(.5);return p;}
void sweep(int id,int ns,int seed){
 mt19937_64 R(seed+id);
 normal_distribution<double> gauss;
 uniform_real_distribution<double> rand(0,1);
 auto U=[&](){return rand(R);};
 ofstream out("finds"+to_string(seed)+"_"+to_string(id)+".txt");out<<setprecision(17);
 for(int n=0;n<ns;n++){
  int K=4+(R()%9);
  double span=500+400*U();
  V h={};array<double,16>d={};array<C,16>z={};
  for(int j=0;j<K;j++){if(j)d[j]=span*U();z[j]=C(gauss(R),gauss(R));}
  for(int i=0;i<16;i++){
   C g=0;for(int j=0;j<K;j++)g+=z[j]*polar(1.,-6.283185307179586*(.000625*i*d[j]));
   h[i]=abs(g);
  }
  array<int,N> order;iota(order.begin(),order.end(),0);sort(order.begin(),order.end(),[&](int i,int j){return h[i]>h[j];});
  int A=order[0],B=order[1],C=order[2];double H=h[A];for(double& v:h)v/=H;
  if(h[B]<.704||h[C]<.65){n--;continue;}
  // x inferred near instability of strongest tone or distributed transition
  double x0=1.165;
  double x=U()<.40 ? 1.165 + U()*(min(3.0,6/sqrt(inner_product(h.begin(),h.end(),h.begin(),0.)))-1.165) : max(1.165,1.96*sqrt(1-h[B]*h[B])/h[B]+U()*.95-.12); 
  double dbm=round(200*log10(.027153*x/10)+300)/10.;x=10*pow(10.,(dbm-30)/20)/.027153;
  V b=h;for(double& v:b)v*=x;
  // constrain to S<6 for independent trajectory proofs
  if(inner_product(b.begin(),b.end(),b.begin(),0.)>=35.99){n--;continue;}
  V tone={},mrt=b,pr=pairseed(A,B);tone[A]=1;
  // choose alternative pair with highest symmetric curvature
  double R2=1-4*marginal(x,1)/(x*x);
  double best=-1;int alt=C;
  for(int e=2;e<=5;e++){
   int j=order[e],k=2*A-j;
   double a=sq(h[j]),bb=(k>=0&&k<16)?sq(h[k]):0;
   double eig=.5*(a+bb+sqrt(sq(a-bb)+4*a*bb*sq(R2)));
   if(eig>best){best=eig;alt=j;}
  }
  if(best<.62*(1-R2)){n--;continue;}
  V q=pairseed(A,alt);
  int sel=R()%5;
  if(sel==0)q=pairseed(B,C);
  if(sel==1)q=pairseed(A,C);
  if(sel==2){q.fill(.02);q[A]=1;}
  if(sel==3){q.fill(.001);q[A]=1;q[alt]=.28;}
  V m=mrt,p=pr,v=q,w;
  allocate(b.data(),w.data());
  double baseline=max({run(b,tone,0),run(b,m,220),run(b,p,220)});
  double challenge=max(run(b,v,220),run(b,w,0));
  if(challenge<=baseline+1e-6)continue;
  double scA=run(b,mrt,7000,128,2e-10),scB=run(b,pr,7000,128,2e-10),scC=run(b,q,7000,128,2e-10),scD=run(b,w,0,128);
  baseline=max({run(b,tone,0,128),scA,scB});challenge=max(scC,scD);
  if(challenge<=baseline+1e-7)continue;
  out<<n<<' '<<dbm<<' '<<A<<' '<<B<<' '<<C<<' '<<alt<<' '<<sel<<' '<<100*(1-dc(baseline)/dc(challenge))<<' '<<scA<<' '<<scB<<' '<<scC<<' '<<scD<<' '<<K;
  for(double x:h)out<<' '<<x;
  for(int j=0;j<K;j++)out<<' '<<d[j]<<' '<<z[j].real()<<' '<<z[j].imag();
  out<<endl;
 }
}
int main(int argc,char**argv){
 int n=atoi(argv[1]),seed=atoi(argv[2]);
 thread t1(sweep,1,n,seed),t2(sweep,2,n,seed);sweep(0,n,seed);t1.join();t2.join();
}
