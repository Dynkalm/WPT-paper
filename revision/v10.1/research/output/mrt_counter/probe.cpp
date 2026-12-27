#include "../mrt_recovery/engine.cpp"
#include <iostream>
#include <random>
#include <vector>
#include <complex>
#include <iomanip>
#include <numeric>
using Z=complex<double>;
using namespace std;
struct Eval{
 double u[16]={},r[5]={};
 void run(double*b,int grid=64,int count=290,double tol=1e-6){
  solve(b,u,r,count,tol,grid,65535);
 }
 void seed(int i,int j){fill(u,u+16,.001);u[i]+=sqrt(.5);u[j]+=sqrt(.5);}
};
int main(int argc,char**argv){
 int mode=atoi(argv[1]),reps=atoi(argv[2]),seed=atoi(argv[3]);
 mt19937 rng(seed);
 auto r=[&](){return generate_canonical<double,32>(rng);};
 const double pi=acos(-1.);
 for(int l=0;l<reps;l++){
  double b[16],h[16],x;
  string name;
  if(mode==0){if(!(cin>>name>>x))break;for(double& d:h)cin>>d;}
  else{
   name=to_string(l);
   double q1=.018+r()*.375,q2=.018+r()*.395;
   double amp1=.09+.91*r(),amp2=.1+r()*.9,ph1=r(),ph2=r();
   if(mode==1)amp2=0;
   if(mode==3){q1=(1+(rng()%6))/16.;q2=(1+(rng()%6))/16.;}
   if(mode==4){q1=.03+.069*r();q2=.01+.116*r();}
   if(mode==5){q1=.02+.20*r();q2=.02+.20*r();}
   for(int j=0;j<16;j++)h[j]=abs(Z(1,0)+polar(amp1,(ph1+j*q1)*2*pi)+polar(amp2,(ph2+j*q2)*2*pi));
   x=1.166+r()*1.66;
   if(l%4==0)x=2.52+r()*1.8;
  }
  double mx=*max_element(h,h+16);int a[16];iota(a,a+16,0);
  for(int k=0;k<16;k++)b[k]=h[k]*x/mx;
  stable_sort(a,a+16,[&](int i,int j){return b[i]>b[j];});
  if(mode>0&&((b[a[1]]/x>.9999999)||(b[a[1]]/x<.65)))continue;
  int i=a[0],j=a[1];Eval m,p,e;
  copy(b,b+16,m.u);m.run(b);p.seed(i,j);p.run(b);
  e.u[i]=1;e.run(b,64,0);
  double v=max({m.r[0],p.r[0],e.r[0]});
  double ca=0;for(int k=0;k<16;k++)ca+=m.u[k]*m.u[k]*m.u[k]*m.u[k];
  if(mode>0&&ca<.155&&x>2&&v>e.r[0]+.24)continue;
  for(int t=0;t<(mode==0?7:4);t++){
   Eval z;
   if(t==0)z.seed(i,a[2]);
   if(t==1)z.seed(j,a[2]);
   if(t==2)z.seed(i,a[3]);
   if(t==3)fill(z.u,z.u+16,1.);
   if(t==4)z.seed(j,a[3]);
   if(t==5)z.seed(i,a[4]);
   if(t==6)z.seed(a[2],a[3]);
   z.run(b);
   if(z.r[0]<v+2e-6)continue;
   Eval M,P,Z;
   copy(b,b+16,M.u);P.seed(i,j);
   M.run(b,256,10000,1e-11);P.run(b,256,10000,1e-11);
   copy(z.u,z.u+16,Z.u);Z.run(b,256,10000,1e-11);
   double hi=max({M.r[0],P.r[0],e.r[0]});
   if(Z.r[0]>hi+1e-6){
    cout<<setprecision(15)<<name<<" "<<x<<" "<<t<<" "<<M.r[0]<<" "<<P.r[0]<<" "<<e.r[0]<<" "<<Z.r[0]<<" "<<max(M.r[1],P.r[1]);
    for(double d:h)cout<<" "<<d;for(double d:Z.u)cout<<" "<<d;cout<<endl;break;}
  }
 }
}
