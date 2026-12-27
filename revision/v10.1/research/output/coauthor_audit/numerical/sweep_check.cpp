// Independent replay using a shifted 256-phase angular mean, Bessel
// polynomials in Horner form, and bisection of the DC load equation.
// Compile g++ -std=c++17 -O3 -march=native -fopenmp sweep_check.cpp -o sweep_check
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <numeric>
#include <vector>
using namespace std;
using V=array<double,16>;
constexpr double diode=.027153;
double normalize(V &u){
 double t=sqrt(inner_product(u.begin(),u.end(),u.begin(),0.0));
 for(auto &z:u)z/=t;
 return t;
}
double power(double F){
 double l=0,h=48;
 for(int i=0;i<64;i++){
  double y=(l+h)/2;
  ((1+3.394125*y)*exp(y)<F?l:h)=y;
 }
 return pow(diode*(l+h)/2,2)*1e9/1600;
}
double marginal(double a,double f){
 double z=a*sqrt(f);
 return z==0?a*a/4:(a*a/2)*cyl_bessel_i(1.,z)/(z*cyl_bessel_i(0.,z));
}
V C[128],S[128];
double co[32],gp[32];
struct result{double dc,step;int it;};
result solve(const V&b,V u,int cap,int divisor=1){
 normalize(u);
 for(int it=0;;it++){
  V r={},v={};
  for(int j=0;j<16;j++)r[j]=b[j]*u[j];
  double F=0;
  for(int k=0;k<128;k++){
   double x=0,y=0;
   for(int j=0;j<16;j++){x+=C[k][j]*r[j];y+=S[k][j]*r[j];}
   const double q=(x*x+y*y)/4.;
   double f=0,g=0;
   int hi=(q<1?13:q<4?18:q<10?23:31);
   for(int l=hi;l>=0;l--){f=f*q+co[l];g=g*q+gp[l];}
   F+=f;
   for(int j=0;j<16;j++)v[j]+=g*(x*C[k][j]+y*S[k][j]);
  }
  for(int j=0;j<16;j++)v[j]=(1457+j)%divisor?0.:max(0.,v[j]*b[j]);
  normalize(v);
  double step=0;
  for(int j=0;j<16;j++)step+=pow(v[j]-u[j],2);
  if(it==cap||step<=4e-22)return {power(F/128),sqrt(step),it};
  u=v;
 }
}
int main(){
 co[0]=gp[0]=1;
 for(int l=1;l<32;l++){co[l]=co[l-1]/(l*l);gp[l]=co[l]/(l+1);}
 for(int k=0;k<128;k++)for(int j=0;j<16;j++){
  double a=acos(-1.)*j*(k+.5)/128.;C[k][j]=cos(a);S[k][j]=sin(a);
 }
 vector<V> cases;
 for(V b;cin>>b[0];){for(int i=1;i<16;i++)cin>>b[i];cases.push_back(b);}
 vector<array<result,6>> out(cases.size());
 #pragma omp parallel for num_threads(3) schedule(dynamic)
 for(int n=0;n<(int)cases.size();n++){
  const V&b=cases[n];V uni={},split={},tone={},pair={},dense={};
  int ids[16];iota(ids,ids+16,0);stable_sort(ids,ids+16,[&](int i,int j){return b[i]>b[j];});
  int i=ids[0],j=ids[1];uni.fill(.25);tone[i]=1;pair[i]=pair[j]=sqrt(.5);
  dense=pair;for(auto &z:dense)z+=.001;
  double p=0;
  if(marginal(b[i],1)<marginal(b[j],0)){
   double l=0,h=.5;
   for(int t=0;t<50;t++){
    p=(l+h)/2;
    (marginal(b[i],1-p)<marginal(b[j],p)?l:h)=p;
   }
  }
  split[i]=sqrt(1-p);split[j]=sqrt(p);
  out[n]={solve(b,b,60000),solve(b,uni,60000),solve(b,tone,0),solve(b,split,0),
    solve(b,p==0?pair:split,8,gcd(1457+i,1457+j)),solve(b,dense,60000)};
 }
 cout<<setprecision(17);
 for(auto &r:out){for(auto &z:r)cout<<z.dc<<" "<<z.step<<" "<<z.it<<" ";cout<<'\n';}
}
