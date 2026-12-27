#include "../../mrt_recovery/engine.cpp"
#include <iostream>
#include <random>
#include <array>
#include <vector>
#include <numeric>
#include <iomanip>
using namespace std;
using V=array<double,16>;
mt19937 rng;
double ur(){return rng()/double(rng.max());}
double dc2(double L){
 double y=L*.5;
 for(int k=0;k<9;k++)y-=(y+log1p(3.394125*y)-L)/(1+3.394125/(1+3.394125*y));return y*y*.027153*.027153*1.e9/1600;
}
struct Val{V u;double w[5];double d,n,c,top4;};
Val assess(V b,V x,int grid=64,int cap=260,double tol=5e-6){
 Val v;v.u=x;solve(b.data(),v.u.data(),v.w,cap,tol,grid,65535);v.d=dc2(v.w[0]);
 double q=0;for(double z:v.u)q+=z*z*z*z;v.n=1/q;V u=v.u;sort(u.begin(),u.end(),greater<double>());
 v.c=u[0]*u[0]+u[1]*u[1];v.top4=v.c+u[2]*u[2]+u[3]*u[3];return v;
}
double dist(V x,V y){double a=0;for(int i=0;i<16;i++)a+=(x[i]-y[i])*(x[i]-y[i]);return sqrt(a);}
int main(int argc,char**argv){
 int mode=argc>=2?atoi(argv[1]):0;int T=argc>=3?atoi(argv[2]):6000;
 rng.seed(1281+mode);V best;double high=0;
 for(int z=0;z<T;z++){
  V a={},r={},b={};int cnt=4+(rng()%3);vector<int> t;
  if(mode==0){
    // Sets with one or two adjacent clusters.
    int n=3+rng()%4;for(int j=0;j<n;j++)t.push_back(j);
    if(ur()>.5){int j=11+rng()%4;t.push_back(j);t.push_back(j+1);}
  } else if(mode==1){
    int k=5+rng()%10,h=(rng()%2)+1;
    t={0,h,k,k+h};if(ur()<.3&&2*k+h<=15){t.push_back(2*k);t.push_back(2*k+h);}
    if(ur()<.3&&k+2*h<=15){t.push_back(2*h);t.push_back(k+2*h);}
  } else {
    while(t.size()<cnt){
      int j=rng()%16;if(find(t.begin(),t.end(),j)==t.end())t.push_back(j);
    }
  }
  sort(t.begin(),t.end());
  if(t.back()>15)continue;
  int g=0;for(int j:t)g=gcd(g,j-t[0]);
  if(g!=1)continue;
  int w[16]={};
  for(int i:t)for(int j:t)for(int k:t)if(i+j>=k&&i+j-k<16)w[i+j-k]++;
  double x=1.2+ur()*2.8;
  double f=.05+ur()*.27;
  for(int i=0;i<16;i++)r[i]=w[i]?f:ur()*.26+.74;
  for(int j:t){a[j]=1;r[j]=1.-.04*ur();}
  double mx=*max_element(r.begin(),r.end());for(double&d:r)d/=mx;
  for(double&d:a)d+=.001;
  double lo=.15,hi=1.03;
  for(int k=0;k<12;k++){
    double y=(lo+hi)/2;
    for(int i=0;i<16;i++)b[i]=x*r[i]*(a[i]>.5||w[i]?1:y);
    Val m=assess(b,b);
    double outside=0;for(int i=0;i<16;i++)if(!w[i])outside+=m.u[i]*m.u[i];
    if(outside<=.035){lo=y;continue;}hi=y;
    Val c=assess(b,a);
    if(dist(c.u,m.u)<.09||c.n<2.7)continue;
    double gap=100*(1-m.d/c.d);
    if(gap<-.8)continue;
    m=assess(b,b,128,2400,1.e-9);c=assess(b,a,128,2400,1.e-9);
    if(dist(m.u,c.u)<.09||m.w[1]>1e-6||c.w[1]>1e-6)continue;
    gap=100*(1-m.d/c.d);
    if(gap<-.4)continue;
    if(c.n<3.9&&gap<high)continue;
    if(gap>high)high=gap;
    cout<<setprecision(8)<<z<<" x "<<x<<" y "<<y<<" gap "<<gap<<" n "<<m.n<<" "<<c.n<<" c2 "<<m.c<<" "<<c.c<<" cap "<<m.w[3]<<" "<<c.w[3]<<" mask ";for(int j:t)cout<<j<<",";cout<<" r ";for(double d:b)cout<<d/x<<",";cout<<endl;
  }
 }
}
