// Sufficient test excluding all maximizers above a supplied value.
// Compile WITHOUT fast math. Positive-series kernels, no FFT or sampled RF values.
#include <cmath>
#include <cstdio>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <chrono>
#include <array>
#include <vector>
#include <cassert>
#include <limits>
using namespace std;
#ifndef GRID
#define GRID 49
#endif
constexpr int N=16,M=GRID;
static_assert(M%2&&M>=33,"odd grid only");
using V=array<double,N>;
constexpr double E=1.e-9;
struct Box{V l={},h; double low=0,high=48;};
int order[N];
V b,v; double cap,fc,qn[99],rootScore;long long nodes;
double sq(const V&x){double z=0;for(double d:x)z+=d*d;return z;}
double pos(double z){return max(0.,z);}
void weights(){
 double q[M]={1};qn[0]=1;
 for(int n=1;n<=98;n++){
  double a[M+N]={};
  for(int j=0;j<N;j++){
   const double z=b[j]*b[j]/(4.*n*n);
   for(int k=0;k<M;k++)a[k+j]+=q[k]*z;
  }
  for(int j=0;j<N-1;j++)a[j]+=a[M+j];
  copy(a,a+M,q);
  qn[n]=*max_element(q,q+M)*(1+E)+1.e-30;
 }
}
double moment(const V&u,V&g,bool lower){
 V a;double sum=0;
 for(int i=0;i<N;i++){a[i]=b[i]*u[i];sum+=a[i];}
 assert(sum<=190);
 double c[31]={};
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)c[i+15-j]+=a[i]*a[j]*.25;
 double f=1,p[N]={1},z[M]={1},tail=1;
 int m=int(sum)+1;
 for(int n=1;n<=500;n++){
   double t[M+30]={};
   for(int j=0;j<31;j++)for(int k=0;k<M;k++)t[j+k]+=z[k]*c[j];
   for(int i=0;i<15;i++){t[i+M]+=t[i];t[i+15]+=t[i+15+M];}
   for(int i=0;i<M;i++)z[i]=t[i+15]/(n*n);
   f+=z[0];
   for(int i=0;i<N;i++)p[i]+=z[i]/(n+1);
   tail*=double(m*m)/(4.*n*n);
   if(n>=m&&tail<1.e-19)break;
   assert(n<499);
 }
 for(int i=0;i<N;i++){
  double q=0;
  for(int j=0;j<N;j++)q+=a[j]*p[abs(i-j)];
  double w=b[i]*q/(2*f);
  g[i]=lower?pos(w*(1-E)-E):min(b[i],w*(1+E)+E);
 }
 return f*(1+(lower?-E:E));
}
double c1max(const Box&x){
 // Maximize the quadratic moment over the sphere intersected with the box.
 double rem=1-sq(x.l)+E, val=0;
 for(int i:order){
  double a=x.l[i]*x.l[i];
  double use=min(pos(rem),pos(x.h[i]*x.h[i]-a));
  val+=(a+use)*b[i]*b[i]*.25;rem-=use;
 }
 return min(qn[1],val*(1+E)+E);
}
bool mcut(Box&x){
 double c1=c1max(x),cost=0,w=0;
 for(int n=0;n<99;n++){
  cost+=w;
  x.low=max(x.low,2*n-2*cost/cap-1.e-6);
  w+=n==1?c1:qn[n];
 }
 if(w*(1+E)+E<cap)return false;
 return x.low<=x.high;
}
bool contract(Box&x,int passes){
 ++nodes;
 if(!mcut(x))return false;
 for(int n=0;n<passes;n++){
  double L=sq(x.l),H=sq(x.h);
  if(L>1+E||H<1-E)return false;
  V l=x.l,h=x.h;
  for(int i=0;i<N;i++){
   x.l[i]=max(l[i],sqrt(pos(1-H+h[i]*h[i]-E))-E);
   x.h[i]=min(h[i],sqrt(pos(1-L+l[i]*l[i]+E))+E);
   if(x.l[i]>x.h[i])return false;
  }
  V gl,gh;
  if(moment(x.h,gh,false)<cap)return false;
  if(sq(x.l)==0)gl.fill(0.);else moment(x.l,gl,true);
  double Lg=sq(gl),Hg=sq(gh);
  x.low=max(x.low,sqrt(Lg)-E);x.high=min(x.high,sqrt(Hg)+E);
  for(int i=0;i<N;i++){
    if(x.h[i]>0)x.low=max(x.low,gl[i]/x.h[i]*(1-E)-E);
    if(x.l[i]>0)x.high=min(x.high,gh[i]/x.l[i]*(1+E)+E);
  }
  if(x.low>x.high)return false;
  if(!(x.high>0))return false;
  double dist=0;
  for(int i=0;i<N;i++){
   // Normalize coordinatewise and use the single-coordinate Bessel test.
   double a=gl[i],c=gh[i],y=x.high;
   x.l[i]=max({x.l[i],a/y*(1-E)-E,
           a/sqrt(pos(Hg-c*c)+a*a+E)-E,sqrt(pos(b[i]*b[i]-2*y-E))/y*(1-E)-E});
   double denom=max(x.low,sqrt(pos(Lg-a*a+c*c-E))-E);
   if(denom>0)x.h[i]=min(x.h[i],c/denom*(1+E)+E);
   if(x.l[i]>x.h[i])return false;
   double d=max(abs(x.l[i]-v[i]),abs(x.h[i]-v[i]))+E;
   dist+=d*d;
  }
  if((1-.5*x.high*dist-E)*cap>fc*(1+E))return false;
  if(n==3&&!mcut(x))return false;
 }
 return true;
}
int main(int argc,char** argv){
 assert(numeric_limits<double>::is_iec559);
 long long budget=argc==2?atoll(argv[1]):2001;
 string label;cout<<"key,closed,nodes,live,ms\n";
 while(cin>>label>>cap){
   auto ts=chrono::steady_clock::now();
   for(double &z:b)cin>>z;
   for(double &z:v)cin>>z;
   assert(cin&&cap>1&&sq(b)<=47*47&&abs(sq(v)-1)<1.e-10);
   for(int i=0;i<N;i++)order[i]=i;
   sort(order,order+N,[](int i,int j){return b[i]>b[j];});
   V g;fc=moment(v,g,false);
   Box root;root.h.fill(1);
   // e^a times the proxy value differs by at most the amplitude change.
   fc*=1+1.e-7;
   weights();
   for(int k=0;k<99;k++){
      double s=0;for(int n=k+1;n<99;n++)s+=2*(n-k)*qn[n];
      root.high=min(root.high,2*k+s/cap*(1+E)+E);
   }
   nodes=0;vector<Box>stack;
   if(contract(root,36))stack.push_back(root);
   while(!stack.empty()&&nodes+2<=budget){
     Box x=stack.back();stack.pop_back();
     int j=0;double w=0;
     for(int i=0;i<N;i++){
       double a=x.h[i]-x.l[i];
       if(a>w){w=a;j=i;}
     }
     if(w<1.e-7){stack.push_back(x);break;}
     Box y=x;x.h[j]=y.l[j]=(x.h[j]+x.l[j])*.5;
     if(contract(x,6))stack.push_back(x);
     if(contract(y,6))stack.push_back(y);
   }
   cout<<label<<','<<stack.empty()<<','<<nodes<<','<<stack.size()<<','
       <<chrono::duration<double,milli>(chrono::steady_clock::now()-ts).count()<<endl;
 }
}
