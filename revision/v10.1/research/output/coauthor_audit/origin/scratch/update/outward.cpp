// Replay the successful 1% tests with outward endpoints on *every* operation.
// Binary64, round-to-nearest, gradual underflow. No reassociation, no FMA.
// Input data are scaled integers (<2^53). No decimal-to-float uncertainty.
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <algorithm>
#include <array>
#include <vector>
#include <cassert>
#include <limits>
#include <cfenv>
using namespace std;
constexpr int N=16;
using V=array<double,N>;
using U=uint64_t;
// All inputs to up and down are nonnegative (down also clips negatives).
inline double up(double z){
 U t; memcpy(&t,&z,8); ++t; memcpy(&z,&t,8); return z;
}
inline double dn(double z){
 if(z<=0)return 0;
 U t; memcpy(&t,&z,8); --t; memcpy(&z,&t,8); return z;
}
inline double mul(double a,double b){return up(a*b);}
inline double prod(double a,double b){return dn(a*b);}
double sq(const V&v,bool high){
 double s=0;for(double x:v)s=high?up(s+mul(x,x)):dn(s+prod(x,x));return s;
}
struct Box{V l={},h; double low=0,high=48;};
int order[N];
V b,v,w;
double cap,fc,Q[99];
int M;
using A=array<double,273>;
long long nodes;
// q_n by Cauchy-Schwarz on the residues mod M.
void weights(){
 A z={1};Q[0]=1;
 for(int n=1;n<=98;n++){
  A t={};
  for(int j=0;j<N;j++){
   double a=up(mul(b[j],b[j])/(4*n*n));
   for(int k=0;k<M;k++)t[k+j]=up(t[k+j]+mul(z[k],a));
  }
  for(int j=0;j<15;j++)t[j]=up(t[j]+t[M+j]);
  z=t;Q[n]=*max_element(z.begin(),z.begin()+M);
 }
}
// Bounds on odd-grid G and grad log G at a corner.
// Convolve the correlation kernel, indexed -15,...,15, with wrap mod M.
double moment(const V&u,V&gl,V&gh){
 V l,h,p={1},q={1}; double s=0;
 for(int i=0;i<N;i++){l[i]=prod(u[i],b[i]);h[i]=mul(u[i],b[i]);s=up(s+h[i]);}
 assert(s<=190);
 double c[31]={},d[31]={};
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
   int k=15+i-j;c[k]=dn(c[k]+prod(l[i],l[j]));d[k]=up(d[k]+mul(h[i],h[j]));
 }
 double fl=1,fh=1,tail=1;
 A x={1},y={1};
 for(int n=1;n<=500;n++){
   A a={},t={};
   for(int j=0;j<31;j++)for(int k=0;k<M;k++){
    a[j+k]=dn(a[j+k]+prod(x[k],c[j]));
    t[j+k]=up(t[j+k]+mul(y[k],d[j]));
   }
   for(int j=0;j<15;j++){
    a[j+M]=dn(a[j+M]+a[j]);a[j+15]=dn(a[j+15]+a[j+15+M]);
    t[j+M]=up(t[j+M]+t[j]);t[j+15]=up(t[j+15]+t[j+15+M]);
   }
   for(int k=0;k<M;k++){
     x[k]=dn(a[k+15]/(4*n*n));y[k]=up(t[k+15]/(4*n*n));
   }
   fl=dn(fl+x[0]);fh=up(fh+y[0]);
   for(int i=0;i<N;i++){
    p[i]=dn(p[i]+dn(x[i]/(n+1)));q[i]=up(q[i]+up(y[i]/(n+1)));
   }
   tail=up(mul(tail,mul(s,s))/(4*n*n));
   if(n>=s&&tail<1e-18){
    fh=up(fh+tail);for(double &z:q)z=up(z+tail);
    break;
   }
   assert(n<500);
 }
 for(int i=0;i<N;i++){
   double a=0,z=0;
   for(int j=0;j<N;j++){
    a=dn(a+prod(l[j],p[abs(i-j)]));z=up(z+mul(h[j],q[abs(i-j)]));
   }
   gl[i]=dn(prod(a,b[i])/(2*fh));
   gh[i]=min(b[i],up(mul(z,b[i])/(2*fl)));
 }
 return fh;
}
// LP dual upper bound for c_1 evaluated at each gain breakpoint.
double c1max(const Box&x){
 double best=Q[1];
 for(int k:order){
  // sum b_i^2 s_i <= b_k^2 + sum (b_i^2-b_k^2) s_i for sum s_i=1.
  double plus=mul(b[k],b[k]),minus=0;
  for(int i:order){
    if(b[i]>=b[k]){
      double delta=up(mul(b[i],b[i])-prod(b[k],b[k]));
      plus=up(plus+mul(delta,mul(x.h[i],x.h[i])));
    }else{
      double delta=dn(prod(b[k],b[k])-mul(b[i],b[i]));
      minus=dn(minus+prod(delta,prod(x.l[i],x.l[i])));
    }
  }
  if(plus<minus)return -1;
  best=min(best,up(up(plus-minus)/4));
 }
 return best;
}
bool mcut(Box&x){
 double c=c1max(x);if(c<0)return false;
 double cost=0,s=0;
 for(int n=0;n<=98;n++){
   cost=up(cost+s);
   x.low=max(x.low,dn(2*n-up(2*cost/cap)));
   s=up(s+(n==1?c:Q[n]));
 }
 return up(s+1e-36)>=cap && x.low<=x.high;
}
bool contract(Box&x,int rounds){
 ++nodes;if(!mcut(x))return false;
 for(int n=0;n<rounds;n++){
  double L=sq(x.l,false),H=sq(x.h,true);
  if(L>1||H<1)return false;
  for(int i=0;i<N;i++){
   double a=dn(1-up(H-prod(x.h[i],x.h[i])));
   double z=dn(L-mul(x.l[i],x.l[i]));
   x.l[i]=max(x.l[i],dn(sqrt(a)));
   x.h[i]=min(x.h[i],up(sqrt(up(1-z))));
   if(x.l[i]>x.h[i])return false;
  }
  V gl,gh,tmp;
  if(moment(x.h,tmp,gh)<cap)return false;
  if(*max_element(x.l.begin(),x.l.end())==0)gl.fill(0);
  else moment(x.l,gl,tmp);
  double A=sq(gl,false),B=sq(gh,true);
  x.low=max(x.low,dn(sqrt(A)));x.high=min(x.high,up(sqrt(B)));
  for(int i=0;i<N;i++){
   if(x.h[i]>0)x.low=max(x.low,dn(gl[i]/x.h[i]));
   if(x.l[i]>0)x.high=min(x.high,up(gh[i]/x.l[i]));
  }
  if(x.low>x.high||x.high==0)return false;
  double dist=0;
  for(int i=0;i<N;i++){
   double a=gl[i],z=gh[i],y=x.high;
   double den=up(sqrt(up(up(B-prod(z,z))+mul(a,a))));
   x.l[i]=max({x.l[i],dn(a/y),dn(a/den),dn(dn(sqrt(dn(prod(b[i],b[i])-2*y)))/y)});
   den=max(x.low,dn(sqrt(dn(dn(A-mul(a,a))+prod(z,z)))));
   if(den>0)x.h[i]=min(x.h[i],up(z/den));
   if(x.l[i]>x.h[i])return false;
   double d=up(max(abs(x.l[i]-w[i]),abs(x.h[i]-v[i])));
   dist=up(dist+mul(d,d));
  }
  if(prod(dn(1-up(mul(x.high,dist)/2)),cap)>fc)return false;
  if(n==3&&!mcut(x))return false;
 }
 return true;
}
int main(){
 static_assert(numeric_limits<double>::is_iec559 && sizeof(double)==8);
 assert(fegetround()==FE_TONEAREST);
 volatile double sub=numeric_limits<double>::denorm_min();
 assert(sub*2>sub && dn(1)<1 && up(1)>1 && up(0)==sub);
 string key; long long num,limit;int ex;
 cout<<"key,verified,nodes,live,M\n";
 while(cin>>key>>M>>limit>>num>>ex){
   assert(M==49||M==97||M==243);
   cap=ldexp(double(num),ex);
   for(V *z:{&b,&v,&w})for(double &a:*z){cin>>num;assert(num>=0&&num<(1LL<<53));a=ldexp(double(num),-40);}
   assert(cin&&cap>1&&sq(b,true)<47*47);
   for(int j=0;j<N;j++)order[j]=j;
   V l,h;fc=moment(w,l,h);
   weights();Box root;root.h.fill(1);
   for(int k=0;k<=98;k++){
     double s=1e-36;
     for(int n=k+1;n<=98;n++)s=up(s+mul(2*(n-k),Q[n]));
     root.high=min(root.high,up(2*k+up(s/cap)));
   }
   nodes=0;vector<Box>stack;
   if(contract(root,36))stack.push_back(root);
   while(!stack.empty()&&nodes+2<=limit){
     Box x=stack.back();stack.pop_back();int j=0;
     for(int i=1;i<N;i++)if(x.h[i]-x.l[i]>x.h[j]-x.l[j])j=i;
     double mid=(x.h[j]+x.l[j])/2;
     if(!(mid>x.l[j]&&mid<x.h[j])){stack.push_back(x);break;}
     Box y=x;x.h[j]=y.l[j]=mid;
     if(contract(x,6))stack.push_back(x);
     if(contract(y,6))stack.push_back(y);
   }
   cout<<key<<','<<stack.empty()<<','<<nodes<<','<<stack.size()<<','<<M<<endl;
 }
}
