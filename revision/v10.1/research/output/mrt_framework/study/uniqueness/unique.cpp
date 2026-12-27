// Exact RF superlevel uniqueness. See THEORY.md. No fast math. Assertions required.
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <algorithm>
#include <array>
#include <cassert>
#include <limits>
#include <cfenv>
#include <iomanip>
using namespace std;
constexpr int N=16,K=98,W=193;
#ifndef LIMIT
#define LIMIT 12
#endif
using V=array<double,N>;
using Q=array<double,K+1>;
using Mat=array<V,N>;
using U=uint64_t;
inline double up(double z){U t;memcpy(&t,&z,8);++t;memcpy(&z,&t,8);return z;}
inline double dn(double z){if(z<=0)return 0;U t;memcpy(&t,&z,8);--t;memcpy(&z,&t,8);return z;}
inline double mul(double a,double b){return up(a*b);}
inline double prod(double a,double b){return dn(a*b);}
double dot(const V&a,const V&b,bool high){
 double s=0;for(int i=0;i<16;i++)s=high?up(s+mul(a[i],b[i])):dn(s+prod(a[i],b[i]));return s;
}
// Weighted Cauchy bound for every quadratic convolution moment. Folding only increases max.
Q weights(V b){
 array<double,W+15> a={1};Q q={1};
 for(int k=1;k<=K;k++){
  array<double,W+15> t={};
  for(int j=0;j<N;j++){
   double y=up(mul(b[j],b[j])/(4*k*k));
   for(int i=0;i<W;i++)t[i+j]=up(t[i+j]+mul(y,a[i]));
  }
  for(int j=0;j<15;j++)t[j]=up(t[j]+t[W+j]);
  a=t;q[k]=*max_element(a.begin(),a.begin()+W);
 }
 return q;
}
struct Jet { double F; V g; Mat H; };
// lower uses F_high denominator for g_low. upper uses F_low for g_high and H_high.
Jet jet(const V&b,const V&u,bool high){
 V a;double L[31]={},ss[31]={};
 for(int i=0;i<N;i++)a[i]=high?mul(b[i],u[i]):prod(b[i],u[i]);
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
  int k=15+i-j;
  L[k]=high?up(L[k]+mul(a[i],a[j])):dn(L[k]+prod(a[i],a[j]));
  ss[i+j]=up(ss[i+j]+mul(a[i],a[j]));
 }
 double F=1,p[16]={1},q[31]={.5};
 double v[1505]={1};
 for(int k=1;k<=K;k++){
  double t[1505]={};
  int l=15*min(k,K-k),prev=15*min(k-1,K-k+1);
  for(int j=-15;j<=15;j++){
   double z=L[15+j];
   int end=min(l,prev+j);
   if(high){for(int i=0;i<=end;i++)t[i]=up(t[i]+mul(z,v[abs(i-j)]));}
   else{for(int i=0;i<=end;i++)t[i]=dn(t[i]+prod(z,v[abs(i-j)]));}
  }
  for(int i=0;i<=l;i++)v[i]=high?up(t[i]/(4*k*k)):dn(t[i]/(4*k*k));
  F=high?up(F+v[0]):dn(F+v[0]);
  if(k<K)for(int i=0;i<16;i++)p[i]=high?up(p[i]+up(v[i]/(k+1))):dn(p[i]+dn(v[i]/(k+1)));
  if(high&&k<K-1)for(int i=0;i<=30;i++)q[i]=up(q[i]+up(v[i]/((k+1)*(k+2))));
 }
 Jet out={};out.F=high?up(F+1e-12):F;
 for(int i=0;i<N;i++){
  double w=0;
  for(int j=0;j<N;j++)w=high?up(w+mul(a[j],p[abs(i-j)])):dn(w+prod(a[j],p[abs(i-j)]));
  out.g[i]=high?up(up(mul(b[i],w)/2)+1e-12):dn(prod(b[i],w)/2);
 }
 if(high)for(int i=0;i<N;i++)for(int j=0;j<N;j++){
  double r=4*p[abs(i-j)];
  for(int k=0;k<=30;k++){
    r=up(r+mul(L[k],q[abs(i-j-(k-15))]));
    r=up(r+mul(ss[k],q[abs(i+j-k)]));
  }
  out.H[i][j]=up(up(mul(mul(b[i],b[j]),r)/8)+1e-12);
 }
 return out;
}
void corner(const V&B,const V&b,const V&u,V&low,V&high,Mat&H){
 Jet a=jet(B,u,false),z=jet(b,u,true);
 for(int i=0;i<N;i++){
    low[i]=dn(a.g[i]/z.F);high[i]=min(b[i],up(z.g[i]/a.F));
    for(int j=0;j<N;j++)H[i][j]=up(z.H[i][j]/a.F);
 }
}
double ratio(const V&g,const Mat&H,const V&b,double mu){
 Mat A={};V v=b;
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
   double z=H[i][j]-prod(g[i],g[j]);assert(z>=0);
   A[i][j]=up(z);
 }
 double best=1e50;
 for(int k=0;k<4;k++){
  V w;double top=0;
  for(int i=0;i<N;i++){
    w[i]=dot(A[i],v,true);
    top=max(top,up(w[i]/v[i]));
  }
  best=min(best,up(top/mu));
  v=w;
 }
 return best;
}
int main(){
 static_assert(numeric_limits<double>::is_iec559&&sizeof(double)==8);
 assert(fegetround()==FE_TONEAREST);
 volatile double sub=numeric_limits<double>::denorm_min();
 assert(2*sub>sub && up(0)==sub && dn(1)<1 && up(1)>1);
 string key;cout<<setprecision(15)<<"key,unique,iterations,ratio_upper,mu_lower,C2_upper,IPR_upper,F_floor";
#ifdef ENTRY
 cout<<",entry";
#endif
 cout<<endl;
 while(cin>>key){
  V B,b;
  for(V*z:{&B,&b})for(double &a:*z){long long x;cin>>x;assert(x>0&&x<(1LL<<53));a=ldexp(double(x),-42);}
  assert(cin&&dot(b,b,true)<47*47);
  double S=up(sqrt(dot(b,b,true)));
  V v;
  for(int i=0;i<N;i++)v[i]=dn(B[i]/S);
  double F=jet(B,v,false).F;
#ifdef BOTH
  v.fill(0.25);
  F=min(F,jet(B,v,false).F);
#endif
  int entry=-1;
#ifdef ENTRY
  // Enclose the first four actual iterates from a uniform seed.
  // Stop once the score floor used by the MRT proof has been crossed.
  V lo,hi;lo.fill(.25);hi=lo;
  for(int k=0;k<=4;k++){
    assert(dot(b,hi,true)<=60);
    Jet A=jet(B,lo,false),Z=jet(b,hi,true);
    if(A.F>=F){entry=k;break;}
    double s=dn(sqrt(dot(A.g,A.g,false))),t=up(sqrt(dot(Z.g,Z.g,true)));
    assert(s>0);
    for(int j=0;j<N;j++){
      lo[j]=dn(A.g[j]/t);
      hi[j]=min(1.,up(Z.g[j]/s));
      assert(lo[j]<=hi[j]);
    }
  }
#endif
  Q q=weights(b);
  double m=0,M=S;
  for(int k=1;k<=K;k++){
   double c=0;
   for(int i=0;i<k;i++)c=up(c+mul(2*(k-i),q[i]));
   m=max(m,dn(2*k-up(c/F)));
  }
  assert(m>0);
  V l,h;
  for(int i=0;i<N;i++){
   V a=b;a[i]=0;
   double d=1e-12;for(double z:weights(a))d=up(d+z);
   l[i]=dn(dn(2*dn(F-d)/up(F+d))/b[i]);
   h[i]=min(1.,up(b[i]/m));
  }
  int t=0;double ub=1e50;bool pass=false;
  for(t=1;t<=LIMIT;t++){
   if(dot(b,h,true)>60 || *max_element(l.begin(),l.end())<=0)break;
   Mat H;V g,y,tmp;
   corner(B,b,l,g,tmp,H);corner(B,b,h,tmp,y,H);
   m=max(m,dn(sqrt(dot(g,g,false))));M=min(M,up(sqrt(dot(y,y,true))));
   for(int i=0;i<N;i++){
    if(h[i]>0)m=max(m,dn(g[i]/h[i]));
    if(l[i]>0)M=min(M,up(y[i]/l[i]));
   }
   assert(m<=M);
   ub=ratio(g,H,b,m);
   if(ub<1)pass=true;
   double L=dot(l,l,false),Vh=dot(h,h,true);
   assert(L<=1 && Vh>=1);
   for(int i=0;i<N;i++){
     double a=dn(1-up(Vh-prod(h[i],h[i])));
     double z=dn(L-mul(l[i],l[i]));
     l[i]=max({l[i],dn(g[i]/M),dn(sqrt(a))});
     h[i]=min({h[i],up(y[i]/m),up(sqrt(up(1-z)))});
     assert(l[i]<=h[i]);
   }
   if(pass&&t>=5)break;
  }
  sort(h.begin(),h.end(),greater<double>());
  double c=up(mul(h[0],h[0])+mul(h[1],h[1])),q4=0;
  for(double a:h)q4=up(q4+mul(mul(a,a),mul(a,a)));
  cout<<key<<','<<pass<<','<<min(t,LIMIT)<<','<<ub<<','<<m<<','<<c<<','<<q4<<','<<F;
#ifdef ENTRY
  cout<<','<<entry;
#endif
  cout<<endl;
 }
}
