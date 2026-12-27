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
#define LIMIT 24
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
Jet jet(const V&b,const V&u,bool high,Q*coef=nullptr){
 V a;double L[31]={},ss[31]={};
 for(int i=0;i<N;i++)a[i]=high?mul(b[i],u[i]):prod(b[i],u[i]);
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
  int k=15+i-j;
  L[k]=high?up(L[k]+mul(a[i],a[j])):dn(L[k]+prod(a[i],a[j]));
  ss[i+j]=up(ss[i+j]+mul(a[i],a[j]));
 }
 double F=1,p[16]={1},q[31]={.5};
 double v[1505]={1};
 if(coef)(*coef)[0]=1;
 int cutoff[20]={15,20,25,30,34,39,43,47,52,56,60,64,68,73,77,81,85,89,93,97};
 double height=dot(b,u,true);assert(height<=60);
 int e=0;while(height>3*(e+1))e++;
 int cap=coef?K:cutoff[e];
#ifdef FULL
 cap=K;
#endif
 for(int k=1;k<=cap;k++){
  double t[1505]={};
  int l=15*min(k,cap-k),prev=15*min(k-1,cap-k+1);
  for(int j=-15;j<=15;j++){
   double z=L[15+j];
   int end=min(l,prev+j);
   if(high){for(int i=0;i<=end;i++)t[i]=up(t[i]+mul(z,v[abs(i-j)]));}
   else{for(int i=0;i<=end;i++)t[i]=dn(t[i]+prod(z,v[abs(i-j)]));}
  }
  for(int i=0;i<=l;i++)v[i]=high?up(t[i]/(4*k*k)):dn(t[i]/(4*k*k));
  F=high?up(F+v[0]):dn(F+v[0]);
  if(coef)(*coef)[k]=v[0];
  if(k<cap)for(int i=0;i<16;i++)p[i]=high?up(p[i]+up(v[i]/(k+1))):dn(p[i]+dn(v[i]/(k+1)));
  if(high&&k<cap-1)for(int i=0;i<=30;i++)q[i]=up(q[i]+up(v[i]/((k+1)*(k+2))));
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
V bestvector;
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
  if(up(top/mu)<best)bestvector=v;
  best=min(best,up(top/mu));
  v=w;
 }
 return best;
}

// Shape p=12*h/hmax, x=max b, s=x/12, b=s p. Every jet differentiates F_p.
Q translate(Q a,double t,bool high) {
 // Horner in 't+z'
 for(int j=K-1;j>=0;j--)
  for(int i=j;i<K;i++)
    a[i]=high?up(a[i]+mul(t,a[i+1])):dn(a[i]+prod(t,a[i+1]));
 return a;
}
double logfloor(double z){
 if(z<=1)return 0;
 int k; double t=2*frexp(z,&k); --k;
 return dn(prod(.69314718055994,k)+dn(2*dn(t-1)/up(t+1)));
}
struct Profile{
 string name;
 V B,b; Q f,q,del[N];
 double M;
 void init(){
   M=up(sqrt(dot(b,b,true)));assert(M<49);
   V v; for(int i=0;i<N;i++)v[i]=dn(B[i]/M);
   jet(B,v,false,&f);q=weights(b);
   for(int i=0;i<N;i++){
     V a=b;a[i]=0;del[i]=weights(a);del[i][0]=up(del[i][0]+1e-12);
   }
 }
 int check(double x0,double x1,double&ub,double&ip,double&mass){
   double sl=dn(x0/12),sh=up(x1/12),y=prod(sl,sl);
   Q P=translate(f,y,false);
   double margin=0;
#ifdef UNIFORM
   // Validate the raw MRT score and one normalized gradient step from uniform
   // against the same slightly reduced score, via convexity and normalized vectors.
   {
     V u,v,g0,d,g1,h0,h1;
     double mlo=dn(sqrt(dot(B,B,false)));
     for(int seed=0;seed<2;seed++){
       for(int i=0;i<N;i++){
         u[i]=prod(sl,seed?dn(B[i]/M):.25);
         v[i]=mul(sh,seed?up(b[i]/mlo):.25);
       }
       Jet A=jet(B,u,false),D=jet(B,u,true);
       Jet C=jet(b,v,false),E=jet(b,v,true);
       for(int i=0;i<N;i++){
         (seed?h0:g0)[i]=dn(A.g[i]/D.F);
         (seed?h1:g1)[i]=up(E.g[i]/C.F);
       }
     }
     for(int i=0;i<N;i++){
       double delta=max(h1[i]-g0[i],g1[i]-h0[i]);assert(delta>=0);d[i]=up(delta);
     }
     double ng=dn(sqrt(dot(g0,g0,false)));
     assert(ng>0);
     margin=up(mul(sh,dot(d,d,true))/(2*ng));
   }
#endif
   for(auto a:P) assert(a>0&&isfinite(a));
   double m=dn(dn(logfloor(P[0])-margin)/sl),U=M;
   if(margin>0){
      if(margin>=8||m<=0)return 0;
      double factor=dn(1-margin/16);
      for(int j=0;j<4;j++)factor=prod(factor,factor);
      for(double&r:P)r=prod(factor,r);
   }
   assert(m>0);
   // Also use one common Euler bound for every s, by translating the numerator.
   for(int k=1;k<=K;k++){
     if(2*k<=m*sh)continue;
     Q a={};for(int n=0;n<k;n++)a[n]=mul(2*(k-n),q[n]);
     a=translate(a,y,true);
     double z=0;for(int n=0;n<k;n++)z=max(z,up(a[n]/P[n]));
     m=max(m,dn(dn(2*k-z)/sh));
     if(z>2*k+10)break;
   }
   V l,h;
   for(int i=0;i<N;i++){
     Q c=translate(del[i],y,true);
     double z=0;
     for(int n=0;n<=K;n++)z=max(z,up(c[n]/P[n]));
     l[i]=dn(dn(2*dn(1-z)/up(1+z))/mul(sh,b[i]));
     h[i]=min(1.,up(b[i]/m));
   }
   double last=1e100;
   for(int t=1;t<=LIMIT;t++){
     if(*max_element(l.begin(),l.end())<=0)break;
     Mat H;V g,z,L,Hh;
     for(int i=0;i<N;i++){L[i]=prod(sl,l[i]);Hh[i]=mul(sh,h[i]);}
     if(dot(b,Hh,true)>60)break;
     // Tilted cosine moments are increasing. Each endpoint uses its own denominator.
     Jet J0=jet(B,L,false),J1=jet(B,L,true);
     Jet J2=jet(b,Hh,false),J3=jet(b,Hh,true);
     for(int i=0;i<N;i++){
       g[i]=dn(J0.g[i]/J1.F);
       z[i]=min(b[i],up(J3.g[i]/J2.F));
       for(int j=0;j<N;j++)H[i][j]=up(J3.H[i][j]/J2.F);
     }
     m=max(m,dn(sqrt(dot(g,g,false))));U=min(U,up(sqrt(dot(z,z,true))));
     for(int i=0;i<N;i++){
       if(h[i]>0)m=max(m,dn(g[i]/h[i]));
       if(l[i]>0)U=min(U,up(z[i]/l[i]));
     }
     assert(m<=U);
     ub=ratio(g,H,b,dn(m/sh));
     if(ub<1){
       ip=mass=0;
       for(double a:h)ip=up(ip+mul(mul(a,a),mul(a,a)));
       mass=*min_element(l.begin(),l.end());
       cerr<<setprecision(17)<<name<<','<<x0<<','<<x1<<','<<t<<','<<ub<<','<<m<<','<<margin;
       for (auto vals:{l,h,bestvector})for(auto x:vals)cerr<<','<<x;cerr<<endl;
       return t;
     }
     if(t>3&&ub>last*.99999)return 0;
     last=ub;
     double L2=dot(l,l,false),H2=dot(h,h,true);
     assert(L2<=1&&H2>=1);
     for(int i=0;i<N;i++){
       double a=dn(1-up(H2-prod(h[i],h[i])));
       double d=dn(L2-mul(l[i],l[i]));
       l[i]=max({l[i],dn(g[i]/U),dn(sqrt(a))});
       h[i]=min({h[i],up(z[i]/m),up(sqrt(up(1-d)))});
       assert(l[i]<=h[i]);
     }
   }
   return 0;
 }
};
int main(){
 static_assert(numeric_limits<double>::is_iec559&&sizeof(double)==8);
 assert(fegetround()==FE_TONEAREST);
 volatile double sub=numeric_limits<double>::denorm_min();
 assert(2*sub>sub&&up(0)==sub&&dn(1)<1&&up(1)>1);
 Profile p;double x,y;string key;
 cout<<setprecision(17);
 while(cin>>key>>x>>y){
   if(key!=p.name){
     p.name=key;
     for(V*z:{&p.B,&p.b})for(double &a:*z){long long q;cin>>q;assert(q>0&&q<(1LL<<53));a=ldexp(double(q),-42);}
     assert(cin);p.init();
   }
   assert(x>0&&x<=y&&y<=12);
   double ub=1e50,ip=0,m=0;
   int k=p.check(x,y,ub,ip,m);
   cout<<key<<','<<x<<','<<y<<','<<k<<','<<ub<<','<<ip<<','<<m<<endl;
 }
}
