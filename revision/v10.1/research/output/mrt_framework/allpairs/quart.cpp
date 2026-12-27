#include "../../mrt_recovery/engine.cpp"
#include <array>
#include <random>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <vector>
#include <iostream>
using A=array<double,16>;using K=array<int,4>;
mt19937_64 rng;
double rr(){return generate_canonical<double,32>(rng);}
double zz(){normal_distribution<double>n;return n(rng);}
A pairseed(int i,int j,double ep=.001){A u;u.fill(ep);u[i]+=.7071067811865476;u[j]+=.7071067811865476;return u;}
double step(A b,A&v,int n=110,int g=64,double tol=2e-6){double r[5];solve(b.data(),v.data(),r,n,tol,g,65535);return r[0];}
struct Link{K q;A b;double score=0;};
double c2(A v){sort(v.begin(),v.end(),greater<double>());return v[0]*v[0]+v[1]*v[1];}
double linear(A u,A v){return inner_product(u.begin(),u.end(),v.begin(),0.);}
double dc2(double L){double y=L/2;for(int k=0;k<9;k++)y-=(y+log1p(3.394125*y)-L)/(1+3.394125/(1+3.394125*y));return y*y*.027153*.027153*1e9/1600;}
double fitness(Link &w){
 auto [a,b,c,d]=w.q;
 A x=w.b,g={},h=x,t={};t[a]=1;g[a]=.90;g[b]=g[c]=g[d]=.26;
 double J=step(x,g,220,128);
 if(J<step(x,t,0)-.00001||g[b]<.06||g[c]<.06||g[d]<.06)return -1;
 auto V=step(x,h,210,128);
 if(V>=J-1e-6||linear(g,h)>.996)return -1;
 vector<pair<int,int>>starts={{b,c},{b,d},{c,d},{a,b},{a,c},{a,d}};int n=0;
 double err=0;
 for(auto [i,j]:starts){
  A v=pairseed(i,j);
  auto z=step(x,v,180,128);if(z>=J-1e-6||linear(g,v)>.996)n++;else V=max(z,V);
 }
 if(!n){
  A y=x;J=step(x,g,2800,128,1e-10);
  V=max(step(x,t,0),step(x,y,2800,128,1e-10));
  int good=0;vector<pair<int,int>>success;
  for(int i=0;i<15&&V<J-1e-6;i++)for(int j=i+1;j<16&&V<J-1e-6;j++){
   A u=pairseed(i,j);
   double f=step(x,u,220,128,1e-7);
   if(f>J-1e-5||linear(g,u)>.985) f=step(x,u,3200,128,1e-10);
   if(f>=J-1e-6){success.push_back({i,j});good++;if(good>6)return -1;}
  }
  if(V>=J-1e-6)return -1;
  cout<<"found "<<good<<" gap "<<100*(1-dc2(V)/dc2(J))<<" q "<<a<<" "<<b<<" "<<c<<" "<<d<<" x ";
  for(auto k:x)cout<<k<<" ";cout<<"hits ";for(auto [i,j]:success)cout<<i<<" "<<j<<" ";cout<<endl;
  return 100.0-good;
 }
 return 10.-n+min(.9,100*(1-dc2(V)/dc2(J)));
}
int main(int argc,char**argv){
 rng.seed(atoi(argv[1]));int m=atoi(argv[2]);
 int count=0,stat[10]={};vector<Link> saved;
 for(int j=0;j<m;j++){
  if(j%10000==0){cerr<<"n="<<j<<" ";for(int q:stat)cerr<<q<<" ";cerr<<endl;}
  double x=1.17+rr()*3.4;
  double alpha=sqrt(4*marginal(x,1)/(x*x));
  int s=1+rng()%7,t=s+1+rng()%(15-s),l;
  if(s+t>15||t==2*s)continue;
  l=rng()%(16-s-t);
  K z={l,l+s,l+t,l+s+t};if(rr()<.35){swap(z[0],z[1]);swap(z[2],z[3]);}
  auto [a,b,c,d]=z;
  A g={};double k=rr()*.78+.12;
  for(double &h:g)h=max(.07,min(alpha-.024,k*alpha*(.6+rr()*.8)));
  if(rr()<.5){int j=rng()%16;g[j]=alpha+rr()*.07;}
  double w=alpha-(.015+.015*rr())*min(1.,x*.55);
  g[a]=1;g[b]=w+.025*zz();g[c]=w+.025*zz();g[d]=w+.025*zz();
  for(double&u:g)u=round(u*x*10000)/10000;
  Link T{z,g};
  if(rr()<.62&&saved.size()>0){
    T=saved[(int)(pow(rr(),1.5)*saved.size())];
    double rate=rr()*.16;
    for(double&u:T.b)if(rr()<.2)u=round(max(.09,u*exp(rate*zz()))*10000)/10000;
  }
  double score=fitness(T);if(score<0)continue;
  stat[max(0,min(9,(int)score))]++;
  T.score=score;
  if(score>0&&none_of(saved.begin(),saved.end(),[&](Link s){return s.b==T.b;})){
    count++;
    if(!saved.size()||score>saved[0].score){
     cout<<"best "<<j<<" "<<score<<" q ";for(auto i:T.q)cout<<i<<" ";cout<<" x ";for(auto k:T.b)cout<<k<<" ";cout<<endl;
    }
    saved.push_back(T);
    sort(saved.begin(),saved.end(),[](Link s,Link t){return s.score>t.score;});if(saved.size()>50)saved.resize(50);
  }
 }
}
