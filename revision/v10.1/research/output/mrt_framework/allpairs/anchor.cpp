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
 A x=w.b,g={},h=x,t={};t[0]=1;g[0]=.90;g[7]=g[8]=g[15]=.26;
 auto a=step(x,t,0);double J=step(x,g,120,128);
 if(J<a+.001||g[7]<.06||g[8]<.06||g[15]<.06)return -1;
 auto V=step(x,h,140,128);
 if(V>=J-.0001||linear(g,h)>.996)return -1;
 for(int i:{7,8,15}){
  A v=pairseed(0,i);
  auto z=step(x,v,180,128);if(z>=J-.0001||linear(g,v)>.996)return -1;else V=max(z,V);
 }
 auto rel=100*(1-dc2(max(a,V))/dc2(J));if(rel<.3)return -1;
 V=max(a,step(x,h,500,128,1e-8));if(linear(h,g)>.98)return -1;
 if(step(x,h,0,128)<V-.0000001)return -1;
 if(linear(h,h)<.999)return -1;
 for(int i=1;i<16;i++){
  A v=pairseed(0,i);if(step(x,v,55,128)>J-.0001||linear(g,v)>.987)return -1;
  if(v[0]<.985)return -1;
 }
 auto score=100*(1-dc2(V)/dc2(J));return score;
}
int main(int argc,char**argv){
 rng.seed(atoi(argv[1]));int m=atoi(argv[2]);
 vector<Link> saved;A x={4.2279,1.2195,1.4524,1.433,1.3395,1.4503,.6464,2.5495,2.6045,.9226,1.7473,1.3343,1.2801,.9095,1.7009,2.6654};
 saved.push_back(Link{K{0,7,8,15},x,.01});
 for(int j=0;j<m;j++){
  Link T=saved[int(pow(rr(),1.4)*saved.size())];
  double rate=.001+.1*pow(rr(),2.);
  for(double&u:T.b)if(rr()<.16)u=round(max(.09,u*exp(rate*zz()))*1000)/1000;
  double x=T.b[0];
  if(x>6.1)continue;
  double lim=sqrt(4*marginal(x,1))*.985;
  if(*max_element(T.b.begin()+1,T.b.end())>lim)continue;
  double s=fitness(T);T.score=s;
  if(s<.05)continue;
  if(none_of(saved.begin(),saved.end(),[&](Link s){return s.b==T.b;})){
    if(s>saved[0].score){
     cout<<"best "<<j<<" "<<s<<" x ";for(auto k:T.b)cout<<k<<" ";cout<<endl;
    }
    saved.push_back(T);
    sort(saved.begin(),saved.end(),[](Link s,Link t){return s.score>t.score;});if(saved.size()>20)saved.resize(20);
  }
 }
}
