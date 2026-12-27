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
struct Solution{V b;double score;};
int main(int argc,char**argv){
 int mode=atoi(argv[1]);rng.seed(808+mode);
 V init={.995,1,.36,.51,.51,.51,.51,.51,.51,.51,.51,.51,.51,.36,.998,.994};
 for(double&d:init)d*=2.26;
 vector<Solution>pop{{init,.0000001}};double bestscore=0;
 for(int it=0;it<7500;it++){
  V b=pop[(size_t)(pop.size()*pow(ur(),2))].b;
  double eps=pow(10,-3.4+2.15*ur());
  for(int k=0;k<8;k++)if(ur()<.35){
    double v=eps*(ur()-.5);
    b[k]+=v;
    b[15-k]+=(ur()<.88?v:0);
  }
  double w=eps*(ur()-.5);
  for(int j=3;j<13;j++)b[j]+=w;
  for(double&d:b)d=round(d*1.e5)/1.e5;
  if(*min_element(b.begin(),b.end())<.23||*max_element(b.begin(),b.end())>3)continue;
  V start;start.fill(.001);start[1]+=sqrt(.5);start[14]+=sqrt(.5);
  Val v=assess(b,b,128,400,1e-8);
  Val u=assess(b,start,128,400,1e-8);
  if(dist(v.u,u.u)<.06||v.d>=u.d)continue;
  u=assess(b,u.u,128,1000,1e-9);v=assess(b,v.u,128,1000,1e-9);
  if(u.w[1]>5e-7||v.w[1]>5e-7)continue;
  double gap=100*(1-v.d/u.d);
  double mn=*min_element(u.u.begin(),u.u.end());
  double score=(mode==0?min(mn,.033)*min(mn,.033)*min(mn,.033)*gap*1e6:gap+60*min(0.,mn-.033));
  if(gap<=0||u.n<4.02||score<=0)continue;
  if(score>bestscore){
     bestscore=score;cout<<setprecision(8)<<"found "<<it<<" gap "<<gap<<" mn "<<mn<<" eff "<<u.n<<" "<<v.n<<" c2 "<<u.c<<" "<<v.c<<" b ";
     for(double d:b)cout<<d<<",";cout<<endl;
  }
  bool unique=true;for(auto s:pop)if(abs(s.score-score)<1e-10)unique=false;
  if(!unique)continue;
  pop.push_back({b,score});sort(pop.begin(),pop.end(),[](Solution a,Solution b){return a.score>b.score;});if(pop.size()>25)pop.pop_back();
 }
}
