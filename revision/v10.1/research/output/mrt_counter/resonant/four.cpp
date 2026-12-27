#include "../../mrt_recovery/engine.cpp"
#include <random>
#include <iostream>
#include <iomanip>
#include <array>
#include <vector>
#include <cstdlib>
using V=array<double,16>;
mt19937 rng;
double u(){return rng()/double(rng.max());}
double z(){normal_distribution<double> n(0,1);return n(rng);}
double clamp2(double x,double v=0.10,double w=.99){return min(w,max(v,x));}
struct Seed{V r;double x;int j=11,k=5;double score=0,gap=0;int cap=0;};
double dc2(double L){
 double y=L/2;
 for(int k=0;k<9;k++)y-=(y+log1p(3.394125*y)-L)/(1+3.394125/(1+3.394125*y));
 return y*y*.027153*.027153*1e9/1600;
}
double fit(Seed& s,double rate,int use_m=64){
 V b=s.r,m=b,p={},a={},e={};e[0]=1;
 for(int k=0;k<N;k++){b[k]*=s.x;p[k]=a[k]=.001;}
 p[0]+=.7071067811865476;p[s.j]+=.7071067811865476;a[0]+=.7071067811865476;a[s.k]+=.7071067811865476;
 double w[5];int maxit=10000;
 solve(b.data(),a.data(),w,560,1e-8,use_m,65535);double best=w[0];
 solve(b.data(),m.data(),w,100,5e-7,use_m,65535);if(w[0]>=best-1.e-5)return 0;
 solve(b.data(),p.data(),w,100,5e-7,use_m,65535);if(w[0]>=best-1.e-5)return 0;
 int it=100;
 solve(b.data(),m.data(),w,1400,3e-8,128,65535);it=max(it,100+(int)w[3]);if(w[1]>1e-6||w[0]>=best-1.e-5)return 0;double ref=w[0];
 solve(b.data(),p.data(),w,2400,3e-8,128,65535);it=max(it,100+(int)w[3]);if(w[1]>1e-6||w[0]>=best-1.e-5)return 0;ref=max(ref,w[0]);
 solve(b.data(),e.data(),w,0,3e-8,128,65535);ref=max(ref,w[0]);
 solve(b.data(),a.data(),w,2400,3e-8,128,65535);
 double gap=100*(1-dc2(ref)/dc2(w[0])); s.gap=gap;s.cap=it;
 return gap/(1+rate*max(0,it-150)/1000.);
}
void dump(Seed a){
 cout<<setprecision(6)<<"gap "<<a.gap<<" maxit "<<a.cap<<" fitness "<<a.score<<" x "<<a.x<<" j "<<a.j<<" k "<<a.k<<" r [";
 for(int i=0;i<N;i++)cout<<(i?",":"")<<a.r[i];cout<<"]"<<endl;
}
int main(int argc,char**argv){
 rng.seed(atoi(argv[1]));double rate=atof(argv[2]);
 Seed c;
 c.r={1.,.19,.208,.452,.219,.744,.463,.444,.446,.503,.729,.756,.195,.487,.255,.69};
 c.x=2.84238027321111;
 vector<Seed>pop{c};double high=0;
 int rep=atoi(argv[3]);for(int n=0;n<rep;n++){
 auto r=pop[int(pow(u(),1.5)*pop.size())];
 double step=pow(10,-3+2.4*u());
 if(u()<.2 && argc>4)r.x=round(1000*clamp2(r.x+step*z(),1.17,5.9))/1000;
 if(u()<.25)for(int i:{r.j,r.k,15,2*r.k})r.r[i]=clamp2(r.r[i]+step*z());
 if(u()<.25){double w=z()*step;for(int i:{r.j,r.k,15,2*r.k})r.r[i]=clamp2(r.r[i]+w);}
 for(int i=1;i<16;i++)if(u()<.24)r.r[i]=clamp2(r.r[i]+step*z());
 if(u()<.2){int i=1+int(u()*15);if(i!=r.j&&i!=r.k)r.r[i]=clamp2(r.r[i]+step*5*z());}
 for(int i=1;i<16;i++)r.r[i]=round(1000*r.r[i])/1000;
 for(int i=1;i<16;i++)if(i!=r.j)r.r[r.j]=max(r.r[r.j],r.r[i]+.004);
 if(r.r[r.j]>=.99)continue;
 if(pop.size()==1){
 r=c;
 r.x=round(1000*(1.6+2.2*u()))/1000;
 double d0=sqrt(2*cyl_bessel_i(1,r.x)/(r.x*cyl_bessel_i(0,r.x)));
 double d=d0+u()*.045-.025;
 double g=round(1000*(.65+.45*u())*pow(2.831/r.x,.5))/1000;
 for(int l=1;l<16;l++)r.r[l]=round(1000*clamp2(c.r[l]*g))/1000;
 r.r[5]=round(1000*d)/1000;
 r.r[10]=round(1000*(d-u()*.05))/1000;
 r.r[15]=round(1000*(d-u()*.19))/1000;
 r.r[11]=round(1000*(d+.004+u()*.025))/1000;
 }
 double score=fit(r,rate,64);r.score=score;
 if(score<=0)continue;
 if(score>high){high=score;dump(r);}
 bool dup=false;for(auto&q:pop)if(abs(q.score-score)<1e-8)dup=true;
 if(dup)continue;pop.push_back(r);
 sort(pop.begin(),pop.end(),[](Seed a,Seed b){return a.score>b.score;});if(pop.size()>20)pop.pop_back();
 }
}
