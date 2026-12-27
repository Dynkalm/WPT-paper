// Fast search for feasible competitors only. Certificates use a different evaluator.
#include <cmath>
#include <algorithm>
#include <chrono>
using namespace std;
constexpr int N=16,M=256;
struct Basis{
 double C[M/2+1][N],D[M/2+1][N];
 Basis(){for(int k=0;k<=M/2;k++)for(int j=0;j<N;j++){
 double a=6.2831853071795864769*k*j/M;
 C[k][j]=cos(a);D[k][j]=sin(a);}}
} t;
inline double unit(double *v){double s=0;for(int i=0;i<N;i++)s+=v[i]*v[i];
 s=sqrt(s);if(s>0)for(int i=0;i<N;i++)v[i]/=s;return s;}
inline double fg(const double*b,const double*u,double*g,int m){
 double a[N],f=0;for(int i=0;i<N;i++){a[i]=b[i]*u[i];g[i]=0;}
 for(int k=0;k<=M/2;k+=M/m){
  double x=0,y=0;for(int i=0;i<N;i++){x+=a[i]*t.C[k][i];y+=a[i]*t.D[k][i];}
  double r=(x*x+y*y)*.25,z=1,p=1,s=1;
  for(int n=1;n<=96;n++){z*=r/(n*n);s+=z;p+=z/(n+1);if(z<s*1.e-17)break;}
  double w=(k==0||k==M/2)?1:2;
  f+=w*s;
  for(int i=0;i<N;i++)g[i]+=w*p*(x*t.C[k][i]+y*t.D[k][i]);
 }
 for(int i=0;i<N;i++)g[i]*=b[i]/(2*f);return log(f/m);
}
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
API void solve(const double*b,double*u,double*res,int cap,double tol,int grid,int mask){
 auto start=chrono::steady_clock::now();double g[N],L=0,d=1,mu=0;
 unit(u);
 int it=0;
 for(;;){
  L=fg(b,u,g,grid);
  for(int i=0;i<N;i++)g[i]=(mask>>i&1)?max(0.,g[i]):0;
  mu=unit(g);d=0;for(int i=0;i<N;i++)d+=(g[i]-u[i])*(g[i]-u[i]);
  if(d<=tol*tol||it==cap)break;
  copy(g,g+N,u);it++;
 }
 res[0]=L;res[1]=sqrt(d);res[2]=mu;res[3]=it;res[4]=chrono::duration<double>(chrono::steady_clock::now()-start).count();
}

inline double marginal(double x,double p){
 double r=x*x*p*.25,z=1,f=1,h=1;
 for(int n=1;n<=60;n++){z*=r/(n*n);h+=z/(n+1);f+=z;if(z<1e-17*f)break;}
 return x*x*h/(4*f);
}
API double allocate(const double*b,double*u){
 auto start=chrono::steady_clock::now();
 int i=0,j=1;
 if(b[j]>b[i])swap(i,j);
 for(int k=2;k<N;k++){if(b[k]>b[i]){j=i;i=k;}else if(b[k]>b[j])j=k;}
 double p=0;
 if(marginal(b[j],0)>marginal(b[i],1)){
  double l=0,h=1;
  for(int k=0;k<42;k++){
   p=.5*(l+h); if(marginal(b[j],p)>marginal(b[i],1-p))l=p;else h=p;
  }
 }
 for(int k=0;k<N;k++)u[k]=0;
 u[i]=sqrt(1-p);u[j]=sqrt(p);
 return chrono::duration<double>(chrono::steady_clock::now()-start).count();
}
