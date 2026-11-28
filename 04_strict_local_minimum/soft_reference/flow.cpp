#include <algorithm>
#include <array>
#include <cmath>
#include <cfloat>
#include <stdexcept>
#include <cstdio>
using std::array;
constexpr int dim=12, order=12;
struct Box { double l=0,h=0; Box()=default; Box(double x):l(x),h(x){} Box(double a,double b):l(a),h(b){} };
inline double lo(double v){return std::nextafter(v,-INFINITY);}
inline double hi(double v){return std::nextafter(v,INFINITY);}
inline bool zero(const Box &a){return a.l==0 && a.h==0;}
inline Box operator+(Box a,Box b){if(zero(a))return b;if(zero(b))return a;return {lo(a.l+b.l),hi(a.h+b.h)};}
inline Box operator-(Box a){return {-a.h,-a.l};}
inline Box operator-(Box a,Box b){return a+(-b);}
inline Box operator*(Box a,Box b){
 if(zero(a)||zero(b))return Box(0);
 double x=a.l*b.l,y=a.l*b.h,z=a.h*b.l,w=a.h*b.h;
 return {lo(std::min({x,y,z,w})),hi(std::max({x,y,z,w}))};}
inline Box inv(Box a){if(!(a.l>0||a.h<0))throw std::runtime_error("division across zero");return {lo(1/a.h),hi(1/a.l)};}
inline Box operator/(Box a,Box b){return a*inv(b);}
inline Box root(Box a){if(a.l<=0)throw std::runtime_error("sqrt not positive");return {lo(std::sqrt(a.l)),hi(std::sqrt(a.h))};}
inline double mag(Box a){return std::max(-a.l,a.h);}
inline Box pad(Box a){double d=hi(.12*(a.h-a.l)+1e-19);return {lo(a.l-d),hi(a.h+d)};}
inline Box hull(Box a,Box b){return {std::min(a.l,b.l),std::max(a.h,b.h)};}
inline bool has(Box a,Box b){return a.l<=b.l && a.h>=b.h;}
struct Dual{Box x;array<Box,dim> dx{}; Dual()=default; Dual(double a):x(a){} Dual(Box a):x(a){};};
inline Dual operator+(const Dual&a,const Dual&b){Dual c(a.x+b.x);for(int i=0;i<dim;i++)c.dx[i]=a.dx[i]+b.dx[i];return c;}
inline Dual operator-(const Dual&a){Dual c(-a.x);for(int i=0;i<dim;i++)c.dx[i]=-a.dx[i];return c;}
inline Dual operator-(const Dual&a,const Dual&b){return a+(-b);}
inline Dual operator*(const Dual&a,const Dual&b){Dual c(a.x*b.x);for(int i=0;i<dim;i++)c.dx[i]=a.dx[i]*b.x+a.x*b.dx[i];return c;}
inline Dual operator/(const Dual&a,const Dual&b){Box bi=inv(b.x);Dual c(a.x*bi);for(int i=0;i<dim;i++)c.dx[i]=(a.dx[i]-c.x*b.dx[i])*bi;return c;}
inline Dual root(const Dual&a){Dual c(root(a.x));auto factor=inv(Box(2)*c.x);for(int i=0;i<dim;i++)c.dx[i]=factor*a.dx[i];return c;}

// Taylor coefficients in the local rescaled time u in [0,1].
static int deg;
template<class T>struct Series {array<T,order+1> c{};Series()=default;Series(T a){c[0]=a;}};
template<class T>Series<T> operator+(const Series<T>&a,const Series<T>&b){Series<T>z;for(int n=0;n<=deg;n++)z.c[n]=a.c[n]+b.c[n];return z;}
template<class T>Series<T> operator-(const Series<T>&a){Series<T>z;for(int n=0;n<=deg;n++)z.c[n]=-a.c[n];return z;}
template<class T>Series<T> operator-(const Series<T>&a,const Series<T>&b){return a+(-b);}
template<class T>Series<T> operator*(const Series<T>&a,const Series<T>&b){Series<T>z;for(int n=0;n<=deg;n++)for(int j=0;j<=n;j++)z.c[n]=z.c[n]+a.c[j]*b.c[n-j];return z;}
template<class T>Series<T> operator/(const Series<T>&a,const Series<T>&b){Series<T>z;for(int n=0;n<=deg;n++){T v=a.c[n];for(int j=0;j<n;j++)v=v-z.c[j]*b.c[n-j];z.c[n]=v/b.c[0];}return z;}
template<class T>Series<T> root(const Series<T>&a){Series<T>z(root(a.c[0]));for(int n=1;n<=deg;n++){T v=a.c[n];for(int j=1;j<n;j++)v=v-z.c[j]*z.c[n-j];z.c[n]=v/(z.c[0]*T(2));}return z;}
template<class T>using Vec=array<T,dim>;
template<class T>Vec<T> field(const Vec<T>&y,T k){
 Vec<T> f;T vx[2],zx[2],den=T(0),num=T(0);
 for(int j=0;j<2;j++){int n=3*j, m=n+6;T q=j?k:T(1), s=root(y[n+1]*y[n+1]+y[n+2]*y[n+2]);vx[j]=y[n+1]/s;zx[j]=y[n+2]/s;
  num=num+q*q*(-T(2)*y[n]*zx[j]-y[m+2]);den=den+q*zx[j]*zx[j]/s;}
 T omega=num/den;
 for(int j=0;j<2;j++){int n=3*j,m=n+6;T q=j?k:T(1);
  f[n]=-omega*y[n+1];f[n+1]=omega*y[n]+q*y[n+2];f[n+2]=-q*y[n+1];
  f[m]=-omega*y[m+1];f[m+1]=omega*y[m]+q*y[m+2]+q*y[n]*zx[j];
  f[m+2]=-q*y[m+1]-q*y[n]*vx[j];}
 return f;}
template<class T>Vec<Series<T>> jets(const Vec<T>&y,Box step,int n){
 using S=Series<T>;Vec<S> a;for(int i=0;i<dim;i++)a[i].c[0]=y[i];
 for(int j=0;j<n;j++){deg=j;auto f=field(a,S(T(root(Box(2)))));auto factor=T(step/Box(j+1));for(int i=0;i<dim;i++)a[i].c[j+1]=f[i].c[j]*factor;}
 return a;}
Vec<Dual> ident(const Vec<Box>&y){Vec<Dual> d;for(int i=0;i<dim;i++){d[i]=Dual(y[i]);d[i].dx[i]=1;}return d;}
Vec<Box> tube(const Vec<Box>&y,Box dt){
 auto f=field(y,root(Box(2)));Box t(0,dt.h);Vec<Box>b;
 for(int i=0;i<dim;i++)b[i]=pad(y[i]+f[i]*t);
 for(int j=0;j<70;j++){f=field(b,root(Box(2)));bool ok=true;
  for(int i=0;i<dim;i++){auto w=y[i]+f[i]*t;if(!has(b[i],w)){ok=false;b[i]=pad(hull(b[i],w));}}
  if(ok)return b;}
 throw std::runtime_error("state Picard did not close");}
Vec<Dual> derivtube(const Vec<Box>&b,Box dt){
 auto d=ident(b), J=field(d,Dual(root(Box(2)))); double T[dim][dim],Z[dim][dim]={};
 for(int i=0;i<dim;i++)for(int j=0;j<dim;j++){T[i][j]=hi(dt.h*mag(J[i].dx[j]));Z[i][j]=hi(1.1*T[i][j]+1e-24);}
 for(int it=0;it<80;it++){
  bool ok=true;double W[dim][dim];
  for(int i=0;i<dim;i++)for(int j=0;j<dim;j++){
   double s=T[i][j];for(int k=0;k<dim;k++)s=hi(s+hi(T[i][k]*Z[k][j]));
   W[i][j]=s;if(s>Z[i][j])ok=false;}
  if(ok){for(int i=0;i<dim;i++)for(int j=0;j<dim;j++)d[i].dx[j]=Box(i==j?1.:0.)+Box(-Z[i][j],Z[i][j]);return d;}
  for(int i=0;i<dim;i++)for(int j=0;j<dim;j++)if(W[i][j]>Z[i][j])Z[i][j]=hi(1.12*W[i][j]+1e-24);
 }
 throw std::runtime_error("derivative tube did not close");}
extern "C" int stepflow(const double *center,const double *radii, double dtl,double dth,int degree,int jacorder,double *centerout,double *errout,double *jlo,double *jhi,double *arc){
 try{Box dt(dtl,dth);Vec<Box>c,b;for(int i=0;i<dim;i++){c[i]=center[i];b[i]=c[i]+Box(-radii[i],radii[i]);}
  auto T=tube(b,dt);auto D=derivtube(T,dt);
  auto ct=jets(c,dt,degree-1),tail=jets(T,dt,degree);
  for(int i=0;i<dim;i++){Box w(0);for(int n=0;n<degree;n++)w=w+ct[i].c[n];w=w+tail[i].c[degree];
    centerout[i]=w.l+(w.h-w.l)/2; errout[i]=hi(std::max(centerout[i]-w.l,w.h-centerout[i]));}
  // Integrate true optical-arc cost on the entire parameter box. Point
  // trajectory quadrature and Lipschitz propagation of initial-state width
  // are bounded separately to avoid dependency in the high-order jets.
  auto speed=[&](const Vec<Series<Box>>&a,int n){deg=n;return root(a[1]*a[1]+a[2]*a[2])+Series<Box>(root(Box(2)))*root(a[4]*a[4]+a[5]*a[5]);};
  auto rate=speed(ct,degree-2);Box quadrature(0);
  for(int k=0;k<degree-1;k++)quadrature=quadrature+rate.c[k]/Box(k+1);
  quadrature=quadrature+speed(tail,degree-1).c[degree-1]/Box(degree);
  Box cost_slack(0);
  for(int i : {1,2,4,5}){
   Box z(0);for(int j=0;j<dim;j++)z=z+Box(mag(D[i].dx[j]))*Box(radii[j]);
   cost_slack=cost_slack+z*(i<3?Box(1):root(Box(2)));
  }
  auto qarc=dt*(quadrature+Box(-cost_slack.h,cost_slack.h));arc[0]=qarc.l;arc[1]=qarc.h;
  auto dc=jets(ident(b),dt,jacorder-1);auto dr=jets(D,dt,jacorder);
  for(int i=0;i<dim;i++)for(int j=0;j<dim;j++){Box w(0);for(int n=0;n<jacorder;n++)w=w+dc[i].c[n].dx[j];w=w+dr[i].c[jacorder].dx[j];jlo[i*dim+j]=w.l;jhi[i*dim+j]=w.h;}
  return 0;
 }catch(const std::exception &e){return 1;}}
extern "C" int getfield(const double*l,const double*h,double*ol,double*oh){
 try{Vec<Box>b;for(int i=0;i<dim;i++)b[i]={l[i],h[i]};auto f=field(b,root(Box(2)));for(int i=0;i<dim;i++){ol[i]=f[i].l;oh[i]=f[i].h;}return 0;}
 catch(...){return 1;}}
extern "C" int tube_final(const double*l,const double*h,double r,double*ol,double*oh,double*fl,double*fh,double*jj){
 try{
 Vec<Box>b;for(int i=0;i<dim;i++)b[i]=Box(l[i],h[i]);auto y=b;auto f=field(y,root(Box(2)));Box time(-r,r);
 for(int i=0;i<dim;i++)y[i]=pad(b[i]+f[i]*time);
 for(int n=0;n<50;n++){f=field(y,root(Box(2)));bool ok=true;
 for(int i=0;i<dim;i++){auto z=b[i]+time*f[i];if(!has(y[i],z)){ok=false;y[i]=pad(hull(y[i],z));}}
 if(ok){auto D=field(ident(y),Dual(root(Box(2))));for(int i=0;i<dim;i++){ol[i]=y[i].l;oh[i]=y[i].h;fl[i]=D[i].x.l;fh[i]=D[i].x.h;for(int j=0;j<dim;j++)jj[i*dim+j]=mag(D[i].dx[j]);}return 0;}}
 return 2;}catch(...){return 1;}}
// Dense time Taylor extension (including auxiliary coefficients) with interval
// initial state in the whole box and highest coefficient on its full Picard tube.
template<class T>std::array<T,19> auxout(const Vec<T>&y,T k){
 std::array<T,19>f;for(int i=0;i<12;i++)f[i]=y[i];T den(0),num(0);
 for(int j=0;j<2;j++){
   int n=3*j,m=n+6;T q=j?k:T(1),s=root(y[n+1]*y[n+1]+y[n+2]*y[n+2]);
   T vz=y[n+1]/s,zz=y[n+2]/s;
   f[12+2*j]=-zz;f[13+2*j]=vz; f[16+j]=s;
   den=den+q*zz*zz/s;num=num+q*q*(-T(2)*y[n]*zz-y[m+2]);
 }
 f[18]=num/den;return f;
}
extern "C" int dense_raw(const double *center,const double *radii,double dt,int n,double *out){
 try{
  Vec<Box>b;
  for(int i=0;i<dim;i++)b[i]=Box(center[i])+Box(-radii[i],radii[i]);
  auto T=tube(b,Box(dt));auto s=jets(b,Box(dt),n-1);deg=n-1;
  auto c=auxout(s,Series<Box>(root(Box(2))));
  auto st=jets(T,Box(dt),n);deg=n;auto r=auxout(st,Series<Box>(root(Box(2))));
  for(int i=0;i<19;i++)for(int j=0;j<=n;j++){
    Box a=(j==n?r[i].c[j]:c[i].c[j]);
    int off=2*(i*(n+1)+j);out[off]=a.l;out[off+1]=a.h;
  }
  return 0;
 }catch(const std::exception &e){return 1;}
}
