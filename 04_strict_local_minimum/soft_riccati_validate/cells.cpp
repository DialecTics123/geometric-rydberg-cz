// An interval verification of the storage function inequality, cell by cell.
// IEEE binary64, nearest rounding, no contraction and no reassociation.
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <array>

const double eps=std::numeric_limits<double>::epsilon(), tiny=1e-300;
double up(double a){return std::nextafter(a, INFINITY);}
double down(double a){return std::nextafter(a,-INFINITY);}
struct I{
 double m=0,r=0;
 I()=default;
 I(double v):m(v),r(0){ if(!std::isfinite(v))throw std::domain_error("nonfinite scalar"); }
 I(double v,double w):m(v),r(w){if(!(std::isfinite(v)&&std::isfinite(w)&&w>=0))throw std::domain_error("bad center-radius interval");}
 double low()const{return down(m-r);}
 double high()const{return up(m+r);}
 static I lohi(double l,double h){
   if(!(std::isfinite(l)&&std::isfinite(h)&&l<=h))throw std::domain_error("bad input");
   if(l==h)return I(l);
   double m=(l+h)*.5;return {m,up(std::max(m-l,h-m))};
 }
};
I hull(I a,I b){return I::lohi(std::min(a.low(),b.low()),std::max(a.high(),b.high()));}
I inflate(double m,double r){return {m,(r+4*eps*std::abs(m)+tiny)*(1+8*eps)+tiny};}
I operator+(I a,I b){
 if(b.m==0 && b.r==0)return a;
 if(a.m==0 && a.r==0)return b;
 #ifdef ENDPOINT_CROSSCHECK
 return I::lohi(down(a.low()+b.low()),up(a.high()+b.high()));
#else
 return inflate(a.m+b.m,a.r+b.r);
#endif
}
I operator-(I a){return {-a.m,a.r};}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){
 if((a.m==0&&a.r==0)||(b.m==0&&b.r==0))return I(0);
 #ifdef ENDPOINT_CROSSCHECK
 double x=a.low()*b.low(),y=a.low()*b.high(),z=a.high()*b.low(),w=a.high()*b.high();
 return I::lohi(down(std::min({x,y,z,w})),up(std::max({x,y,z,w})));
#else
 return inflate(a.m*b.m,std::abs(a.m)*b.r+std::abs(b.m)*a.r+a.r*b.r);
#endif
}
I inverse(I a){
 double l=a.low(),h=a.high();
 if(!(l>0||h<0))throw std::domain_error("division through 0");
 return I::lohi(down(1/h),up(1/l));
}
I operator/(I a,I b){return a*inverse(b);}
I isqrt2(){double x=std::sqrt(2.);return I::lohi(down(x),up(x));}
using Vec=std::array<I,3>;
Vec cross(Vec a,Vec b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
Vec add(Vec a,Vec b){return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
Vec sub(Vec a,Vec b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
I dot(Vec a,Vec b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
constexpr int D=10,N=11;
using Matrix=std::array<std::array<I,N>,N>;
using Square=std::array<std::array<I,D>,D>;
using GMat=std::array<std::array<I,N>,D>;
struct Coeff{
 Matrix H{};
 GMat F{};
};
Coeff coefficients(const double* geo,int part,bool strong){
 I x[19];
 for(int i=0;i<19;i++)x[i]=I::lohi(geo[2*i],geo[2*i+1]);
 Coeff co;
 bool hold=part%3==1;
 Vec V[N]{},ex{I(1),I(0),I(0)};
 V[8][0]=1;
 if(!hold)V[10][1]=1;else if(part==4)V[9][1]=1;
 for(int k=0;k<2;k++){
   I q=k?isqrt2():I(1),s=x[16+k],om=x[18];
   Vec r{x[3*k],x[3*k+1],x[3*k+2]},P{x[6+3*k],x[7+3*k],x[8+3*k]},n{I(0),x[12+2*k],x[13+2*k]};
   Vec p=cross(P,r),nxp=sub(n,p),w0{q,I(0),-om};
   Vec rho[N]{};Vec dyn,w;
   I p0[N],p1[N];bool add_square=!k || (!hold && strong);
   for(int i=0;i<N;i++){
     Vec eta{};if(i>=3*k&&i<3*k+3)eta[i-3*k]=1;
     rho[i]=cross(eta,r);dyn=cross(w0,eta);
     for(int c=0;c<3;c++)co.F[3*k+c][i]=dyn[c]+q*V[i][c];
     co.F[6+k][i]=q*(dot(r,V[i])+rho[i][0]);
     if(add_square){
      w=add(cross(V[i],r),cross(ex,rho[i]));
      // n=(0,ny,nz) is unit whenever this positive term is retained.
      p0[i]=w[0];p1[i]=n[2]*w[1]-n[1]*w[2];
     }
   }
   I si;if(add_square)si=inverse(s);
   for(int i=0;i<N;i++)for(int j=0;j<=i;j++){
     I cij=-s*dot(rho[i],rho[j])+dot(nxp,add(cross(V[i],rho[j]),cross(V[j],rho[i])));
     if(add_square)cij=cij+si*(p0[i]*p0[j]+p1[i]*p1[j]);
     co.H[i][j]=co.H[j][i]=co.H[i][j]+q*cij;
   }
 }
 return co;
}
// Returns rigorous lower and upper Gershgorin enclosure endpoints of the
// reduced symmetric state residual; the R pivot is handled separately.
void block(const double* geo,int part,bool strong,const double* k0,const double* k1,
 const double*d0,const double*d1,int den,double xlo,double xhi,I ell,I ctrl_margin,I fixed_margin,
 double& lower,double& upper,double& pivot){
 bool hold=part%3==1;
 I u=I::lohi(xlo,xhi),du=I(1)/I(den);
 Coeff co=coefficients(geo,part,strong);
 I H[N][N];
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)H[i][j]=co.H[i][j];
 H[8][8]=H[8][8]-fixed_margin;
 if(part==4)H[9][9]=H[9][9]-fixed_margin;
 if(!hold)H[10][10]=H[10][10]-ctrl_margin;
 Square K{},KP{};
 for(int i=0;i<D;i++)for(int j=0;j<=i;j++){
    int idx=i*D+j;I k=I(k0[idx]),l=du*I(d0[idx]),e=du*I(d1[idx]),dk=I(k1[idx])-k;
    I b=3*dk-2*l-e,c=-2*dk+l+e;
    K[i][j]=K[j][i]=k+u*(l+u*(b+u*c));
    KP[i][j]=KP[j][i]=(l+u*(2*b+3*u*c))*I(den)/ell;
 }
 GMat kf{};
 for(int i=0;i<D;i++)for(int j=0;j<N;j++)
  for(int k=0;k<D;k++)kf[i][j]=kf[i][j]+K[i][k]*co.F[k][j];
 I rinv;std::array<I,D> Y{};
 pivot=hold?INFINITY:H[10][10].low();
 if(!hold){
  if(!(pivot>0)){lower=-INFINITY;upper=INFINITY;return;}
  rinv=inverse(H[10][10]);
  for(int i=0;i<D;i++)Y[i]=H[i][10]+kf[i][10];
 }
 Square S{};
 for(int i=0;i<D;i++)for(int j=0;j<=i;j++){
  I z=H[i][j]+KP[i][j]+kf[i][j]+kf[j][i];
  if(!hold)z=z-Y[i]*Y[j]*rinv;
  S[i][j]=S[j][i]=z;
 }
 lower=INFINITY;upper=-INFINITY;
 for(int i=0;i<D;i++){
  I rr;
  for(int j=0;j<D;j++)if(j!=i)rr=rr+std::max(std::abs(S[i][j].low()),std::abs(S[i][j].high()));
  lower=std::min(lower,(S[i][i]-rr).low());
  upper=std::max(upper,(S[i][i]+rr).high());
 }
 if(!(std::isfinite(lower)&&std::isfinite(upper)))throw std::runtime_error("nonfinite");
}
extern "C" int testcells(int part,int strong,int n,int den,const double *u0,const double *u1,const int *ix,
 const double *geos,const double *keys,const double *ends,const double* dkeys,const double* dends,
 double elllo,double ellhi,double cmargin,double fmargin,double *out){
 try{
  for(int j=0;j<n;j++){
    int si=ix[j]*100;
    block(geos+38*j,part,strong,keys+si,ends+si,dkeys+si,dends+si,den,u0[j],u1[j],I::lohi(elllo,ellhi),I(cmargin),I(fmargin),out[3*j],out[3*j+1],out[3*j+2]);
  }
  return 0;
 }catch(...){return 1;}
}
