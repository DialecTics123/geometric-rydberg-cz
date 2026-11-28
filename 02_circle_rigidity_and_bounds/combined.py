"""Prove a strict length gap using the two synchronized horizontal lifts."""
import sys
from mpmath import iv
import numpy as np
from headbounds import headbound
from check_five import I, from_iv as cv, down,up
iv.dps=42;v=iv.mpf;p=iv.pi;k=iv.sqrt(2);s=k-1;alpha=s/k;one=v(1)
def mx(x,y):return v([max(x.a,y.a),max(x.b,y.b)])
def root(x):return iv.sqrt(v([max(0,x.a),max(0,x.b)]))
def B(g):return 2*root(g*(2*p-g))
def old(u):
 g=p*(1-u);d=p*u
 return mx(B(g),B(d)/s),mx(B(p*abs(1-2*u)),B(d)/alpha)
def parameters(L,g):
 D=mx(v(0),(L*L-B(g)**2)/4);t=g/(2*p);r=root(mx(one,mx((1+t)**2/2,(2-t)**2/2)))
 d=D/(4*p*p);e=root(d/2);cross=v(min((e+e**2).b,d.b));c=1/(iv.sqrt(2)*p)
 lam=min(1,(mx(t,1-t)+d+cross).b)
 E=2/L*(root(2*lam*D)+c*r*D)
 assert (1-t-d).a>0 and (t-d).a>0
 # The optimal harmonic coefficient contains the paired Fourier tail.
 # Bound it by resolving the fraction of Parseval cost on positive modes.
 # Every gate has some fraction in this complete partition.
 if D.b==0:
  stronger=v(1)
 else:
  lowers=[]
  for j in range(24):
   z=v([j,j+1])/24
   # a loss occurs only for positive n, b loss only for n<=-2.
   qa=1-t-d*z;qb=t-d*(1-z)
   assert qa.a>0 and qb.a>0
   # The two main Fourier modes and all antipodal tail pairs.
   # Positive and negative tails raise one low-mode weight while lowering
   # the other. For a vector (x,y) of positive and negative losses, the
   # product is bounded below by a separately concave quadratic.
   A0=1-t;B0=t
   def prod(x,y):return (A0-x+y/2)*(B0-y+x/2)
   qa_qb=min(prod(x,y).a for x in [v(0),d*z] for y in [v(0),d*(1-z)])
   lowers.append((4*p/L*(root(mx(qa*qb,v(qa_qb))-cross**2)-v('1.5')*d*root(z*(1-z)))).a)
  stronger=mx(v(min(lowers)),headbound(mx(t,1-t),d,L,cross))
 if E.b<1: stronger=mx(stronger,root(1-E**2))
 # Compare unit harmonics; the invariant best-fit phase is the phase of the
 # actual Fourier coefficient. By Parseval its unit-harmonic distance is
 # sqrt(2-2|coefficient|), independent of its unknown phase.
 C=v(1)
 E=v(root(2*(1-mx(v(0),stronger))).b)
 a=d+cross+c*root(D)*root(1-t+d/2);b=d+cross+c*root(D)*root(t+d/2)
 return E,v(C),c*root(D)+a+b,r*root(D)+root((g*a)**2+((2*p-g)*b)**2)

def sqr(x):return I(down(np.sqrt(np.maximum(0.,x.lo))),up(np.sqrt(np.maximum(0.,x.hi))))
def pos(x):return I(np.maximum(0.,x.lo),np.maximum(0.,x.hi))
def maximum(x,y):return I(np.maximum(x.lo,y.lo),np.maximum(x.hi,y.hi))
def minimum(x,y):return I(np.minimum(x.lo,y.lo),np.minimum(x.hi,y.hi))
def inv(x):
 assert np.all(x.lo>0)
 return I(down(1/x.hi),up(1/x.lo))
def integral(f):
 p=f
 for k in [1<<i for i in range(20)]:
  if k>=len(p.lo):break
  lo=p.lo.copy();hi=p.hi.copy();z=p[k:]+p[:-k];lo[k:],hi[k:]=z.lo,z.hi;p=I(lo,hi)
 return I(np.r_[0.,p.lo[:-1]],p.hi)
den=2048
N=505 # covers 505/2048 on each side
step=cv(1/v(den))
def many(arr):return I(np.array([float(cv(x).lo) for x in arr]),np.array([float(cv(x).hi) for x in arr]))
def precomp(is_edge):
 y=[v([j,j+1])/den for j in range(N)]
 ss=y if is_edge else [v('.5')-x for x in y]
 sy=many([iv.sin(p*x) for x in ss])
 base=many([1-2*x for x in ss])
 # A conservative upper bound on Lk in every numerical branch below.
 gen=many([-iv.log(iv.cos(v('6.31')*v(j+1)/den))/k for j in range(N)])
 return sy,base,gen,many([iv.cos(v("6.31")*v([j,j+1])/den) for j in range(N)])
pre=[precomp(1),precomp(0)]
pi=cv(p); K=cv(k)
# s is the arc distance to the nearer endpoint, s<=1/2.
# A reflected terminal strip uses the same real-ground modulus bounds.
def radial_cells(edge):
 y=[v([j,j+1])/den for j in range(N)]
 ss=y if edge else [v('.5')-x for x in y]
 return (many(ss),many([iv.sin(p*x) for x in ss]),many([iv.cos(p*x) for x in ss]),
         many([x/2-iv.sin(2*p*x)/(4*p) for x in ss]))
radial=[radial_cells(e) for e in (True,False)]
def gap(u,J):
 a,b=old(u);Lmax=J-a
 if Lmax.b<b.a:return None
 L=v([b.a,Lmax.b]); g=p*(1-2*u);gw=p*(2-u);omega=2*(gw-g)
 assert L.b <= v('6.31').a
 E,C,err,errp=parameters(L,g);V,Cw,_,_=parameters(alpha*L,gw)
 t=cv(g/(2*p));err=cv(err.b);errp=cv(errp.b);cost=I(0.)
 weights=[v(j)/1024 for j in {max(1,min(1023,int(round(1024*float((V/(E+V)).mid)))+d)) for d in [-50,0,50]}] if (E+V).b>0 else [v('.5')]
 costs=[]
 for edge,(sy,base,gen,capz) in zip([True,False],pre):
  z=I(1)-8*t*(I(1)-t)*sy.square()
  gc=sqr((1+z)*.5)
  gp=4*pi*t*(I(1)-t)*sy
  if edge:
   zi=maximum(capz,2*pos(gc-err).square()-1)
   zm=minimum(I(1.),2*(gc+err).square()-1)
  else:
   zi=I(1)-2*(gc+err).square()
   zm=minimum(I(1.),I(1)-2*pos(gc-err).square())
  # S^3 two-ended first variation bounds the scalar ground projection.
  # |theta(t)-pi*t| <= nu-pi. For terminal strips reflect time and negate chi.
  ss,sn,cs,sin2int=radial[0 if edge else 1]
  D=mx(v(0),(L**2-B(g)**2)/4)
  drift=cv(root(p*p+D)-p)
  # sin^2 is 1-Lipschitz; cos is 1-Lipschitz.
  l=cv(p-g)
  merr=l*ss*drift+sqr(cv(D)*maximum(I(0.),sin2int+ss*drift))
  m0=l*sn*cv(1/p)
  mag_min=pos(cs-drift).square()+pos(m0-merr).square()
  mag_max=(cs+drift).square()+(m0+merr).square()
  if edge:
   zi=maximum(zi,2*mag_min-1)
   zm=minimum(zm,2*mag_max-1)
  else:
   zi=maximum(zi,I(1)-2*mag_max)
   zm=minimum(zm,I(1)-2*mag_min)
  valid=np.minimum.accumulate(zi.lo)>.001
  safe=inv(maximum(zi,I(.0005)));safe2=inv(maximum(zm,I(.0005)))
  main=2*pi*(I(1)-2*t)*(I(1)-z)*step*cv(1/k)
  low=integral(main*safe2);high=integral(main*safe)
  er=integral(4*err*gp*safe*step)*cv(1/k)+4*cv(1/k)*errp*sqr(.5*integral(step*(minimum(I(1.),gc+err)*safe).square()))
  # Rephase the horizontal spinor to connect antipodes on the real S^3.
  # Exact energy identity bounds the error in the signed projected angular momentum.
  D=mx(v(0),(L**2-B(g)**2)/4)
  shift=-1 if edge else 1
  lam=cv(2*(p-g)/k)
  rl=lam*integral(step*(safe2+shift))
  rh=lam*integral(step*(safe+shift))
  # |chi_e|²=(1-z)/2; bound z uniformly over each reflected pair.
  exc=(I(1)-(zi if edge else -zm))*.5
  resid=4*cv(1/k)*sqr(cv(D)*.5*integral(step*exc*safe.square()))
  def evalcost(frac):
   limit=resid*cv(root(frac))
   newlo=rl-limit; newhi=rh+limit
   if edge: general=gen
   else:general=integral(step*cv(L/k)*sqr(I(1)-maximum(zi,I(.0005)).square())*safe)
   ilo=np.maximum.reduce([-general.hi,(low-er).lo,newlo.lo]);ihi=np.minimum.reduce([general.hi,(high+er).hi,newhi.hi])
   if edge:ilo=np.where(valid,ilo,-general.hi);ihi=np.where(valid,ihi,general.hi)
   else:ilo=np.where(valid,ilo,-1000);ihi=np.where(valid,ihi,1000)
   assert np.all(ilo<=ihi)
   delta=cv(omega)*base-2*I(ilo,ihi)
   dl=np.zeros(N)
   for j in range(-2,3):
    lower=(delta-(2*j)*pi).lo;upper=((2*j+2)*pi-delta).lo
    dl=np.maximum(dl,np.minimum(lower,upper))
   a0=I(dl)*.25
   # Seventh-order alternating sine lower bound on [0,pi/4].
   spl=pos(a0-a0.square()*a0*cv(1/v(6))+a0.square().square()*a0*(cv(1/v(120))-a0.square()*cv(1/v(5040)))).square()
   # integral()'s final lower omits its final cell. Safe, but include that cell.
   pieces=[spl]
   for w in weights:
    c=cv(4*w*(1-w))*spl
    f=c*inv(1+sqr(I(1)-c))
    pieces.append(2*f)
   return [float((integral(step*part)[-1]+step*part[-1]).lo) for part in pieces]
  costs.append([evalcost(v(i)/8) for i in range(1,9)])
 minima=[min((v(costs[0][j][i])+v(costs[1][7-j][i])).a for j in range(8)) for i in range(1+len(weights))]
 margins=[(root(8*C*Cw*minima[0])-E-V).a]
 for w,m in zip(weights,minima[1:]):
  margins.append((m-(w*E**2+(1-w)*V**2)/2).a)
 return max(margins)
threshold=v(sys.argv[1] if len(sys.argv)>1 else '12.5512')
leaf=0;used=0;slack=1.
def solve(i,n):
 global leaf,used,slack
 u=v([i,i+1])/(2**n)
 a,b=old(u)
 if (a+b).a>threshold.b:leaf+=1;return
 if n>=14 and u.a>v('.03').b and u.b<v('.06').a:
  q=gap(u,threshold)
  if q is None or q>0:
   leaf+=1
   if q is not None:used+=1;slack=min(slack,float(q))
   return
 assert n<27,(u,q)
 solve(2*i,n+1);solve(2*i+1,n+1)
if __name__=='__main__':
 solve(0,0)
 print('J >',threshold,'phase boxes',leaf,'using joint stability',used,'least positivity',slack)
