"""Validated multiple-step C1 shooting with binary aggregation of affine error maps."""
from pathlib import Path
import ctypes
import sys
import numpy as np
from mpmath import iv
H=Path(__file__).resolve().parent
sys.path.insert(0,str(H.parent/'lockproof_bb'))
from bb import initial,TC,HC,I
iv.dps=52
D=12;U=np.finfo(float).eps; tiny=1e-300
up=lambda x:np.nextafter(x,np.inf)
down=lambda x:np.nextafter(x,-np.inf)
# All products have <=12 summands. The factor 64*eps covers conventional
# binary64 dot products, including sequential, blocked, or FMA evaluation.
def posprod(A,B):
 return up((1+64*U)*(A@B)+tiny)
def mm(A,B):
 return A@B,up(64*U*posprod(abs(A),abs(B))+tiny)
def combine(one,two):
 M1,r1,d1=one;M2,r2,d2=two
 m,r=mm(M2,M1)
 r=up(r+up(posprod(abs(M2),r1)+posprod(r2,up(abs(M1)+r1))))
 d=up(posprod(up(abs(M2)+r2),d1)+d2)
 return m,r,d
class Errors:
 def __init__(self,rad):
  self.items=[];self.rad=rad
 def add(self,M,d):
  node=(M,np.zeros_like(M),d);n=1
  while self.items and self.items[-1][0]==n:
   _,old=self.items.pop();node=combine(old,node);n*=2
  self.items.append((n,node))
 def get(self):
  rad=self.rad
  for _,(M,r,d) in self.items:
   rad=up(posprod(up(abs(M)+r),rad)+d)
  return rad
lib=ctypes.CDLL(str(H/'flow.so'))
ar=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS');dbl=ctypes.c_double
lib.stepflow.argtypes=[ar,ar,dbl,dbl,ctypes.c_int,ctypes.c_int,ar,ar,ar,ar,ar]
lib.tube_final.argtypes=[ar,ar,dbl,ar,ar,ar,ar,ar]
def enclose(x):return down(float(x.a)),up(float(x.b))
def read_initial():
 rad=I(str(radius))
 v0=initial(TC,HC)
 X=I([-1,1])*rad
 vx=initial(TC+X,HC+X,extras=True)
 c0=np.array([sum(enclose(row[0]))*.5 for row in v0]);rows=[];cc=[]
 for i,(a,b) in enumerate(zip(v0,vx)):
  bounds=[enclose(a[0]),enclose(b[0]),enclose(b[1]),enclose(b[2])]
  cv=[c0[i],c0[i],sum(bounds[2])*.5,sum(bounds[3])*.5];cc.append(cv[2:])
  rows.append([max(p-lo,hi-p) for p,(lo,hi) in zip(cv,bounds)])
 return c0,np.array(cc),up(np.array(rows)),enclose(vx[13][0])
def run():
 c,S,err,cost=read_initial(); cost=I(list(cost)); stack=Errors(err);a=2**-8;target=float('1.4133289436854681')
 j=0;nreject=0;arc=np.empty(2)
 print('launch',TC,HC,'full state radius',np.max(err[:,1]),'tangent radius',np.max(err[:,2:]),flush=True)
 while a<target:
  # exactly dyadic until final step, whose subtraction is exact by Sterbenz.
  h=min(a/scale,1/scale,target-a)
  old=stack.get()
  cn=np.empty(D);defect=np.empty(D);jl=np.empty((D,D));jh=np.empty_like(jl)
  while True:
   anew=min(target,a+h);dt=anew-a
   rc=lib.stepflow(c,np.ascontiguousarray(old[:,1]),dt,dt,degree,jac,cn,defect,jl,jh,arc)
   if not rc:break
   nreject+=1;h/=2
   if h<1e-9:raise RuntimeError((j,a,h,old.max(axis=0), 'unresolved cell'))
  cost+=I(arc.tolist())
  M=(jl+jh)*.5;delta=up(np.maximum(M-jl,jh-M))
  Snew,dr=mm(M,S)
  re=up(posprod(delta,old[:,:2])+defect[:,None])
  se=up(posprod(delta,up(abs(S)+old[:,2:]))+dr)
  stack.add(M,np.hstack([re,se]))
  S=Snew;c=cn;a=anew;j+=1
  if j%100==0:print('step',j,round(a,7),'errors',stack.get().max(axis=0), 'rejected',nreject,flush=True)
 err=stack.get()
 print('terminal',j,nreject,'errors',err.max(axis=0),'state',c,flush=True)
 L=down(c-err[:,1]);R=up(c+err[:,1])
 outlo=np.empty(D);outhi=np.empty(D);fl=np.empty(D);fh=np.empty(D);jj=np.empty((D,D))
 rad=I(str(radius));at=I(target)
 # block is centred on the exact binary target, matching the definition below.
 r=up(float(rad.b));assert lib.tube_final(L,R,r,outlo,outhi,fl,fh,jj)==0
 K=up(jj.sum(axis=1).max()*(1+20*U));assert K*r<.1
 sr=up(err[:,2:]+(1+20*U)*K*r/(1-K*r)*up(abs(S)+err[:,2:]).max(axis=0))
 y=[I([l,h]) for l,h in zip(outlo,outhi)];yc=[I([l,h]) for l,h in zip(down(c-err[:,0]),up(c+err[:,0]))]
 ds=[[I([down(S[i,k]-sr[i,k]),up(S[i,k]+sr[i,k])]) for k in range(2)]+[I([fl[i],fh[i]])] for i in range(D)]
 k=iv.sqrt(2)
 def F(x):return [x[1],x[4],x[2]*x[3]-k*x[5]*x[0]]
 f=iv.matrix(F(yc));J=iv.matrix(3)
 for q in range(3):
  J[0,q]=ds[1][q];J[1,q]=ds[4][q]
  J[2,q]=ds[2][q]*y[3]+y[2]*ds[3][q]-k*(ds[5][q]*y[0]+y[5]*ds[0][q])
 mids=np.array([[float(J[i,j].mid) for j in range(3)]for i in range(3)])
 P=iv.matrix(np.linalg.inv(mids).tolist());G=iv.eye(3)-P*J
 norm=max(sum(abs(G[i,j]).b for j in range(3)) for i in range(3))
 displacement=max(abs(i).b for i in P*f)
 print('z1,zK',y[2],y[5],'Fcenter',f,'DF',J,flush=True)
 print('Krawczyk contraction',norm,'preconditioned center',displacement,'box radius',rad,'ratio',norm+displacement/rad,flush=True)
 assert norm+displacement/rad<1 and y[2].a>0 and y[5].a>0
 tt=TC+I([-1,1])*rad;hh=HC+I([-1,1])*rad
 cost+=I([-1,1])*rad*(1+iv.sqrt(2))
 jval=4*(cost+iv.sqrt(1-tt**2)*hh)
 lam=-1-iv.sqrt(2)*tt*(2*(1-iv.cos(hh))-(1-I(1)/2)*hh*iv.sin(hh))
 assert hh.a>0 and hh.b<(iv.pi/2).a and tt.b<0 and lam.a>-1 and lam.b<1
 print('full parameter-box access length',cost,'J',jval,'full optical area',4*(at+I([-1,1])*rad+hh),'lambda(centre)',lam,flush=True)
 assert j==766 and norm+displacement/rad<I('.041')
 assert jval.a>I('13.2826346658') and jval.b<I('13.2826354125')
 area=4*(at+I([-1,1])*rad+hh)
 assert area.a>I('10.2503873598') and area.b<I('10.2503873759')
 print('13.2826346658 < J < 13.2826354125; 10.2503873598 < A < 10.2503873759')
 print('CERTIFIED UNIQUE CONDITIONAL SHOOTING ROOT',flush=True)
radius=float(sys.argv[1]) if len(sys.argv)>1 else 1e-7
scale=int(sys.argv[2]) if len(sys.argv)>2 else 64
degree=int(sys.argv[3]) if len(sys.argv)>3 else 9
jac=int(sys.argv[4]) if len(sys.argv)>4 else 3
if __name__=='__main__':
 assert 0<radius<=4.9e-6 and scale>=3 and 3<=degree<=12 and 2<=jac<=12
 run()
