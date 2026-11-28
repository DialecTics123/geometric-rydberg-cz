"""Validated multiple-step C1 shooting with binary aggregation of affine error maps."""
from pathlib import Path
import ctypes
import sys
import numpy as np
from mpmath import iv
H=Path(__file__).resolve().parent
sys.path.insert(0,str(H.parents[1]/'03_singular_parking_root'/'lockproof_bb'))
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
 c,S,err,cost=read_initial(); cost=I(list(cost)); stack=Errors(err);a=2**-8;target=float('1.4133289436854681') + 2e-9
 cell=[];left=[];right=[]
 lib.dense_raw.argtypes=[ar,ar,dbl,ctypes.c_int,ar]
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
  bins=np.empty((19,7,2))
  assert lib.dense_raw(c,np.ascontiguousarray(old[:,1]),dt,6,bins)==0
  left.append(a);right.append(anew);cell.append(bins)
  cost+=I(arc.tolist())
  M=(jl+jh)*.5;delta=up(np.maximum(M-jl,jh-M))
  Snew,dr=mm(M,S)
  re=up(posprod(delta,old[:,:2])+defect[:,None])
  se=up(posprod(delta,up(abs(S)+old[:,2:]))+dr)
  stack.add(M,np.hstack([re,se]))
  S=Snew;c=cn;a=anew;j+=1
  if j%100==0:print('step',j,round(a,7),'errors',stack.get().max(axis=0), 'rejected',nreject,flush=True)
 np.savez_compressed(H/'regular.npz', left=left,right=right,coeff=cell)
 print('EXPORTED DENSE',len(cell),flush=True);return
radius=float(sys.argv[1]) if len(sys.argv)>1 else 1e-7
scale=int(sys.argv[2]) if len(sys.argv)>2 else 64
degree=int(sys.argv[3]) if len(sys.argv)>3 else 9
jac=int(sys.argv[4]) if len(sys.argv)>4 else 3
if __name__=='__main__':
 assert radius==4.2e-11 and scale==128 and degree==9 and jac==3
 # A tighter unproven radius would invalidate the reference root enclosure.
 run()
