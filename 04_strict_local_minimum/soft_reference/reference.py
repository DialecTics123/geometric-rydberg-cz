"""Certified reference intervals for the six arc pieces in forward order.

view_batch(part, u_left, u_right) -> (number,19,2).
For exact or enclosing dyadic u in [0,1], outputs r1, rk, P1, Pk (3 each),
n1_y,n1_z,nk_y,nk_z,s1,sk,omega.  p=0..5 forward, omega=dphi/da.
"""
from pathlib import Path
from functools import lru_cache
import numpy as np
from math import factorial

HERE=Path(__file__).resolve().parent
def low(x):return np.nextafter(x,-np.inf)
def high(x):return np.nextafter(x,np.inf)
def pair(x,y):return np.stack(np.broadcast_arrays(x,y),axis=-1)
def constant(x):return pair(np.asarray(x),np.asarray(x))
def add(a,b):return pair(low(a[...,0]+b[...,0]),high(a[...,1]+b[...,1]))
def neg(a):return pair(-a[...,1],-a[...,0])
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 aa=a[...,0]*b[...,0];ab=a[...,0]*b[...,1];ba=a[...,1]*b[...,0];bb=a[...,1]*b[...,1]
 return pair(low(np.minimum(np.minimum(aa,ab),np.minimum(ba,bb))),high(np.maximum(np.maximum(aa,ab),np.maximum(ba,bb))))
def rt(a):
 assert np.all(a[...,0]>=0)
 return pair(low(np.sqrt(a[...,0])),high(np.sqrt(a[...,1])))
def inv(a):
 assert np.all(a[...,0]>0)
 return pair(low(1/a[...,1]),high(1/a[...,0]))
def cos_sin(x):
 # Degree-25 polynomials at a single midpoint; all |x|<1.16. Each
 # coefficient is a rounded reciprocal factorial, Horner's sum of
 # absolute terms <=exp(1.16); 65 binary64 roundoffs are <3e-14.
 mid=(x[...,0]+x[...,1])*.5
 assert np.max(abs(mid))<1.16
 r=high(np.maximum(mid-x[...,0],x[...,1]-mid))
 z=mid*mid;c=0.;s=0.
 for k in reversed(range(13)):
  sg=(-1)**k
  c=c*z+sg/factorial(2*k);s=s*z+sg/factorial(2*k+1)
 s=s*mid
 total=high(r+6e-14)
 return pair(low(c-total),high(c+total)),pair(low(s-total),high(s+total))
# The alternate Krawczyk box (1e-9 x .040852) fits in the following real
# parameter cube. Each float centre differs from the decimal by <1.2e−16.
def narrow(x):
 return pair(low(x-4.22e-11),high(x+4.22e-11))
T=narrow(-.8972655124061637);H=narrow(1.1492678982743525);AR=narrow(1.4133289436854681)
K=rt(constant(2.));one=constant(1.)
def length(part):
 return mul(constant(2.),H) if part%3==1 else AR.copy()
@lru_cache(maxsize=1)
def read():
 z=np.load(HERE/'regular.npz'); bb=np.load(HERE/'bb.npz')['coeff']
 left=np.r_[0.,z['left']];right=np.r_[2**-8,z['right']]
 assert np.array_equal(right[:-1],left[1:])
 return left,right,z['coeff'],bb
def eval_reg(t):
 left,right,reg,bb=read();start=t[:,0];end=t[:,1]
 i0=np.searchsorted(right,start,side='right')
 i1=np.searchsorted(left,end,side='right')-1
 assert np.all(i0>=0) and np.all(i1<len(right)) and np.max(end)<=right[-1]
 out=np.empty((len(t),19,2));out[:,:,0]=np.inf;out[:,:,1]=-np.inf
 for k in range(1+np.max(i1-i0)):
  ids=np.nonzero(i0+k<=i1)[0]
  for typ in [True,False]:
   ind=ids[(i0[ids]+k==0)==typ]
   if not len(ind):continue
   c=i0[ind]+k
   t0=np.maximum(left[c],start[ind]);t1=np.minimum(right[c],end[ind])
   # Adjacent stored dyadic mesh boundaries satisfy Sterbenz.
   scale=right[c]-left[c]
   xx=pair(np.maximum(0.,low(low(t0-left[c])/scale)),np.minimum(1.,high(high(t1-left[c])/scale)))[:,None,:]
   if typ:
    y=bb[:,-1,:];count=bb.shape[-2]
    for j in reversed(range(count-1)):y=add(mul(y,xx),bb[:,j,:])
   else:
    y=reg[c-1,:,-1,:];count=reg.shape[-2]
    for j in reversed(range(count-1)):y=add(mul(y,xx),reg[c-1,:,j,:])
   out[ind,:,0]=np.minimum(out[ind,:,0],y[:,:,0]);out[ind,:,1]=np.maximum(out[ind,:,1],y[:,:,1])
 return out
def view_batch(part,u_left,u_right):
 al,ah=np.broadcast_arrays(np.atleast_1d(u_left).astype(float),np.atleast_1d(u_right).astype(float))
 al=al.ravel();ah=ah.ravel()
 assert part in range(6) and np.all(al<=ah) and np.all(al>=-1e-13) and np.all(ah<=1+1e-13)
 u=pair(np.clip(al,0.,1.),np.clip(ah,0.,1.));z=np.empty((len(u),19,2));typ=part%3
 if typ!=1:
  x=sub(one,u) if typ==0 else u
  x=mul(AR,x);x[:,0]=np.maximum(0.,x[:,0]);x[:,1]=np.maximum(0.,x[:,1])
  z=eval_reg(x)
  if typ==2:
   for j in (2,5,8,11,12,14,18):z[:,j]=neg(z[:,j])
 else:
  a=mul(H,sub(one,mul(constant(2),u)))
  cu,su=cos_sin(a);ch,sh=cos_sin(H)
  s=rt(sub(one,mul(T,T)));iu=add(mul(a,su),cu);ju=sub(mul(a,cu),su)
  def primitive(w,c,s):return sub(mul(constant(2.),sub(one,c)),mul(constant(.5),mul(w,s)))
  lam=sub(constant(-1.),mul(mul(K,T),sub(primitive(H,ch,sh),primitive(a,cu,su))))
  W=[T,neg(mul(s,cu)),mul(s,su),constant(-1.),constant(0.),constant(0.),s,mul(T,iu),mul(T,ju),constant(0.),sub(lam,mul(inv(K),mul(T,mul(a,su)))),neg(mul(T,ju)),neg(su),neg(cu),constant(0),lam,s,constant(0.),constant(0.)]
  for j,p in enumerate(W):z[:,j]=p
 if part>=3:
  for j in (0,1,2,3,4,5,12,13,14,15):z[:,j]=neg(z[:,j])
 assert np.isfinite(z).all() and np.all(z[:,:,0]<=z[:,:,1])
 return z
def view(part,u0,u1):
 return view_batch(part,u0,u1)[0]
if __name__=='__main__':
 for typ in range(6):
  res=view_batch(typ,[0,.1,.7,1],[0,.11,.7,1])
  print(typ,'point widths at 0,.7,1:',np.max(np.diff(res[[0,2,3]],axis=-1),axis=1).ravel(),'omega(range)',res[:,18,:])
