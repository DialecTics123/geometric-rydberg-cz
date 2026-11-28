"""Uniform constraints on the high coefficient adjacent to the two main modes."""
import numpy as np
from mpmath import iv
from check_five import I, from_iv as cv, down, up

def rt(v):
 return I(down(np.sqrt(np.maximum(0,v.lo))),up(np.sqrt(np.maximum(0,v.hi))))

def headbound(t,d,L,cross):
 # dyadic cells; no ambiguity at a grid endpoint
 n=32
 z=I(np.arange(n,dtype=float)[:,None]/n,np.arange(1,n+1,dtype=float)[:,None]/n)
 f=I(np.arange(n,dtype=float)[None,:]/n,np.arange(1,n+1,dtype=float)[None,:]/n)
 one=I(1);t=cv(t);d=cv(d);c=cv(cross);neg=one-z;rem=one-f
 # d_+=z*d, d_-=neg*d.  f is the share of d_+ at n=1.
 a0=one-t;b0=t
 A=a0-d*z*(one+f)*.5;B=b0-d*neg
 Au=a0+d*neg*.5;Bu=b0+d*z*.5
 ab=A*B-c.square()
 h=d*z*f*.5
 u=.5*d*(cv(iv.sqrt(3))*z*rt(rem)+neg)
 w=rt(Au*d*neg*.5)+.5*d*(z*rt(rem)+neg)
 alive=(ab*h).lo <= (Bu*u.square()+Au*w.square()+2*c*u*w).hi
 assert np.any(alive)
 fac=rt(2.25*f + cv(iv.mpf(25)/36)*rem)
 tail=d*rt(z*neg)*fac
 K=cv(4*iv.pi/L)*(rt(ab)-tail)
 return iv.mpf(float(np.min(K.lo[alive])))
