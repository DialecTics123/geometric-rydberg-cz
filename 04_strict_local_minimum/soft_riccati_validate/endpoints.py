"""Exact rational endpoint algebra for the binary64 Hermite coefficients."""
from pathlib import Path
from fractions import Fraction as F
import numpy as np
here=Path(__file__).resolve().parent;z=np.load(here.parent/'soft_jacobi/storage.npz')
K0,K1=z['K0'],z['K1'];L=np.zeros((7,10),dtype=int)
L[[0,1,2,3,4,5],[0,1,3,4,6,7]]=1;L[6,2]=-2;L[6,5]=1
assert np.array_equal(K0[:,1:],K1[:,:-1])
assert np.array_equal(K1[-1,-1],3*L.T@L)
assert np.array_equal(z['D0'],z['D0'].transpose(0,1,3,2))
assert np.array_equal(z['D1'],z['D1'].transpose(0,1,3,2))
# Initial x has only positions 8 (area dilation) and 9 (second hold orientation).
AA=K0[0,0,8:,8:]
a,b,c=map(F,[AA[0,0],AA[0,1],AA[1,1]])
assert c>6 and a>6 and (a-6)*(c-6)>b*b
print('initial 2x2 block strictly exceeds 6 I; terminal boundary exactly 3 C^T C')
for j in range(5):
   # state is continuous at the splice since the nominal field is continuous.
   B=K0[j+1,0];A=K1[j,-1]
   if j not in (0,3):
      assert np.array_equal(A,B);continue
   C=np.zeros((2,10),dtype=int);C[0,4]=1;C[1,5]=1
   if j==3:C[1,9]=-1
   E=[[F(B[k,l])-F(A[k,l])+int((3*C.T@C)[k,l]) for l in range(10)] for k in range(10)]
   v=min(E[k][k]-sum(abs(E[k][l]) for l in range(10) if l!=k) for k in range(10))
   assert v>F(99,10**10)
   print('interfaces',j,j+1,'compensated jump > 9.9e-9 I, diagnostic floor',float(v))
print('PASS all interior knots, interface jumps, and endpoint restrictions')
