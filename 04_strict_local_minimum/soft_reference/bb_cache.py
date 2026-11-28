"""Dense analytic-at-zero launch coefficients for the 19 reference scalars."""
from pathlib import Path
import sys
import numpy as np
H=Path(__file__).resolve().parent
sys.path.insert(0,str(H.parents[1]/'03_singular_parking_root'/'lockproof_bb'))
from bb import S,D,data,nodes,TC,HC,K,ZERO,RR,iv,I
from trap import B,calc,trap
rad=I('4.2e-11');q=I([-1,1])*rad
M0=trap(I('.01'),I('.00001'),RR,'.123','.092');assert all(a<b for a,b in zip(*M0[:2]))
def extra(x,w,V,Z,k):
 sw=(w[1]*w[1]+w[2]*w[2]).sqrt()
 ss=(V*V+x*x*Z*Z).sqrt()
 tk=-(1-x*x*V*V-x*x*x*x*Z*Z).sqrt()
 _,_,om=calc(x,w,V,Z,k)
 return w[:3]+[tk,-x*V,x*x*Z]+w[3:]+[-w[2]/sw,w[1]/sw,-x*Z/ss,-V/ss,sw,x*ss,om]
# Check a common Cauchy bound for all recovered functions.
kc=B(K);wc,vm,zm=data(B(TC,I('.00001')),B(HC,I('.00001')),kc)
ws=[B(w.c,w.r+I(radius)) for w,radius in zip(wc,RR)]
vm=B(vm.c,vm.r+I('.123'));zm=B(zm.c,zm.r+I('.092'))
M=max(c.mag.b for c in extra(B(0,I('.01')),ws,vm,zm,kc))
assert M<10
w,V,Z=data(D(TC+q),D(HC+q),D(K))
w=[S([x],'src') for x in w];V=S([V],'src');Z=S([Z],'src');tau=S([0,1])
dw,G,om=calc(tau,w,V,Z,S([D(K)]));graph=nodes(dw+[G,om])
N=43
for n in range(1,N+1):
 for a,b in zip(w,dw):a.c.append(b.get(n-1)/n)
 if n==1:G.get(0)
 V.c.append(ZERO);Z.c.append(ZERO)
 V.c[n]=G.get(n)/(n+1);Z.c[n]=D(K)*V.c[n]/(n+2)
 for node in graph:
  if node.op not in ('const','src') and len(node.c)>n:node.c.pop()
x=extra(tau,w,V,Z,S([D(K)])); T=I(1)/256
def cv(ivv):return np.array([np.nextafter(float(ivv.a),-np.inf),np.nextafter(float(ivv.b),np.inf)])
coeff=np.array([[cv(a.get(j).a*T**j) for j in range(N+1)] for a in x])
tail=cv(10*(T/I('.01'))**(N+1)/(1-T/I('.01')))[1]
coeff[:,0,0]=np.nextafter(coeff[:,0,0]-tail,-np.inf)
coeff[:,0,1]=np.nextafter(coeff[:,0,1]+tail,np.inf)
np.savez_compressed(H/'bb.npz',coeff=coeff)
print('BB Cauchy bound',M,'uniform dense tail',tail,'coeff',coeff.shape)
