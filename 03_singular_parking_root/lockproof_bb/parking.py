"""Post-root verification of the full nonsmooth PMP selection along the lock."""
from bb import I,iv,TC,HC,K
from trap import B,data
S=I([-1,1]);r=I('1.0001e-7')  # covers centre represented in IEEE or exact decimal form
t=TC+r*S;h=HC+r*S
assert t.b<0 and h.a>0 and h.b<(iv.pi/2).a
cap=-1-K*t*(2*(1-iv.cos(h))-(1-1/K**2)*h*iv.sin(h))
rate=data(B(t),B(h),B(K))[1].c
assert cap.a>-1 and cap.b<0 and rate.a>0
print('single strong lock length, two locks per gate:',2*h)
print('admissible scalar subgradient: endpoints -1, interior max in',cap)
print('positive incident turn rate:',rate)
print('PASS full locking subgradient on admissible parameter box.')
