"""Uniform normal-subgradient margin in the central half of either bright hold."""
from mpmath import iv
iv.dps = 45
v = iv.mpf
k = iv.sqrt(2)
eps = v('1e-9') * v([-1, 1])
t = v('-.8972655124061637') + eps
h = v('1.1492678982743525') + eps

def primitive(u):
    return 2*(1-iv.cos(u))-(1-1/k**2)*u*iv.sin(u)

central_max = -1-k*t*primitive(h)
# For |h-a| <= h/2, K(h)-K(h-a) >= K(h)-K(h/2).
central_margin = -k*t*(primitive(h)-primitive(h/2))
assert t.b<0 and h.a>0 and h.b<(iv.pi/2).a and central_max.b<0
print('1-|lambda|, certified lower bound on middle half:', central_margin.a)
print('coefficient k times this lower bound:', (k*central_margin).a)

assert central_margin.a > v('.62469')
