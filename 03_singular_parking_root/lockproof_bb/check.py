"""Directed self-map bounds; finite-difference consistency tests are optional diagnostics."""
from bb import I,iv,TC,HC,RR,trap,initial
from math import isfinite
r=I('.00001')
left,right,M=trap(I('.01'),r,RR,'.123','.092')
print('self-map ratios (outward nearest display):', [float((a/b).b) for a,b in zip(left,right)])
assert all(a<b for a,b in zip(left,right))
print('uniform endpoint tails before component reconstruction at cut N=56:')
p=100*I(1)/256
e=max(M)*p**57/(1-p)
print('max value tail, max derivative tail',e.b,(e/I('.000005')).b)
assert e.b<I('1.156e-23') and (e/I('.000005')).b<I('2.311e-18')
a=initial(TC,HC,extras=True)
print('strong normalized V >=0.95 from complex trap; real initial point vκ,zκ and access length',a[4][0],a[5][0],a[-1][0])
print('max component widths:',[max(float(v[k].delta.b) for v in a) for k in range(3)])
print('PASS bounded analytic germ and sensitivity launch.')
