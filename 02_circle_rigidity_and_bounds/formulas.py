"""Evaluate the closed-form analytic bounds in directed interval arithmetic."""
from mpmath import iv
iv.dps = 50
k = iv.sqrt(2)
s = k - 1
u = s**2 / (k**2 + iv.sqrt(k**4 + (4*s**2 - k**2)*s**2))
joint = 2*iv.pi*(iv.sqrt(1-u**2) + iv.sqrt(1-4*u**2))
assert joint.a > iv.mpf('12.53657851') and joint.b < iv.mpf('12.53657852')
print('AA joint lower bound:', joint)
for q, qp, low, high in [(k,1,'13.5159020494','13.5159020495'), (1,k,'18.9746756888','18.9746756890')]:
    length = 2*iv.pi*(1+qp/q+abs(iv.cos(qp*iv.pi/(2*q))))
    assert iv.mpf(low) < length < iv.mpf(high)
    print('single-circle minimum, immutable-circle coupling',q,'length',length)
