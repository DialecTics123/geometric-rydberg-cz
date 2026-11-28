"""Verify constants in the intermediate-value proof of the constant-area family."""
from mpmath import iv
iv.dps = 50
s, d = iv.mpf('1.5'), iv.pi / 4
root_two = iv.sqrt(2)
term_one = root_two * s * iv.cos(s)
term_two = (iv.sin(s) - 1 / root_two) * d / root_two
assert term_one.b < iv.mpf('.151') < iv.mpf('.160') < term_two.a
# On the whole coupling interval, cos(k*s) <= cos(s), while cos(k*d)
# stays positive. For d=pi/4 the derivative S'(k) remains negative:
# the first cosine decreases faster relative to its initial value, since
# s tan(k s) > d tan(k d) when k s < pi/2; beyond pi/2 the sign is direct.
assert iv.sin(s).a > (1 / root_two).b and s.a > d.b
assert (iv.pi / s - 1).b * d.b < (iv.pi / 2).a
print('uniform IVT signs: positive term',term_one,'negative term',term_two)
print('constant optical area:',8*s,'relaxed threshold 2*pi*sqrt(3):',2*iv.pi*root_two*iv.sqrt(iv.mpf(3)/2))
print('asymptotic area separation 4*pi-12:',4*iv.pi-12)
