"""Miranda signs on four faces; one parameter box with no recursive covering."""
from mpmath import iv
iv.dps=45
j=iv.mpf
one=j(1);h=j('.06')
def f(q,w,t):
    c,s,cr,sr,d=iv.cos(q*w),iv.sin(q*w),iv.cos(q*h),iv.sin(q*h),iv.cos(t/2)
    return cr*c**2 + (1-d**2*(1+cr))*s**2-2*d*c*s*sr
def fq(q,w,t):
    c,s,cr,sr,d=iv.cos(q*w),iv.sin(q*w),iv.cos(q*h),iv.sin(q*h),iv.cos(t/2)
    return -h*sr*(c**2-d**2*s**2) + 2*w*c*s*(1-cr-d**2*(1+cr)) - 2*d*(w*(c**2-s**2)*sr+h*c*s*cr)
w=j(['1.499','1.532']);t=j(['1.566','1.578']);Q=j(['1','1.01'])
vals=[f(one,w,t.a),f(one,w,t.b),fq(Q,w.a,t),fq(Q,w.b,t)]
for x in vals:print(float(x.a),float(x.b))
assert vals[0].b<0<vals[1].a and vals[2].b<0<vals[3].a
gap=4*iv.pi-8*w.b-4*h
print('area saving over 4pi lower',float(gap.a))
