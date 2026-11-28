"""Evaluate the analytical s=3/2 construction; theorem is an IVT proof."""
from mpmath import mp
mp.dps=45
s=mp.mpf('1.5')
for k in map(mp.mpf,('1.0001','1.001','1.01','1.05','1.09')):
    def lam(d):return (mp.sin(s)-1/mp.sqrt(2))/(mp.sin(s)+mp.sin(d))
    def S(q,d):return (1-lam(d))*mp.sin(q*s)-lam(d)*mp.sin(q*d)
    d=mp.findroot(lambda d:S(k,d)-S(1,d),(0,mp.pi/4),solver='bisect',tol=mp.mpf('1e-36'),maxsteps=140)
    w,h=(s+d)/2,s-d
    err=max(abs(1-2*S(q,d)**2) for q in (1,k))
    print('k',mp.nstr(k,9),'d',mp.nstr(d,12),'theta',mp.nstr(2*mp.acos(1-2*lam(d)),12),'w',mp.nstr(w,12),'h',mp.nstr(h,12),'A',mp.nstr(8*w+4*h,8),'max half trace',mp.nstr(err,3))
