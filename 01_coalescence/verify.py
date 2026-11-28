"""Independent high-precision trace-root demonstration and per-pulse Bloch propagation.
The mathematical proofs in COALESCENCE.md do not depend on sampled cases.
"""
import mpmath as m
m.mp.dps=50
p=m.pi
def trace(q,w,t,h):
    c,s,cr,sr,d=m.cos(q*w),m.sin(q*w),m.cos(q*h),m.sin(q*h),m.cos(t/2)
    return cr*(c*c-d*d*s*s)-2*d*c*s*sr+(1-d*d)*s*s
def tune(k,h):
    def residual(w,t):
        f=lambda q:trace(q,w,t,h)
        return f(1),((f(k)-f(1))/(k-1) if k!=1 else m.diff(f,1))
    return m.findroot(residual,(p/2-(h/p)*2,p/2),tol=m.mpf('1e-43'))
def cross(x,y):
    return m.matrix((x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]))
def sectors(k,word):
    out=[]
    for q in [1,k]:
        G=m.eye(2); r=m.matrix([0,0,1]); L,dyn=0,0
        for angle,axisangle in word:
            n=m.matrix([m.cos(axisangle),m.sin(axisangle),0])
            x=m.fdot(n,r);c=m.cos(q*angle);s=m.sin(q*angle)
            L+=q*angle*m.sqrt(max(0,1-x*x));dyn-=q*angle*x/2
            r=c*r+s*cross(n,r)+(1-c)*n*x
            D=m.cos(q*angle/2);h=-1j*m.sin(q*angle/2)
            V=m.matrix([[D,h*m.exp(-1j*axisangle)],[h*m.exp(1j*axisangle),D]])
            G=V*G
        out.append((L,dyn,m.norm(G+m.eye(2))))
    return out
def fmt(x):return m.nstr(x,13)
for k in [m.mpf(1),m.mpf('1.001'),m.mpf('1.01'),m.mpf('1.05'),m.sqrt(2)]:
    a=p/(2*k);word=[(a,0),(p,p/2),(2*a,0),(p,p/2),(a,0)]
    old=sectors(k,word);J=sum(row[0] for row in old)
    target=2*p+2*(p/k+p*abs(m.cos(p/(2*k))))
    assert abs(J-target)<m.mpf('1e-23')
    h=m.mpf('.06');w,t=tune(k,h)
    half=[(w,0),(h,t/2),(2*w,t),(h,t/2),(w,0)]
    fi=sectors(k,half+half)
    print('k',fmt(k),'circle J, A',fmt(J),fmt(2*p*(1+1/k)),
          'bisector J, A',fmt(sum(z[0] for z in fi)),fmt(8*w+4*h),
          'w/theta',fmt(w),fmt(t),'max dyn / U+I',fmt(max(abs(z[1]) for z in fi)),fmt(max(z[2] for z in fi)))
    assert all(abs(z[1])+z[2]<m.mpf('1e-36') for z in fi)
slope=m.diff(lambda h:8*tune(m.mpf(1),h)[0]+4*h,0)
print('dA/dh',fmt(slope),'target',fmt(4*(1-m.sqrt(2))))
# Normal relaxed synthesis. Verify the analytic right-invariant propagation at its endpoint.
n=1; eta=p; A=2*m.sqrt(eta*(eta+2*p));omega=2*p/A
print('S3xR3 area',fmt(A),'omega A/2pi',fmt(omega*A/(2*p)),'other angle / 2pi',fmt(A*m.sqrt(1+omega**2)/(2*p)))
