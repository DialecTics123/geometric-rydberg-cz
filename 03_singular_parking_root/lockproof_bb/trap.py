"""Self-map bounds for the regular and Briot–Bouquet coordinates on a complex disk."""
from ball import B,I,iv
iv.dps=50
TC=I('-.8972655124061637'); HC=I('1.1492678982743525'); K=iv.sqrt(2)
def data(t,h,k):
    s=(1-t*t).sqrt(); cs=h.cos();sn=h.sin()
    v=-s*cs;z=s*sn
    P=s;Q=t*(h*sn+cs);R=t*(h*cs-sn)
    S=0*t;T=(-t*v/s-k-Q)/k;U=-R
    w=[t,v,z,P,Q,R,S,T,U]
    om=(-2*t*z/s-R-k*k*U)/(z*z/(s*s*s))
    return w,om, k*om/2
def calc(x,w,V,Z,k):  # backwards time; common to disks, formal Taylor, and intervals
    t,v,z,P,Q,R,S,T,U=w
    sw=(v*v+z*z).sqrt()
    ss=(V*V+x*x*Z*Z).sqrt(); tk=-(1-x*x*V*V-x*x*x*x*Z*Z).sqrt()
    zy=z/sw;zr=x*Z/ss;vu=-V/ss
    den=zy*zy/sw+k*x*Z*Z/(ss*ss*ss)
    om=(-2*t*zy-R+k*k*(-2*tk*zr-U))/den
    dw=[-om*v,om*t+z,-v,-om*Q,om*P+R+t*zy,-Q-t*v/sw,
        -om*T,om*S+k*U+k*tk*zr,-k*T-k*tk*vu]
    G=-om*tk-k*x*x*Z
    return dw,G,om
def trap(time,pr,rr,vv,zz,verbose=False):
    k=B(K);tc=B(TC,pr);hc=B(HC,pr)
    w0,V0,Z0=data(tc,hc,k)
    ws=[B(v.c,v.r+I(rr[i])) for i,v in enumerate(w0)]
    V=B(V0.c,V0.r+I(vv));Z=B(Z0.c,Z0.r+I(zz));x=B(0,time)
    dw,G,omega=calc(x,ws,V,Z,k)
    sw=(ws[1]*ws[1]+ws[2]*ws[2]).sqrt()
    augmented_speed=sw+k*x*(V*V+x*x*Z*Z).sqrt()
    assert omega.mag.b<5 and augmented_speed.mag.b<3
    lhs=[(I(time)*b.mag).b for b in dw]+[(abs(G.c-V0.c)+G.r+V0.r).b,(K*I(vv)/2).b]
    rhs=[I(r).a for r in list(rr)+[vv,zz]]
    if verbose:print('requirements', [round(float(a),9) for a in lhs],'ratios',[round(float((a/b).b),6) for a,b in zip(lhs,rhs)],'centres', [round(float(b.c.mid),6) for b in w0]+[float(V0.c.mid),float(Z0.c.mid)])
    return lhs,rhs,([b.mag.b for b in ws]+[V.mag.b,Z.mag.b])
if __name__=='__main__':
    for h in [.0002,.0005,.001,.002,.004,.008]:
        rr=[h*3]*9;vv=.2;zz=.16
        try:
            trap(h,.00001,rr,vv,zz,True)
        except AssertionError as ex:print('error',h,str(ex)[:150])
