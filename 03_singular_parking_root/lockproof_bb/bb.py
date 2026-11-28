"""Briot--Bouquet launch of the strong-branch parking extremal, with sensitivities.
initial(t,h) gives 12 triples (value,d/dt,d/dh), each an mpmath.iv interval,
ordered t1,v1,z1,tk,vk,zk,P1x,P1y,P1z,Pkx,Pky,Pkz, at tau=1/256.
"""
from mpmath import iv
from functools import lru_cache
from trap import trap,data,calc,TC,HC,K
I=iv.mpf

class D:
    __slots__=('a','t','h')
    def __init__(self,a,t=0,h=0):
        self.a=I(a);self.t=I(t);self.h=I(h)
    @staticmethod
    def cast(x):return x if isinstance(x,D) else D(x)
    def __add__(self,y):
        y=D.cast(y);return D(self.a+y.a,self.t+y.t,self.h+y.h)
    __radd__=__add__
    def __neg__(self):return D(-self.a,-self.t,-self.h)
    def __sub__(self,y):return self+(-D.cast(y))
    def __rsub__(self,y):return D.cast(y)+(-self)
    def __mul__(self,y):
        y=D.cast(y);return D(self.a*y.a,self.t*y.a+self.a*y.t,self.h*y.a+self.a*y.h)
    __rmul__=__mul__
    def inv(self):
        a=1/self.a;b=-a*a;return D(a,b*self.t,b*self.h)
    def __truediv__(self,y):return self*D.cast(y).inv()
    def __rtruediv__(self,y):return D.cast(y)*self.inv()
    def sqrt(self):
        a=iv.sqrt(self.a);b=1/(2*a);return D(a,b*self.t,b*self.h)
    def sin(self):
        b=iv.cos(self.a);return D(iv.sin(self.a),b*self.t,b*self.h)
    def cos(self):
        b=-iv.sin(self.a);return D(iv.cos(self.a),b*self.t,b*self.h)

class S:
    """Taylor series expression graph; all variable coefficients are dual intervals."""
    def __init__(self,c=None,op='const',left=None,right=None):
        self.c=[] if c is None else [D.cast(x) for x in c]
        self.op=op;self.l=left;self.r=right;self.scale=None
    @staticmethod
    def cast(x):return x if isinstance(x,S) else S([x])
    def __add__(self,x):return S(op='+',left=self,right=S.cast(x))
    __radd__=__add__
    def __neg__(self):return S(op='-',left=self)
    def __sub__(self,x):return self+(-S.cast(x))
    def __rsub__(self,x):return S.cast(x)+(-self)
    def __mul__(self,x):return S(op='*',left=self,right=S.cast(x))
    __rmul__=__mul__
    def inv(self):return S(op='inv',left=self)
    def __truediv__(self,x):return self*S.cast(x).inv()
    def __rtruediv__(self,x):return S.cast(x)*self.inv()
    def sqrt(self):return S(op='sqrt',left=self)
    def get(self,n):
        if n<len(self.c):return self.c[n]
        if self.op=='const':return ZERO
        assert self.op!='src'
        while len(self.c)<n:self.get(len(self.c))
        a,b=self.l,self.r;op=self.op;ac=a.get(n)
        if op=='+':c=ac+b.get(n)
        elif op=='-':c=-ac
        elif op=='*':
            if a.op=='const':c=sum((a.c[j]*b.get(n-j) for j in range(min(len(a.c),n+1))),ZERO)
            elif b.op=='const':c=sum((acj*b.c[j] for j in range(min(len(b.c),n+1)) for acj in [a.get(n-j)]),ZERO)
            else:c=sum((a.get(j)*b.get(n-j) for j in range(n+1)),ZERO)
        elif op=='inv':
            if n==0:c=ac.inv()
            else:c=-sum((a.get(j)*self.c[n-j] for j in range(1,n+1)),ZERO)*self.c[0]
        elif op=='sqrt':
            if n==0:
                c=ac.sqrt();self.scale=(2*c).inv()
            else:c=(ac-sum((self.c[j]*self.c[n-j] for j in range(1,n)),ZERO))*self.scale
        self.c.append(c);return c

ZERO=D(0)
def nodes(roots):
    seen=set()
    def walk(x):
        if x is None or x in seen:return
        seen.add(x);walk(x.l);walk(x.r)
    for x in roots:walk(x)
    return seen

RR=['.00235','.0071','.00197','.0164','.00160','.0101','.00427','.00630','.0140']
@lru_cache(maxsize=1)
def enclosure():
    l,r,M=trap(I('.01'),I('.00001'),RR,'.123','.092')
    assert all(x<y for x,y in zip(l,r))
    return M
def initial(t,h,T=None,order=56,extras=False):
    T=I(1)/256 if T is None else I(T)
    assert T.a>0 and T.b<I('.01').a
    # The complex parameter polydisk used in trap has radii 1e-5; each point
    # in this real box can be surrounded by a radius 5e-6 complex circle.
    assert abs(I(t)-TC).b<=I('0.0000049').a and abs(I(h)-HC).b<=I('0.0000049').a
    M=enclosure()
    k=D(K);W,V0,Z0=data(D(t,1,0),D(h,0,1),k)
    vars=[S([x],'src') for x in W+[V0,Z0]];w=vars[:9];V,Z=vars[9:]
    tau=S([0,1])
    dw,G,om=calc(tau,w,V,Z,S([k]))
    if extras:
        sig=(w[1]*w[1]+w[2]*w[2]).sqrt()+S([k])*tau*(V*V+tau*tau*Z*Z).sqrt()
        dw=dw+[-om,sig]
        w=w+[S([0],'src'),S([0],'src')]
        vars=w[:9]+[V,Z]+w[9:]
        M=M+[I('.05'),I('.03')]
    graph=nodes(dw+[G,om])
    for n in range(1,order+1):
        for var,rate in zip(w,dw):var.c.append(rate.get(n-1)/n)
        if n==1:G.get(0)
        V.c.append(ZERO);Z.c.append(ZERO)
        V.c[n]=G.get(n)/(n+1)
        Z.c[n]=k*V.c[n]/(n+2)
        # Placeholder values have no effect on [tau^n]G. A few subordinate
        # nodes do use them, so invalidate that layer before the next call.
        for node in graph:
            if node.op not in ('src','const') and len(node.c)>n:node.c.pop()
    p=T/I('.01')
    tail=p**(order+1)/(1-p)
    out=[];scale=D(T)
    for var,upper in zip(vars,M):
        val=ZERO
        for coeff in reversed(var.c):val=val*scale+coeff
        rem=I([-1,1])*tail*upper
        val=val+D(rem,rem/I('.000005'),rem/I('.000005'));out.append(val)
    t1,v1,z1,P,Q,R,S0,S1,S2,V,Z=out[:11]
    vk=-scale*V;zk=scale*scale*Z
    tk=-(1-vk*vk-zk*zk).sqrt()
    return [(x.a,x.t,x.h) for x in ([t1,v1,z1,tk,vk,zk,P,Q,R,S0,S1,S2]+out[11:])]
if __name__=='__main__':
    import sys,json
    rad=I(sys.argv[1]) if len(sys.argv)>1 else I('0')
    b=initial(TC+rad*I([-1,1]),HC+rad*I([-1,1]))
    for row in b:print(' '.join(str(z) for z in row))
