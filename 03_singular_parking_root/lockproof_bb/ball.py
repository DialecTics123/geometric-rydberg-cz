"""Complex disks with a real interval of centres, implemented with mpmath directed rounding."""
from mpmath import iv
I=iv.mpf
class B:
    def __init__(self,c,r=0): self.c=I(c); self.r=I(r)
    def cast(a):return a if isinstance(a,B) else B(a)
    @property
    def mag(self):return abs(self.c)+self.r
    def __add__(self,k):
        k=B.cast(k);return B(self.c+k.c,self.r+k.r)
    __radd__=__add__
    def __neg__(self):return B(-self.c,self.r)
    def __sub__(self,k):return self+(-B.cast(k))
    def __rsub__(self,k):return B.cast(k)+(-self)
    def __mul__(self,k):
        k=B.cast(k)
        return B(self.c*k.c,abs(self.c)*k.r+abs(k.c)*self.r+self.r*k.r)
    __rmul__=__mul__
    def inv(self):
        v=abs(self.c);assert (v-self.r).a>0
        return B(1/self.c,self.r/(v*(v-self.r)))
    def __truediv__(self,k):return self*B.cast(k).inv()
    def __rtruediv__(self,k):return B.cast(k)*self.inv()
    def sqrt(self):
        assert (self.c-self.r).a>0,(self.c,self.r)
        q=iv.sqrt(self.c)
        return B(q,self.r/(q+iv.sqrt(self.c-self.r)))
    def sin(self):return B(iv.sin(self.c),self.r*iv.exp(self.r))
    def cos(self):return B(iv.cos(self.c),self.r*iv.exp(self.r))
