"""Outward-rounded complex interval array operations."""
import numpy as np
from mpmath import iv
from math import factorial

iv.dps = 45
down = lambda x: np.nextafter(x, -np.inf)
up = lambda x: np.nextafter(x, np.inf)


class I:
    """An array of outward-rounded binary64 intervals."""
    def __init__(self, lo, hi=None):
        self.lo = np.asarray(lo, float)
        self.hi = self.lo if hi is None else np.asarray(hi, float)

    def __getitem__(self, key):
        return I(self.lo[key], self.hi[key])

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, b):
        b = interval(b)
        return I(down(self.lo+b.lo), up(self.hi+b.hi))

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-interval(b))

    def __mul__(self, b):
        b = interval(b)
        c = [self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi]
        return I(down(np.minimum.reduce(np.broadcast_arrays(*c))),
                 up(np.maximum.reduce(np.broadcast_arrays(*c))))

    __rmul__ = __mul__

    def square(self):
        low = np.maximum(0., np.maximum(self.lo, -self.hi))
        high = np.maximum(abs(self.lo), abs(self.hi))
        return I(down(low*low), up(high*high))

    def mid(self):
        return (self.lo+self.hi)*.5


def interval(v):
    return v if isinstance(v, I) else I(v)


def from_iv(v):
    return I(down(float(v.a)), up(float(v.b)))


def cplus(a, b):
    return a[0]+b[0], a[1]+b[1]


def cmul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def abs2(z):
    return z[0].square()+z[1].square()


