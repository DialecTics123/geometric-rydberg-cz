"""Numerical display coordinates for the two analytic families and the extremal.

The plotted samples are not interval enclosures. The three nominal shooting
parameters below are inside the box certified separately in module 03.
"""
from math import acos, cos, pi, sin, sqrt
import numpy as np

KAPPA = sqrt(2)
Q = np.array([1., KAPPA])
T, H, B = -0.8972655124061637, 1.1492678982743525, 1.4133289436854681


def pulse_parameters(k):
    s = 1.5
    # Divided differences remain stable even close to the diagonal k=1.
    def difference(x):
        return x*cos((k+1)*x/2)*np.sinc((k-1)*x/(2*pi))
    def weight(d):
        return (sin(s)-1/sqrt(2))/(sin(s)+sin(d))
    def residual(d):
        z = weight(d)
        return (1-z)*difference(s)-z*difference(d)
    lo, hi = 0., pi/4
    if abs(residual(lo)) > 1e-14:
        assert residual(lo) > 0 and residual(hi) < 0
        for _ in range(55):
            mid = (lo+hi)/2
            if residual(mid) > 0:
                lo = mid
            else:
                hi = mid
    else:
        hi = 0.
    d = (lo+hi)/2
    return 2*acos(1-2*weight(d)), (s+d)/2, s-d


def rotate_z(r, phi):
    c, s = np.cos(phi)[:,None], np.sin(phi)[:,None]
    x, y, z = np.moveaxis(r, -1, 0)
    return np.stack((c*x-s*y, s*x+c*y, z), axis=-1)


def access(n):
    """Backward PMP integration in the rotating frame, initialized at the lock."""
    s = sqrt(1-T*T)
    v, z = -s*cos(H), s*sin(H)
    dv, dz = (H*v+z)/s, (H*z-v)/s
    start = np.array([T,v,z,-1,0,0, s,T*dz,-T*dv, 0,(-T*v/s-KAPPA-T*dz)/KAPPA,T*dv,0.])
    def rhs(y, edge=False):
        t,v,z = y[:6].reshape(2,3).T
        x,c,b = y[6:12].reshape(2,3).T
        sp = np.hypot(v,z)
        if edge:
            vn = np.array([v[0]/sp[0],-1.]); zn = np.array([z[0]/sp[0],0.])
            den = zn[0]**2/sp[0]
        else:
            vn, zn = v/sp, z/sp
            den = Q @ (zn**2/sp)
        om = (Q**2) @ (-2*t*zn-b)/den
        dr = np.column_stack((om*v,-om*t-Q*z,Q*v))
        dp = np.column_stack((om*c,-om*x-Q*b-Q*t*zn,Q*c+Q*t*vn))
        return -np.r_[dr.ravel(),dp.ravel(),om]
    om = -rhs(start,True)[-1]
    tau = np.r_[0.,2e-7+(B-2e-7)*np.linspace(0, 1, n)**1.5]
    y = start+tau[1]*rhs(start,True)
    y[3:6] = [-1+(om*tau[1])**2/2, -tau[1]*om, KAPPA*om*tau[1]**2/2]
    states = [start, y]
    for step in np.diff(tau[1:]):
        k1 = rhs(y); k2 = rhs(y+step*k1/2); k3 = rhs(y+step*k2/2); k4 = rhs(y+step*k3)
        y = y+step*(k1+2*k2+2*k3+k4)/6
        states.append(y)
    states = np.asarray(states)[::-1]
    return B-tau[::-1], states[:,:6].reshape(-1,2,3), states[:,-1]


def parking(n=1200):
    a, rr, phase = access(n)
    assert np.max(abs(rr[0,:,:2])) < 2e-7
    # Lock phase is zero by choice of horizontal axes.
    reg = rotate_z(rr, phase)
    hold = np.linspace(0,2*H,n)
    u = H-hold
    s = sqrt(1-T*T)
    locked = np.zeros((n,2,3))
    locked[:,0] = np.column_stack((np.full(n,T),-s*np.cos(u),s*np.sin(u)))
    locked[:,1,0] = -1.
    mirror = np.array([1.,1.,-1.])
    ah = np.r_[a,B+hold[1:],2*B+2*H-a[-2::-1]]
    ph = np.r_[phase,np.zeros(n-1),phase[-2::-1]]
    rh = np.concatenate((reg,locked[1:],reg[-2::-1]*mirror))
    ahalf = 2*(B+H)
    area = np.r_[ah,ahalf+ah[1:]]
    rays = np.concatenate((rh,-rh[1:]))
    phi = np.r_[ph,ph[1:]]
    # Gauge phi(0)=0 for the drive trace and both simultaneous rays.
    rays = rotate_z(rays, np.full(len(phi),-phi[0]))
    phi -= phi[0]
    field = np.column_stack((np.cos(phi),np.sin(phi),np.zeros(len(phi))))
    speeds = np.linalg.norm(np.cross(field[:,None,:],rays),axis=2)
    rate = np.einsum('ij,ikj->ik',field,rays)*Q
    dynamic = np.vstack((np.zeros(2),np.cumsum(np.diff(area)[:,None]*(rate[:-1]+rate[1:])/2,axis=0)))
    def primitive(v):
        return 2*(1-np.cos(v))-0.5*v*np.sin(v)
    lam = -1-KAPPA*T*(primitive(H)-primitive(u))
    ranges = [(B,B+2*H),(ahalf+B,ahalf+B+2*H)]
    return area,rays,phi,speeds,dynamic,ranges,lam,hold


def five_lobes(n=240):
    """Exact Bloch rotations on five constant axes; positive areas only."""
    a = pi/(2*KAPPA)
    rays = [np.array([[[0.,0.,1.],[0.,0.,1.]]])]
    for axis,length in [(0,a),(1,pi),(0,2*a),(1,pi),(0,a)]:
        e = np.eye(3)[axis]; r = rays[-1][-1]; u = np.linspace(0,length,n)[1:,None]*Q
        c,s = np.cos(u)[:,:,None],np.sin(u)[:,:,None]
        rays.append(r*c+np.cross(e,r)*s+np.outer(r@e,e)*(1-c))
    return np.concatenate(rays)
