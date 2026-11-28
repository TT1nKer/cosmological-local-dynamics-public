"""Net versus gross current of an explicitly defined affine sheet measure.

This is exact in real arithmetic for that reconstruction, not a bound for
an underlying continuum solver. It avoids counting unresolved point events.
"""
import numpy as np


def _positive_affine_integral(a, b, lo, hi):
    """Integral max(a*r+b,0)/r^2 over positive finite intervals."""
    a,b,lo,hi=np.broadcast_arrays(a,b,lo,hi)
    left=a*lo+b; right=a*hi+b
    active=(left>0)|(right>0)
    x,y=lo.copy(),hi.copy()
    crossing=(left*right<0)&active
    root=np.divide(-b,a,out=np.zeros_like(a),where=a!=0)
    x=np.where(crossing&(left<0),root,x)
    y=np.where(crossing&(right<0),root,y)
    # log1p and the factored reciprocal difference reduce short-cell loss.
    value=a*np.log1p((y-x)/x)+b*(y-x)/(x*y)
    return np.where(active,np.maximum(value,0),0.)


def affine_sheet_current(radii, velocities, segment_masses):
    """Radial nodes x streams, masses per segment x stream; folding allowed.

    Velocity and radius vary affinely in each segment's mass coordinate.
    Zero-length segments are singular and rejected. No continuum accuracy
    or outward rounding is claimed for the floating-point sweep.
    """
    r,v,dm=map(lambda x:np.asarray(x,dtype=float),(radii,velocities,segment_masses))
    if r.ndim!=2 or r.shape!=v.shape or dm.shape!=(r.shape[0]-1,r.shape[1]):
        raise ValueError('expected nodes x streams and segment masses')
    if (not np.all(np.isfinite(r)) or not np.all(np.isfinite(v))
            or not np.all(np.isfinite(dm)) or np.any(r<=0) or np.any(dm<0)):
        raise ValueError('finite positive radii and nonnegative mass required')
    dr=np.diff(r,axis=0); dv=np.diff(v,axis=0)
    if np.any(dr==0):
        raise ValueError('zero-width radial segment is singular')
    a=(dm/abs(dr)*(dv/dr)).ravel()
    b=(dm/abs(dr)*(v[:-1]-dv/dr*r[:-1])).ravel()
    lo=np.minimum(r[:-1],r[1:]).ravel();hi=np.maximum(r[:-1],r[1:]).ravel()
    gross=float(np.sum(_positive_affine_integral(a,b,lo,hi)))
    edge=np.r_[lo,hi]; da=np.r_[a,-a];db=np.r_[b,-b]
    order=np.argsort(edge,kind='stable'); edge=edge[order]
    starts=np.r_[0,np.flatnonzero(np.diff(edge)!=0)+1]
    unique=edge[starts]
    aa=np.cumsum(np.add.reduceat(da[order],starts))[:-1]
    bb=np.cumsum(np.add.reduceat(db[order],starts))[:-1]
    net=float(np.sum(_positive_affine_integral(aa,bb,unique[:-1],unique[1:])))
    signed=float(np.sum(a*np.log1p((hi-lo)/lo)+b*(hi-lo)/(lo*hi)))
    return dict(net_positive=net,gross_positive=gross,signed=signed,
                radial_intervals=len(unique)-1)
