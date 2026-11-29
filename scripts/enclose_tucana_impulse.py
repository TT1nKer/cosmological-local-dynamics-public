"""Outward-rounded necessary bound with an unbounded third velocity and arbitrary forcing."""
import json
import math
import numpy as np
from flint import arb,ctx
from passage_forcing import MEASUREMENTS

OUT=MEASUREMENTS.parent/"tucana_followup"
ctx.prec=128
A=arb
H=A(".0674");OM=A(".315");END=A(".299")
G=A("4.30091e-6");C=A("7.8");M=A("3e12")
RS=(G*M/(100*A(".070")**2))**(A(1)/3)/C
GM=G*M/((1+C).log()-C/(1+C))


def down(x):return np.nextafter(x,-np.inf)
def up(x):return np.nextafter(x,np.inf)
def lo(a):return down(float(a.lower()))
def hi(a):return up(float(a.upper()))


def gravity(r):
    u=r/RS
    return GM*((1+u).log()-u/(1+u))/r**2


def geometry():
    """Nominal sky data recomputed with exact decimal inputs and interval trig."""
    obj=json.loads((MEASUREMENTS/"measurements.json").read_text())
    def basis(row):
        ra,dec=[A(str(a))*A.pi()/180 for a in row["center_deg"]]
        return ([dec.cos()*ra.cos(),dec.cos()*ra.sin(),dec.sin()],
                [-ra.sin(),ra.cos(),A(0)],[-dec.sin()*ra.cos(),-dec.sin()*ra.sin(),dec.cos()])
    d=obj["galaxies"]["Tucana"];h=obj["M31"]
    axis=basis(h)[0]
    c,e,n=[sum(i*j for i,j in zip(v,axis,strict=True)) for v in basis(d)]
    val=lambda row,k:A(str(row[k][0]))
    distance=val(d,"D_kpc")
    x=val(h,"D_kpc")-distance*c
    y=distance*(1-c*c).sqrt()
    b=c*val(d,"vlos_kms")-val(h,"vlos_kms")+A("4.7404704635")*distance*(e*val(d,"pm_east_masyr")+n*val(d,"pm_north_masyr"))
    return x,y,b


X,Y,B=geometry()
# The force table rounds down the physical radius; NFW g(r) decreases.
SPACING=4  # knots per physical kpc
GUP=np.array([hi(gravity(A(i)/SPACING)) for i in range(300*SPACING,5000*SPACING+1)])


def inverse_a_rate(a):
    return 1/(H*(OM*a**3+(1-OM)*a**6).sqrt())


def times(steps, end=END):
    da=(1-end)/steps
    for i in range(steps):
        a=1-i*da;l=a-da
        # Monotone integrand in the exact relation dLambda/(-da).
        dl=da*inverse_a_rate(a);du=da*inverse_a_rate(l)
        yield (lo(l),hi(a),hi(a**3),lo(dl),hi(du),lo(dl**2/2),hi(du**2/2))


def advance(z,p,d,u):
    pl,ph=p
    return (down(z[0]+down(pl*np.where(pl<0,u,d))),up(z[1]+up(ph*np.where(ph>0,u,d))))


def coarse_tube(z,p,c,da,al,au):
    sl=down(p[0]-up(c*da));sh=up(p[1]+up(c*da))
    low=down(z[0]+down(np.minimum(0,sl)*da))
    high=up(z[1]+up(np.maximum(0,sh)*da))
    return (down(low*np.where(low<0,au,al)),up(high*np.where(high>0,au,al)))


def minabs(z):
    return np.maximum(0,np.maximum(z[0],-z[1]))


def lower_norm(x,y):
    # x,y are nonnegative; max with zero protects exact zero underflow.
    return np.maximum(0,down(np.sqrt(np.maximum(0,down(down(x*x)+down(y*y))))))


def gupper(radius, table=GUP):
    index=np.floor(np.minimum(5000,np.maximum(300,radius))*SPACING).astype(int)-300*SPACING
    return table[index]


def force(z,other,rmin,g):
    def ratio(ext):
        extent=np.maximum(0,ext)
        denominator=np.maximum(1e-90,lower_norm(extent,other))
        return np.minimum(1.,np.minimum(up(extent/rmin),up(extent/denominator)))
    return (-up(g*ratio(z[1])),up(g*ratio(-z[0])))


def preliminary(floor=127.,geometry_bounds=None,budget_ceiling=160,*,table=GUP,transverse_limit=4000.):
    x0,y0,b0=(X,Y,B) if geometry_bounds is None else geometry_bounds
    # There can be no entry at a>=.93 with J<=160. Until first sphere
    # contact g<=g(300), and the helpful impulse can be shifted to today.
    lmax=A(".07")*inverse_a_rate(A(".93"))
    acceleration_cap=A(float(table[0]))
    early=A(".93")*(x0-acceleration_cap*lmax**2/2)
    assert b0+H*x0>budget_ceiling and early>300
    # If there is a hit at a<=.93 then Lambda >= .07/H. The recentered
    # transverse momentum cannot put the finite initial displacement on target
    # if it exceeds this bound. The extension down to a=.299 covers 11 Gyr.
    lower_lambda=A(".07")/H
    lookback=lambda a:2/(3*H*(1-OM).sqrt())*(((1-OM)/OM).sqrt().asinh()-(((1-OM)/OM).sqrt()*a**(A(3)/2)).asinh())
    duration=lookback(END)
    tail=(y0+300/END)/lower_lambda+H*y0+budget_ceiling/2+duration*acceleration_cap
    assert tail<transverse_limit and duration*A(".97779222168")>11
    # Independently enclose the old scalar premise on the same force table.
    # A path with <=127 helpful projected impulse stays outside the x-plane.
    x=lo(x0);p=lo(b0+H*x0-floor);xmin=math.inf
    for al,au,a3,dl,du,dl2,du2 in times(3000):
        tube=coarse_tube((x,x),(p,p),up(table[0]*a3),du,al,au)
        rx=float(tube[0]);xmin=min(xmin,rx)
        if rx<=300:raise ArithmeticError("Scalar premise unresolved")
        f=-up(gupper(rx,table)*a3)
        x=advance(advance((x,x),(p,p),dl,du),(f,f),dl2,du2)[0]
        p=advance((p,p),(f,f),dl,du)[0]
    return dict(extended_horizon_gyr_lower=float(lo(duration*A(".97779222168"))),early_x_kpc_lower=float(lo(early)),
                recentered_abs_transverse_limit_kms=float(hi(tail)),scalar_floor_for_helpful_kms=floor,scalar_tube_lower_kpc=xmin)


def classify(cells,J,steps,floor=127.,geometry_bounds=None,*,table=GUP,time_cells=times,initial_hubble=H):
    x0,y0,b0=(X,Y,B) if geometry_bounds is None else geometry_bounds
    jlo,jhi,wlo,whi=cells.T
    jy=up(np.sqrt(np.maximum(0,up(up(J*J)-down(jlo*jlo)))))
    x=(np.full(len(cells),lo(x0)),np.full(len(cells),hi(x0)))
    y=(np.full(len(cells),lo(y0)),np.full(len(cells),hi(y0)))
    px=(down(lo(b0+initial_hubble*x0)-jhi),up(hi(b0+initial_hubble*x0)+up(jhi-floor)))
    py=(down(down(wlo+lo(initial_hubble*y0))-up(.5*jy)),up(up(whi+hi(initial_hubble*y0))+up(.5*jy)))
    nearest=np.full(len(cells),np.inf)
    for al,au,a3,dl,du,dl2,du2 in time_cells(steps):
        c=up(table[0]*a3)
        tx=coarse_tube(x,px,c,du,al,au);ty=coarse_tube(y,py,c,du,al,au)
        xm,ym=minabs(tx),minabs(ty)
        r=lower_norm(xm,ym)
        nearest=np.minimum(nearest,r)
        # Once a cell touches the aperture it stays unresolved at this level.
        # The force cap remains conditional on no previous encounter.
        rmin=np.maximum(300,r);g=up(gupper(rmin,table)*a3)
        fx=force(tx,ym,rmin,g);fy=force(ty,xm,rmin,g)
        x=advance(advance(x,px,dl,du),fx,dl2,du2);px=advance(px,fx,dl,du)
        y=advance(advance(y,py,dl,du),fy,dl2,du2);py=advance(py,fy,dl,du)
    dead=nearest>300
    return cells[~dead],dict(steps=steps,input_cells=len(cells),unresolved=int((~dead).sum()),
                              least_excluding_radius_lower_kpc=float(np.min(nearest[dead])) if any(dead) else None)


def divide(cells,nj,nw):
    parts=[]
    for jl,jh,wl,wh in cells:
        js=np.linspace(jl,jh,nj+1);ws=np.linspace(wl,wh,nw+1)
        parts.extend([a,b,c,d] for a,b in zip(js[:-1],js[1:]) for c,d in zip(ws[:-1],ws[1:]))
    return np.array(parts)


def run(J,levels,floor=127.,geometry_bounds=None,*,table=GUP,transverse_limit=4000.,time_cells=times,initial_hubble=H):
    cells=np.array([[floor,float(J),-transverse_limit,transverse_limit]])
    result=[]
    for n,j,w in levels:
        cells=divide(cells,j,w)
        cells,row=classify(cells,float(J),n,floor,geometry_bounds,table=table,time_cells=time_cells,initial_hubble=initial_hubble)
        result.append(row)
        print(J,row,flush=True)
        if not len(cells):break
    return dict(budget_kms=J,excluded=not len(cells),levels=result)


def main():
    premise=preliminary()
    levels=[(256,6,400),(1152,5,12),(3072,4,4)]
    reports=[run(j,levels) for j in (143.,144.)]
    # Positive control: a known 157.31 km/s witness must survive.
    reports.append(run(158.,levels[:2]))
    if reports[-1]["excluded"] or not reports[0]["excluded"]:raise ArithmeticError("Unexpected certificate")
    out=dict(arithmetic="128-bit Arb constants; outward nextafter for binary64 arithmetic; monotone 0.25-kpc force table",nominal_X_Y_B=[[lo(a),hi(a)] for a in (X,Y,B)],premise=premise,reports=reports)
    (OUT/"impulse_enclosure.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
