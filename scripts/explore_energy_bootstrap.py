"""Unvalidated floating candidate search only; never a proof input."""
import json
import numpy as np
from scipy.integrate import simpson
from scipy.optimize import minimize_scalar
from cosmolocal.cold_shells import ShellModel,shell_fields,initial_depth
s=np.linspace(0,1,2049); model=ShellModel(kick='.015')
r,m,j,jp,w,u,up=shell_fields(s,model)
Ms=.5; dv=.005; dj=.0005; E=Ms*(.015**2/4+dv**2/6)
I=lambda x: Ms*simpson(x,x=s)
I4=I(r**-4)
def phi(x):
 x=np.asarray(x); lower=np.maximum(x,.35)
 return np.where(x<.35,-.5/x-5*np.log(.45/.35),np.where(x<=.45,-1/.45-5*np.log(.45/lower)+1.25*(1/lower-1/.45),-1/x))
def run(A,B,T=2.4):
 C=m/r-(B+r)**2-dj/r**2
 if C.min()<=0:return None
 D=np.sqrt(I(dj*dj/(3*r**4*C)))
 qmax=D+np.sqrt(D*D+2*E)
 a1=np.sqrt(I(r**-8/C)); xmin=1-r/A
 a2=np.max(r**-4*(6-4*xmin+xmin*xmin)/C)
 a3=np.sqrt(I(r**-2/C))
 f=lambda q: np.sqrt(max(0.,2*(E+D*q-q*q/2)*(I4+4*a1*q+a2*q*q)))
 opt=minimize_scalar(lambda q:-f(q),bounds=(0,qmax),method='bounded',options={'xatol':1e-14})
 absolute=-opt.fun; moment=qmax*a3
 W=(T*absolute+moment)/2
 Gout=(abs(u)+dv)**2/2+(j+dj)/2*(r**-2-B**-2)+phi(r)-phi(B)+(B*B-r*r)/2
 Gin=(abs(u)+dv)**2/2+(j-dj)/2*(r**-2-A**-2)+phi(r)-phi(A)+(A*A-r*r)/2
 gapout=-Gout.max(); gapin=-Gin.max(); Tcap=(2*min(gapout,gapin)-moment)/absolute
 return dict(A=A,B=B,absolute_rate=absolute,moment=moment,W=W,gapout=gapout,gapin=gapin,Tcap=Tcap,qmax=qmax,D=D,Cmin=C.min(),I4=I4)
res=[q for A in np.linspace(.21,.345,55) for B in np.linspace(.5,.82,65) if (q:=run(A,B)) is not None]
res.sort(key=lambda x:x['Tcap'],reverse=True)
print(json.dumps(res[:10],indent=2))
open('results/energy_bootstrap/bootstrap_exploration.json','w').write(json.dumps(res,indent=2)+'\n')
