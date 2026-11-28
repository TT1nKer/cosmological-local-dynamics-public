"""Floating candidate exploration only; no output enters a proof unchecked."""
import numpy as np
from scipy.optimize import minimize_scalar
ns=1024;s=(np.arange(ns)+.5)/ns;r=.35+.1*s;m=.5+.5*s;j=m*r-r**4;u=.015*np.sin(2*np.pi*s);dm=.5/ns
E=.5*(.015**2/4+.005**2/6)
phi=lambda r: np.where(r<.35,-.5/r-5*np.log(.45/.35),np.where(r<=.45,-1/.45-5*np.log(.45/r)+1.25*(1/r-1/.45),-1/r))
Ac=np.linspace(.22,.44,111)
gin=-(np.abs(u[:,None])+.005)**2/2-(j[:,None]-.0005)/2*(r[:,None]**-2-Ac[None,:]**-2)-phi(r[:,None])+phi(Ac[None,:])-(Ac[None,:]**2-r[:,None]**2)/2
Y=np.linspace(.351,.85,1000)
gout=-(np.abs(u[:,None])+.005)**2/2-(j[:,None]+.0005)/2*(r[:,None]**-2-Y[None,:]**-2)-phi(r[:,None])+phi(Y[None,:])-(Y[None,:]**2-r[:,None]**2)/2
gout[Y[None,:]<=r[:,None]]=-np.inf
for T in [4.2,4.5,4.8,5.2]:
 B=1.7*r
 for it in range(5):
  C=m/r-(B+r)**2-.0005/r**2;d=.0005/(r*r*C)
  D2=dm*np.sum(C*d*d/3);Ee=E+D2/2;Q=np.sqrt(2*Ee);q=np.linspace(0,Q,257);K=np.maximum(0,Ee-q*q/2)
  rates=[];mouts=[];mins=[]
  for cut in Ac:
   xmin=1-r/cut;g=6-4*xmin+xmin*xmin;k=g/r**4
   gam=np.geomspace(np.max(k/C)*1.001,2e7,60);h=gam[:,None]*C[None,:]-k[None,:];gc=gam[:,None]*C[None,:]
   x=np.maximum(xmin[None,:],(gc*d-2/r**4)/h)
   worst=np.maximum(0,r**-4-4*x/r**4+k*x*x-gc*(x-d)**2)
   avg=r**-4+4/(r**8*h)+gc*k/h*d*d/3
   # Above-cut labels use the averaged unrestricted quadratic maximum;
   # below-cut labels use their largest shift. All float diagnostic only.
   worst=np.where(xmin[None,:]<=d[None,:],cut**-4,worst)
   val=np.where(r[None,:]>=cut,avg,worst)
   I4=np.min(gam[:,None]*q[None,:]**2+dm*np.sum(val,axis=1)[:,None],axis=0)
   rates.append(np.sqrt(2*K*I4).max())
   lam=np.geomspace(20,1000,100);aa=1/(4*lam[:,None]*C*r*r)-xmin/r;w=d/r
   hinge=np.where(aa>=w,aa,np.where(aa<=-w,0,(aa+w)**2/(4*w)))
   mouts.append(np.min(lam*Q*Q+dm*(np.minimum(xmin,0)/r+hinge).sum(axis=1)))
   mins.append(Q*np.sqrt(dm*np.sum((r>cut)/(C*r*r))))
  wp=(T*np.array(rates)+np.array(mouts))/2;wn=(T*np.array(rates)+np.array(mins))/2
  good=gin>wn+.0002;good[Ac[None,:]>=r[:,None]]=False
  idx=np.max(np.where(good,np.arange(len(Ac)),0),axis=1);A=Ac[idx]
  ok=gout>wp[idx,None]+.0002
  newB=Y[np.argmax(ok,axis=1)];newB[~ok.any(axis=1)]=B[~ok.any(axis=1)];B=newB
  print(T,it,'rangeB',B.min(),B.max(),'A',A.min(),A.max(),'Q',Q,'outerW',wp[idx[-1]],'deficit',np.min(np.max(gout,axis=1)-wp[idx]),'success',bool(np.all(ok.any(axis=1))),flush=True)
 np.savez('results/local_work/exploratory_centered_'+str(T)+'.npz',s=s,A=A,B=B)
