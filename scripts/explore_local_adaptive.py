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
for T in [4.2,4.5,4.8,5.,5.5]:
 B=1.7*r
 for it in range(6):
  C=m/r-(B+r)**2-.0005/r**2
  D=np.sqrt(dm*np.sum(.0005**2/(3*r**4*C)));Q=D+np.sqrt(D*D+2*E);q=np.linspace(0,Q,257)
  K=np.maximum(0,E+D*q-q*q/2)
  rates=[];mouts=[];mins=[]
  for cut in Ac:
   xmin=1-r/cut;g=6-4*xmin+xmin*xmin;k=g/r**4
   gam=np.geomspace(np.max(k/C)*1.001,2e7,50);h=gam[:,None]*C[None,:]-k[None,:]
   x=np.maximum(xmin[None,:],-2/(r[None,:]**4*h));val=np.maximum(0,r[None,:]**-4-4*x/r[None,:]**4-h*x*x)
   I4=np.min(gam[:,None]*q[None,:]**2+dm*np.sum(val,axis=1)[:,None],axis=0)
   rates.append(np.sqrt(2*K*I4).max())
   thresh=np.maximum(0,1/r-1/cut)
   lam=np.geomspace(20,1000,60)
   mouts.append(np.min(lam*Q*Q+dm*np.maximum(0,1/(4*lam[:,None]*C*r*r)-thresh).sum(axis=1)))
   mins.append(Q*np.sqrt(dm*np.sum((r>cut)/(C*r*r))))
  wp=(T*np.array(rates)+np.array(mouts))/2;wn=(T*np.array(rates)+np.array(mins))/2
  good=gin>wn+.0001; good[Ac[None,:]>=r[:,None]]=False
  if not np.all(good.any(axis=1)): print('no inward',T,it);break
  idx=np.max(np.where(good,np.arange(len(Ac)),0),axis=1);A=Ac[idx]
  ok=gout>wp[idx,None]+.0001
  if not np.all(ok.any(axis=1)):
   print(T,it,'out fail',np.sum(~ok.any(axis=1)),'deficit',np.min(np.max(gout,axis=1)-wp[idx]));
   # Keep current B where no candidate; update others.
  newB=Y[np.argmax(ok,axis=1)];newB[~ok.any(axis=1)]=B[~ok.any(axis=1)]
  B=newB
  print(T,it,'rangeB',B.min(),B.max(),'A',A.min(),A.max(),'Q',Q,'outerW',wp[idx[-1]],'success',bool(np.all(ok.any(axis=1))),flush=True)
 np.savez('results/local_work/exploratory_uncentered_'+str(T)+'.npz',s=s,A=A,B=B)
