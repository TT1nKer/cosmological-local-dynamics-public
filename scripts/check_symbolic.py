"""Symbolic checks of work identity, epicycle frequency and GR constraint."""
import sympy as s

x,v,j,a,adot=s.symbols("x v j a adot",positive=True)
U=j/(2*x**2)-1/x-a*x**2/2
F=j/x**3-1/x**2+a*x
assert s.simplify(s.diff(U,x)*v+v*F+s.diff(U,a)*adot+adot*x**2/2)==0
assert s.simplify(s.diff(U,x,2).subs(j,x-a*x**4)-(1/x**3-4*a))==0
# Nolan proper-time equations, expressed in the dimensionless variables.
eps,h,hp,T,u=s.symbols("eps h hp T u",real=True)
f=1-2*eps/x;chi=f-eps*h*h*x*x
constraint=-chi*T*T-2*eps*x*h/s.sqrt(f)*T*u+eps*u*u/f+eps*j/x**2
du=x*s.sqrt(f)*hp*T*T+(1-3*eps/x)*j/x**3-1/x**2+x*h*h
dT=h/s.sqrt(f)*(1-T*T+3*eps/x*T*T)-2*eps/(x*x*f)*T*u
dc=s.diff(constraint,x)*u+s.diff(constraint,h)*hp*T+s.diff(constraint,u)*du+s.diff(constraint,T)*dT
# Substitute w=sqrt(f)>0 only after differentiating at fixed epsilon.
# Solve the normalization for j, then verify the derivative vanishes on shell.
w=s.symbols("w",positive=True)
replaced=s.factor(s.simplify(dc.subs(eps,x*(1-w*w)/2)))
shell=s.factor(s.simplify((constraint+1).subs(eps,x*(1-w*w)/2)))
j_on_shell=s.solve(shell,j)[0]
assert s.simplify(replaced.subs(j,j_on_shell))==0
print("Energy work identity: PASS")
print("Epicycle frequency: PASS")
print("McVittie mass-shell propagation: PASS")
