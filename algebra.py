"""Symbolic checks of the transfer determinant and the ellipse optimization."""
import sympy as s
from check import need
from flint import arb as R,ctx
ctx.prec=196
a,b,c,z=s.symbols('a b c z')
B=s.Matrix([[1,-1,0],[-1,2,-1],[0,-1,1]])
need(s.expand((s.diag(a,b,c)+z*B).det()-a*b*c-z*(a*b+b*c+2*a*c)-z*z*(a+b+c))==0)
W=s.Matrix([[1,0],[-1,-1],[0,1]])
need(W*W.T==B)
x,y,t=s.symbols('x y t')
J=s.Matrix([[x*(1-x),-x*y],[-x*y,y*(1-y)]])
H=W.T*s.diag(1/x,1/(1-x-y),1/y)*W
need((H*J-s.eye(2)).applyfunc(s.cancel)==s.zeros(2))
need(s.expand((s.eye(2)-t*J).det()-(1-t*(1-x-y)*(x+y)-(2*t-t*t*(1-x-y))*x*y))==0)
u=s.Symbol('u',positive=True)
k=(u-1/u)/2
w=k/(1+k)
h=(u+1)/(2*(1+k))
f=s.cancel(h*h*(h-(1-w)/2))
need(s.cancel(h*h-h+w*(1-w)/2)==0)
need(s.cancel(f-u**4*(1+u)**2/(u**2+2*u-1)**3)==0)
need(s.cancel(f.diff(u)/f-4*(u**2-u-1)/(u*(u+1)*(u**2+2*u-1)))==0)
phi=(1+s.sqrt(5))/2
need(s.simplify(f.subs(u,phi)-phi**5/27)==0)
p=(1+R(5).sqrt())/2
ceiling=R.pi()*R(6).sqrt()/(p*(p.sqrt().sqrt()))
need(ceiling<R('4.21688'))
print('determinant, reduced metric and packing optimization verified')
print('upper ceiling',ceiling.str(15))
