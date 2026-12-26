"""Finite-string checks. The physical coordinates are a/Q and 1-c/Q."""
from flint import acb_poly, arb as R, fmpz_poly, ctx
from check import need
from math import gcd
ctx.prec=256

def finite(Q,a,c,p,t=1000):
    need(all(type(i) is int for i in [Q,a,c,p,t]))
    b=Q-a-c
    need(min(a,b,c)*5>=Q>=3 and p>0 and t>0 and gcd(Q,gcd(a,c))==1)
    x=fmpz_poly([0,1])
    def w(n):return x**n-1
    poly=4*t*t*w(Q)+2*p*t*(w(a)*w(b+c)+w(c)*w(a+b))+p*p*w(a)*w(b)*w(c)
    # Independently propagate right- and left-moving wave amplitudes.
    u=fmpz_poly([1])
    v=-u
    for n in [a,b]:
        u*=x**n
        u,v=(2*t+p)*u+p*v,-p*u+(2*t-p)*v
    need(poly==u*x**c+v)
    g,r=divmod(poly,x-1)
    need(not r and g[0] and g(1))
    roots=acb_poly(g).roots(1.e-24,maxprec=1024)
    need(len(roots)==Q-1)
    rates=[-abs(z).log()*(Q*R(Q-1).sqrt()/2) for z in roots]
    need(all(x>0 for x in rates))
    best=rates[0]
    for r in rates[1:]:
        if r<best:best=r
        elif not r>best:best=best.union(r)
    return best

if __name__=='__main__':
    for v in [(13,4,6,1247),(29,7,10,1905),(43,15,18,2139),(59,15,17,2742),
              (83,25,26,2988)]:
        print(*v,finite(*v).str(12))
