"""Independent enclosure of the same finite test using complex polynomial roots."""
from flint import acb_poly as P, acb,arb,ctx
from fractions import Fraction as F
from pathlib import Path
import json

def need(x):
    if not x:raise ValueError("root test failed")

def decimal(x):
    return arb(x.numerator)/x.denominator

def run():
    ctx.prec=320
    d=json.loads(Path('layout.json').read_text())
    a=F(65662,100000); length=F(33865,100000)
    A=F(29601,100000)
    need(list(map(F,d['lengths']))==[length,1-2*length,length] and F(d['scale'])==A)
    need([list(map(F,q)) for q in d['basis']]==
         [[a,a/2+1/(2*a),0],[-a,-a/2+1/(2*a),0],[0,0,1]])
    # Each normalized detuning is at most 244 in magnitude in the finite region.
    # Thus |u|,|v| < 83, |j|=a |u+v| < 110, |i+j/2|=|u-v|/(2a) < 127.
    best=arb(10000);count=0
    for j in range(-110,111):
        for i in range(0,184):
            if i==0 and j<=0:continue
            x=a*(i+F(j,2))
            y=F(j,2)/a
            h=[x+y,-2*y,y-x]
            L=[length,1-2*length,length]
            z=[r/l for r,l in zip(h,L)]
            if max(z)-min(z)>=244:continue
            # Scalar cubic from expanding the exact string characteristic at three nodes.
            p,q,r=[P([acb(0,arb.pi()*decimal(b)),decimal(l)]) for l,b in zip(L,h)]
            J=decimal(A)
            poly=p+q+r+J*(p*q+q*r+2*p*r)+J*J*p*q*r
            roots=poly.roots(1.e-40,maxprec=640)
            need(len(roots)==3)
            for root in roots:
                s=-root.real
                need(s>decimal(F(d['target'])))
                if s<best:best=s;arg=(i,j)
                elif not s>best:best=best.union(s);arg=None
            count+=1
    need(count==3297)
    need(arg==(1,0) and best>arb("3.79483632") and best<arb("3.79483634"))
    print('isolated cubics',count,'smallest test value',best.str(14),'at',arg)

if __name__=='__main__':run()
