"""One-sided certificates for infinite resonance layouts."""
from fractions import Fraction as F
from itertools import product
from math import ceil, isqrt
import json,sys
from pathlib import Path
from flint import arb as R, acb as C, ctx
ctx.prec=200

def need(x):
    if not x:raise ValueError('certificate failed')

def rational(s):
    need(type(s) is str)
    return F(s)

def ball(x):
    return R(x.numerator)/x.denominator

def adj(M):
    return [[M[(j+1)%3][(i+1)%3]*M[(j+2)%3][(i+2)%3]-
             M[(j+1)%3][(i+2)%3]*M[(j+2)%3][(i+1)%3] for j in range(3)] for i in range(3)]

def det(M):
    H=adj(M)
    return sum(M[0][j]*H[j][0] for j in range(3))

def parameters(row):
    need(type(row) is dict and set(row)=={'lengths','scale','target','basis'})
    L=row['lengths']
    need(type(L) is list and len(L)==3)
    L=list(map(rational,L))
    need(sum(L)==1 and min(L)>=F(1,5))
    A=rational(row['scale']); r=rational(row['target'])
    need(A>0 and r>0)
    D=[b/(a*A) for a,b in zip(L,[1,2,1])]
    E=[1/(A*A*L[j]*L[j+1]) for j in range(2)]
    need(min(D)>r)
    # P = minimum of the lower eigenvalues of the two adjacent 2x2 blocks.
    def up(x):
        n=10**10
        return F(1+isqrt((x*n*n).__floor__()),n)
    P=min((D[j]+D[j+1]-up((D[j]-D[j+1])**2+4*E[j]))/2 for j in range(2))
    p=(r+P)/2
    need(p>r and min(D)>p and all((D[j]-p)*(D[j+1]-p)>E[j] for j in range(2)))
    bound=1+isqrt((max(D)*(E[0]+E[1])/(p-r)).__floor__())
    return L,A,r,D,E,p,bound

def stable(diag,off,shift,r):
    a,b,c=[C(x-r,y) for x,y in zip(diag,shift)]
    u,v=off
    h=[C(1),a+b+c,a*b+a*c+b*c-u-v,a*b*c-u*c-v*a]
    f=[sum(h[j]*h[i-j].conjugate() for j in range(max(0,i-3),min(i+1,4))).real
       for i in range(7)]
    x=f[::2];y=f[1::2]+[R(0)]
    for k in range(6):
        need(y[0]>0)
        z=[x[j]-x[0]/y[0]*y[j] for j in range(1,4)]+[R(0)]
        x,y=y,z

def verify(row,planar=False):
    L,A,r,D,E,p,bound=parameters(row)
    M=row['basis']
    need(type(M) is list and len(M)==3)
    need(all(type(v) is list and len(v)==3 for v in M))
    M=[list(map(rational,v)) for v in M]
    need(det(M)==1)
    if planar:
        need(M[2]==[0,0,1] and M[0][2]==M[1][2]==0)
    # All possible dangerous points have |delta_j| < 2*bound for all j.
    B=[2*bound*L[0]/3,2*bound*L[2]/3,1]
    box=[sum(abs(x)*y for x,y in zip(a,B)) for a in adj(M)]
    ranges=[range(1-ceil(t),ceil(t)) for t in box]
    d=[ball(a) for a in D];e=[ball(a) for a in E];t=ball(r)
    count=0
    for i,j,k in product(*ranges):
        if (i,j,k)<=(0,0,0):continue
        u,v,w=[a*i+b*j+c*k for a,b,c in M]
        if abs(w)>=1:continue
        z=[x/y for x,y in zip([u,-u-v,v],L)]
        if 3*(max(z)-min(z))>=2*bound:continue
        stable(d,e,[R.pi()*ball(a) for a in z],t)
        count+=1
    return bound,count

if __name__=='__main__':
    if len(sys.argv)>1:
        print('slab layout',verify(json.loads(Path(sys.argv[1]).read_text())))
    else:
        row=json.loads(Path('layout.json').read_text())
        print('planar layout',row['target'],verify(row,True))
