"""Plot the string and the slow resonance region of the reduced problem."""
import numpy as np
import json
from fractions import Fraction
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

d=json.loads(Path('layout.json').read_text())
A=float(d['scale'])
L=np.array(d['lengths'],float)
B=np.diag(L**(-.5))
H=B@np.array([[1,-1,0],[-1,2,-1],[0,-1,1]])@B/A
M=np.array([[float(Fraction(x)) for x in row[:2]] for row in d['basis'][:2]])
u,v=np.meshgrid(np.linspace(-2.7,2.7,430),np.linspace(-2.7,2.7,430))
Z=np.broadcast_to(H,(*u.shape,3,3)).astype(complex)
J=np.arange(3)
Z[...,J,J]+=1j*np.pi*np.stack([u,-u-v,v],axis=-1)/L
G=np.linalg.eigvals(Z).real.min(axis=-1)
fig=plt.figure(figsize=(11,4.3))
ink='#153552'
teal='#00675a'
clay='#b1481f'
fig.text(.015,.90,'Two locations, three vibrating spans',color=ink,weight='bold',size=16)
fig.text(.015,.80,'A unit string with fixed ends and identical viscous dampers',color=ink,size=10.2)
a=fig.add_axes([.02,.20,.51,.53])
a.plot([0,1],[.55,.55],color=ink,lw=2.1)
for x in [0,1]:
    a.plot([x,x],[.44,.66],color=ink,lw=3)
for x in [L[0],1-L[2]]:
    a.scatter([x],[.55],color=clay,s=65,zorder=6)
    a.plot([x,x],[.55,.31],color=teal,lw=2)
    a.plot([x-.036,x+.036],[.31,.31],color=teal,lw=3)
    a.plot([x-.055,x-.055,x+.055,x+.055],[.39,.2,.2,.39],color=teal,lw=2)
    a.plot([x,x],[.2,.09],color=teal,lw=2)
    a.plot([x-.08,x+.08],[.09,.09],color=ink,lw=2)
    a.text(x+.085,.26,'α',color=teal,fontsize=13)
for j,x in enumerate([L[0]/2,.5,1-L[2]/2]):
    a.text(x,.67,str(L[j]),ha='center',color=ink,size=11)
a.set(xlim=(-.05,1.05),ylim=(-.03,.84));a.axis('off')
fig.text(.026,.103,'Shown at the limiting span fractions of a certified design.',color=ink,size=10.2)
fig.text(.026,.040,'The actual locations are adjusted as the bandwidth grows.',color=ink,size=10.2)
b=fig.add_axes([.606,.145,.306,.76])
b.set_title('Resonance offsets',fontsize=13,weight='bold',color=ink,pad=10)
cmap=LinearSegmentedColormap.from_list('decay',['#b2401c','#ecba8e','#fff4e1','#d7eae8','#78b7b1'])
img=b.contourf(u,v,G,levels=np.arange(0,8.01,.1),extend='max',cmap=cmap)
b.contour(u,v,G,levels=[float(d['target'])],colors=[clay],linewidths=1.2)
i,j=np.mgrid[-6:7,-6:7]
pts=M@np.array([i.ravel(),j.ravel()])
b.scatter(*pts,color=ink,s=19)
b.scatter([0],[0],marker='x',color='white',s=48,zorder=5)
b.set(xlim=(-2.7,2.7),ylim=(-2.7,2.7),xlabel='u',ylabel='v',aspect='equal')
bar=fig.colorbar(img,cax=fig.add_axes([.93,.17,.012,.69]),ticks=[0,2,4,6,8])
bar.outline.set_visible(False)
fig.savefig('flow.png',dpi=170)
