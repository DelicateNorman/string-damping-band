"""Challenge-mode and benchmark rejection tests. Also check an oblique slab basis."""
from check import *
from copy import deepcopy
from exact import finite

base=json.loads(Path('layout.json').read_text())
tests=[]
for key,val in [('target','0'),('scale','-1'),('lengths',['0.19','0.5','0.31']),
                ('lengths',['0.2','0.3','0.4']),('basis',[]),('basis',[[1,0,0]]*3),
                ('basis',[['1','0','0'],['0','1','0'],['0','0','2']]),
                ('scale',True),('target','5'),('scale','2'),('lengths',['0.51','0.2'])]:
    tests.append(dict(base,**{key:val}))
tests.append(dict(base,extra=True))
tests.append(dict(base,target='3.795'))  # below pair cap, but a cubic fails
tests.append(dict(base,basis=[['0','0','1'],['1','0','0'],['0','1','0']],target='3.79'))
tests.append(dict(base,basis=[['1','0','0'],['0','2','0'],['0','0','1/2']]))
count=0
for row in tests:
    try:verify(row)
    except ValueError:count+=1
    else:raise ArithmeticError('invalid or losing layout passed')
for case in [(15,5,5,1200),(12,1,4,1350),(29,7,10,0),(15,4,6,2000)]:
    try:finite(*case)
    except ValueError:count+=1
    else:raise ArithmeticError('invalid or unsupported finite benchmark passed')
print(count,'negative controls rejected')
trial=deepcopy(base)
trial['target']='3.6'
trial['basis'][2][:2]=['1/3','-1/4']
need(verify(trial)[1]>0)
try:verify(trial,True)
except ValueError:print('oblique slab accepted in general mode and rejected by product-basis check')
else:raise ArithmeticError('wrong mode')
