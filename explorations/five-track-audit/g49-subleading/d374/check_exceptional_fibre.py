import runpy
from pathlib import Path
# Execute the independently tested raw quartet fixture and retrieve its actual Wick functions.
e=runpy.run_path(str(Path(__file__).with_name('check_projector.py')))
v=e['val']; g=v.__globals__; m=e['m']
a0,a1,b,c0,c1=map(m.mpf,('4','4.5','5','6','7'))
def P(pair,a,c):
 g['a']=a;g['b']=b
 return v(pair,c)*e['spin']()
def crossed(pair):
 cross_c=P(pair,a1,c1)-P(pair,a1,c0)-P(pair,a0,c1)+P(pair,a0,c0)
 cross_a=P(pair,c1,a1)-P(pair,c1,a0)-P(pair,c0,a1)+P(pair,c0,a0)
 return cross_c-cross_a
d=[crossed(pair) for pair in e['pair']]
assert abs(d[0])>1 and abs(d[0]-d[1])<m.mpf('1e-35')
assert abs(d[2])<m.mpf('1e-35') and abs(d[3])<m.mpf('1e-35')
total=sum(e['weight'][p]*r for p,r in zip(e['pair'],d))
assert abs(total)<m.mpf('1e-35')
print('exceptional rectangle defects:',[m.nstr(r,16) for r in d],'signed residual',m.nstr(total,6))
