"""Independent re-run with a third prime and fresh lines. Uses the adjacent finite-FI review.
Uses prior tensor and rank code. Only substitutions in memory.
"""
from pathlib import Path
from hashlib import sha256
from sympy import isprime
assert __debug__
repo = Path(__file__).resolve().parent.parent / 'g49-finite-fi'
def get(name, checksum):
    b = (repo/name).read_bytes()
    assert sha256(b).hexdigest()==checksum
    return b.decode()
rank = get('rank.py','9b2b142b06ab9285a4924abba42eeea28288eaa221df65a8ea0852748783b5ad')
phase = get('allphases.py','f4eaa4e7ee12ad5734d698f9f64c57adddeb96ad7e4cd6dc8499c4e9cedd11c0')
rank = rank.split('for q,ll in [')[0].replace('p=1009','p=4001')
assert isprime(4001) and pow(899,2,4001)==4000
phase = phase.replace(next(l for l in phase.splitlines() if l.startswith('exec(')),rank)
phase = phase.replace('314159,314160,314161','1035,4411,4746')
ctx = {'__file__':str(repo/'allphases.py')}
exec(phase,ctx)
assert ctx['p']==4001 and ctx['ii']==899 and ctx['k']==40
print('Fresh six-sector test passed. Seeds 1035,4411,4746.')
# Allow a seventh independent bosonic invariant (Tr w†w)^2 in the relaxed test.
# This is an exploratory falsification check. See text for exact counterexample.
alt = phase[phase.index('labels=['):phase.index('for i in range(0,k,8)')]
alt = alt.replace('def test(seed):','''for h in range(36,44):
    for j in range(36,44):
        polys.append((6,(h,h,j,j),1))
def test(seed):''').replace('(6,44)','(7,44)').replace('72,48','72,56')
alt = alt.replace('D.reshape(72,6,8).sum','D.reshape(72,7,8)[:,:6,:].sum')
alt = alt.replace('D,48','D,56').replace('1035,4411,4746','1035,4411,4746,1436')
print('Exploratory seventh sector with additional seed 1436')
exec(alt,ctx)
assert ctx['k']==40 and ctx['D'].shape==(288,56)
print('Relaxed kernel dimension 16. The central square survives.')
