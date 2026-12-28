from toy import *
import sys
De=float(sys.argv[1]); q=De*float(sys.argv[2]); ps=[float(x) for x in sys.argv[3].split(',')]
def C(p0,g):
    try: return cls(shoot(p0,g,De,q),De)
    except Exception: return 9
m=np.sqrt(abs(De*(De-3)))
for p0 in ps:
    gr=np.geomspace(.5,20,150)*max(m,1.5)/q; c=[C(p0,g) for g in gr]
    print(p0,'gr %.3f..%.2f'%(gr[0],gr[-1]),''.join({1:'+',-1:'-',0:'0',9:'?'}[x] for x in c),flush=True)
