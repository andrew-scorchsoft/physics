# exact cover check: the OK leaves must tile [0,1]^2 (exact integers); every FAIL is reported
import sys
from collections import Counter
leaf={};fails=0;ev=Counter();r2=0;steps=0;phi1=[];done=0
for f in sys.argv[1:]:
    for l in open(f):
        p=l.split()
        if p[0]=='DONE': done+=1
        if p[0] in('OK','FAIL'):
            k=tuple(map(int,p[1:5]))
            assert k not in leaf, 'duplicate cell'; assert 0<=k[1]<2**k[0] and 0<=k[3]<2**k[2]
            leaf[k]=p[0]
            if p[0]=='FAIL': fails+=1
            else:
                ev[p[5]]+=1; r2=max(r2,float(p[6])); steps+=int(p[7])
                if k[3]==2**k[2]-1: phi1.append((k,p[5],float(p[6])))
M=max(max(k[0],k[2]) for k in leaf); area=sum(4**M>>(k[0]+k[2]) for k in leaf)
rect=[(k[1]<<(M-k[0]),(k[1]+1)<<(M-k[0]),k[3]<<(M-k[2]),(k[3]+1)<<(M-k[2])) for k in leaf]
ov=sum(1 for i in range(len(rect)) for j in range(i) if rect[i][0]<rect[j][1] and rect[j][0]<rect[i][1] and rect[i][2]<rect[j][3] and rect[j][2]<rect[i][3])
print('files finished',done,'of',len(sys.argv)-1,'| cells',len(leaf),'failed',fails,'overlaps',ov,'| total area = 1 exactly:',area==4**M,'| exits',dict(ev),'| largest r2 %.2f'%r2,'| steps',steps)
print('cells touching phi=1:',len(phi1),'all exit through X with Y>0 throughout:',all(e=='X' for _,e,_ in phi1),'| cover s in [0,1]:',sum(2**M>>k[0] for k,_,_ in phi1)==2**M)
print('VERDICT','COVERED' if fails==0 and ov==0 and area==4**M and done==len(sys.argv)-1 else 'NOT COVERED')
