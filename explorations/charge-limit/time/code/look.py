from rays import *
for f in sys.argv[1:]:
    d,g=load(f); U=d['U']; i=np.argmax(g.ax(U)[1:-1,6])+1; print(f,d['a'],'al',d.get('al'),'grid',g.ny,g.nt,'R',g.R[i]); 
    th=g.th[::-1]; 
    for k in list(range(0,14))+list(range(14,g.nt,4)): print('th %.4f'%th[k],' '.join('%9.4f'%v for v in U[i,::-1][k]))
