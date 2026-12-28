from light import *
for f in ['q_a12_k015','q_a12_k008','w100_k011','w100_k015','q_a8.5_k006','w100_k005']:
    b=Br.load('sol/%s.pkl'%f,'x'); print(f,0,b.g.al,alfor(b),kpar(b))
