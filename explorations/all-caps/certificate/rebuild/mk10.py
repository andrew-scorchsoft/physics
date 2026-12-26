# builds l10.cpp: same engine, state (V,Y,t,rho,s,th) only, condition of Lemma 10 instead of the ones on c
s=open('prove.cpp').read()
s=s.replace("enum {V_,Y_,T_,O_,C_,R_,S_,H_,NN};","enum {V_,Y_,T_,R_,S_,H_,NN};\nstatic const int M=3;")
s=s.replace("Nd V=u[V_],Y=u[Y_],Om=u[O_],c=u[C_],","Nd V=u[V_],Y=u[Y_],")
a=s.index("  Nd rn=(4*CC"); b=s.index("  f[V_]=Z-3*V;"); s=s[:a]+s[b:]
a=s.index("  f[O_]="); b=s.index("  f[R_]=2*rho"); s=s[:a]+s[b:]
s=s.replace("c=E[C_],","")
a=s.index("  Iv cp=c*Pn;"); b=s.index("  if(L10&&"); s=s[:a]+"  if(L(zv)<cur.zv)cur.zv=L(zv); if(L(r)<cur.r)cur.r=L(r);\n"+s[b:]
s=s.replace("if(!ok)L10=false; }","if(!ok){why=\"T1\";return false;} }")
s=s.replace("P0[O_]=Iv(0);P0[C_]=Iv(1)/Iv(2);","").replace("B[O_]=RR*W[3];B[C_]=Iv(1)/Iv(2)+RR*W[4];","").replace("X[O_]=R*W[3];X[C_]=Iv(1)/Iv(2)+R*W[4];","")
s=s.replace("W=IVector(5)","W=IVector(M)").replace("IVector N(5)","IVector N(M)").replace("i<5","i<M").replace("j<5","j<M").replace("i<6;i++)*pr","i<4;i++)*pr")
s=s.replace("HMAX=1./8","HMAX=1./32").replace("h>=HMAX/64","h>=HMAX/16")
open('l10.cpp','w').write(s)
