# Exact: for every class of Aut(R), R=E8,E7,E6,D4, and every M: is there a root with zero projection to V_M+V_1 (Phi_M part + fixed part)?  gap -q ref_weyl.g </dev/null > weyl.txt
SizeScreen([4000,24]);;
run:=function(nm,ty,n)
 local L,R,pos,all,simp,refl,gens,G,cl,c,g,mat,B,cp,N,m,divs,M,bad,P,d,r,ev,I,S,i,Gm;
 L:=SimpleLieAlgebra(ty,n,Rationals);R:=RootSystem(L);pos:=PositiveRoots(R);all:=Concatenation(pos,-pos);
 Gm:=BilinearFormMat(R);simp:=SimpleSystem(R);all:=List(all,v->SolutionMat(simp,v)); # coords in simple roots
 S:=IdentityMat(n);
 refl:=List([1..n],i->List([1..n],j->S[j]-2*Gm[j][i]/Gm[i][i]*S[i]));
 gens:=List(refl,m->PermList(List(all,v->Position(all,v*m))));
 Gm:=List([1..n],i->List([1..n],j->simp[i]*Gm*simp[j]));
 for m in List(Filtered(SymmetricGroup(n),p->ForAll([1..n],i->ForAll([1..n],j->Gm[i][j]=Gm[i^p][j^p]))),p->PermutationMat(p,n)) do Add(gens,PermList(List(all,v->Position(all,v*m))));od;
 G:=Group(gens);cl:=ConjugacyClasses(G);Print("G ",nm," order ",Size(G)," classes ",Length(cl),"\n");
 for c in cl do g:=Representative(c);mat:=List(S,v->all[Position(all,v)^g]);N:=Order(mat);I:=mat^0;
  divs:=DivisorsInt(N);ev:=List(divs,d->[d,0]);cp:=CharacteristicPolynomial(mat);
  for i in [1..Length(divs)] do while cp mod CyclotomicPolynomial(Rationals,divs[i])=0*cp do cp:=cp/CyclotomicPolynomial(Rationals,divs[i]);ev[i][2]:=ev[i][2]+1;od;od;
  for M in divs do
   P:=I;for d in divs do if d<>1 and d<>M then P:=P*Value(CyclotomicPolynomial(Rationals,d),mat);fi;od;
   bad:=ForAny(all,v->v*P=0*v);
   Print("W ",nm," ",M," ",not bad," ",Filtered(ev,x->x[2]>0),"\n");
  od;od;
end;;
run("D4","D",4);run("E6","E",6);run("E7","E",7);run("E8","E",8);
