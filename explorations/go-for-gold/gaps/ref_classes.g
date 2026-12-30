# Exact class list of Co0 = 2.Co1 from the ATLAS character table (no sampling). usage: gap -q ref_classes.g </dev/null > co0.txt
LoadPackage("ctbllib",false);;
SizeScreen([4000,24]);;
t:=CharacterTable("2.Co1");; chi:=First(Irr(t),x->x[1]=24);; o:=OrdersClassRepresentatives(t);;
Print("classes ",NrConjugacyClasses(t),"\n");
for i in [1..Length(o)] do Print("C ",o[i]," ",EigenvaluesChar(chi,i),"\n"); od;
