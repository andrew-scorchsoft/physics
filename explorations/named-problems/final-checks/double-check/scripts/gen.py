from h import *
b=[mpf(-2),mpf(1)]
f,h=coeffs(b,60)
print("static const double HC[60]={"+",".join(nstr(x,20) for x in h)+"};")
