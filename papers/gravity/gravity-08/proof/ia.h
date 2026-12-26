#pragma once
#include <cfenv>
#include <cmath>
#include <algorithm>
using namespace std;
struct I{double n,h; I(double x=0):n(-x),h(x){} I(double l,double u,int):n(-l),h(u){} double lo()const{return -n;} };
static inline I operator+(I a,I b){I r;r.n=a.n+b.n;r.h=a.h+b.h;return r;}
static inline I operator-(I a){I r;r.n=a.h;r.h=a.n;return r;}
static inline I operator-(I a,I b){I r;r.n=a.n+b.h;r.h=a.h+b.n;return r;}
static inline I operator*(I a,I b){double al=-a.n,ah=a.h,bl=-b.n,bh=b.h; I r; r.h=max(max(al*bl,al*bh),max(ah*bl,ah*bh)); r.n=max(max(a.n*bl,a.n*bh),max((-ah)*bl,(-ah)*bh)); return r;}
static I inv(I a){ if(!(a.lo()>0||a.h<0)) return I(-INFINITY,INFINITY,0); I r; double l=a.lo(); r.h=max(1.0/l,1.0/a.h); r.n=max((-1.0)/l,(-1.0)/a.h); return r;}
static I operator/(I a,I b){return a*inv(b);}
static I sq(I a){double l=a.lo(),h=a.h; I r=a*a; if(l<=0&&h>=0) return I(0,r.h,0); return r;}
static I iv(double a,double b){return I(a,b,0);}
