// Interval verification of the constants in Lemma C (centre lemma). Args: s-case(1 or 3) v2
#include "ia.h"
#include <cstdio>
#include <cstdlib>
struct Par{double f1,ch,a0,a1,b0,b1,p0,p1,q0,q1,K,d;};
int main(int c,char**v){ fesetround(FE_UPWARD); int k=atoi(v[1]); double v2=atof(v[2]); I k0((double)k), s=I(1.0)/k0, s3=I(3.0)/k0;
  Par P= k==1? Par{.40,2.3,.30,.46,-.02,.12,.4,1.5,.4,2.0,1.0,.25} : Par{.40,.62,.30,.50,-.02,.20,.15,.8,.0,.8,.5,.33};
  double zm=3*v2; int nz=60,nu=40; double worst[20]; for(double&x:worst)x=1e9; auto up=[&](int i,I e){worst[i]=min(worst[i],e.lo());};
  I f0=I(1.0)/I(3.0);
  for(int i=0;i<nz;i++)for(int j=0;j<nu;j++)for(int kf=0;kf<4;kf++){ I z=iv(zm*i/nz,zm*(i+1)/nz); double sh=s.h; I u=iv(sh*j/nu,sh*(j+1)/nu); double df=(P.f1-f0.lo())/4; I f=iv(f0.lo()+df*kf,f0.lo()+df*(kf+1));
    I ph=f*z,E=inv(I(1.0)-I(2.0)*ph),gh=(f+u)*E,g=gh*z,w=(I(1.0)+u)*z,y=u*z,gv=(I(1.0)+I(2.0)*g)*E,E2=E*E;
    // f1 barrier: (3f1-1) - f1 k0 (1+u) ghat z >0  at v=f1 z (use E at f1)
    {I F(P.f1),e=inv(I(1.0)-I(2.0)*F*z); up(0,(I(3.0)*F-I(1.0))-F*k0*(I(1.0)+u)*(F+u)*e*z);}
    I al=iv(P.a0,P.a1),be=iv(P.b0,P.b1),p=iv(P.p0,P.p1),q=iv(P.q0,P.q1); 
    auto Al=[&](I a,I b){return I(1.0)-I(3.0)*a+(k0*a+b)*(g+w*gv*a);}; auto Be=[&](I a,I b){return -(I(3.0)*b)+(b+k0*a)*(g+w*(E+gv*b));};
    up(1,Al(I(P.a0),be)); up(2,-Al(I(P.a1),be)); up(3,Be(al,I(P.b0))); up(4,-Be(al,I(P.b1)));
    I ah=iv(0,P.ch),a=ah*z; I one(1.0),two(2.0),four(4.0),t13=one+s3;
    auto R=[&](I a){return (k0-one)*g-w*E+k0*a;};
    I Hz0=gh*(g+t13)-two*u*E+s3*(one+u)*E; // H/z
    up(5,I(5.0)*I(P.ch)-Hz0-I(P.ch)*(R(I(P.ch)*z)+k0*(one+u)*g)); up(6,Hz0);
    auto Pp=[&](I p,I q){I mz=g+w*gv*al; I Hz=(two*g+t13)*gv*al-four*y*E2*al+s3*(E+two*w*E2*al); I Rz=(k0-one)*gv*al-E-two*w*E2*al+k0*p; return -(I(5.0)*p)+Hz+p*R(a)+a*Rz+q*mz+p*k0*mz;};
    auto Qp=[&](I p,I q){I my=g+w*(E+gv*be); I Hy=(two*g+t13)*(E+gv*be)-two*E-four*y*E2*be+s3*(E+two*w*E2*be); I Ry=(k0-one)*(E+gv*be)-E-two*w*E2*be+k0*q; return -(I(5.0)*q)+Hy+q*R(a)+a*Ry+q*my+p*k0*my;};
    up(7,Pp(I(P.p0),q)); up(8,-Pp(I(P.p1),q)); up(9,Qp(p,I(P.q0))); up(10,-Qp(p,I(P.q1))); up(11,q+k0*p);
    up(12,(one+u)*(s3-a)-two*u);
  }
  // T inequality on 0<=v<=v2, z<=3v, D=v-ph
  I D0=I(P.d)*I(v2),K(P.K); int nv=60; double ymax=0.385*P.K*D0.h*1.001;
  for(int i=0;i<nv;i++)for(int j=0;j<60;j++)for(int m=0;m<20;m++){ I vv=iv(v2*i/nv,v2*(i+1)/nv), rr=iv(3.0*j/60,3.0*(j+1)/60), z=rr*vv; I u=iv(s.h*m/20,s.h*(m+1)/20);
    I E=inv(I(1.0)-I(2.0)*vv),y=u*z,w=y+z,g=(vv+y)*E,gv=(I(1.0)+I(2.0)*g)*E; I ph=iv(f0.lo(),P.f1)*z; I D=vv-ph; if(D.h<0)continue; if(D.lo()<0)D=iv(0,D.h); I th=sq(D/D0);
    I Y=iv(-(I(P.ch)*z).h,ymax), aL=iv(0,P.ch)*z; I cY=-I(3.0)+I(2.0)*k0*aL+(k0-I(1.0))*g-w*E+k0*Y; I eta=iv(0,1)*w*gv*(iv(P.b0,P.b1)+k0*iv(P.a0,P.a1)); if(eta.lo()<0) eta=iv(-(w*gv*I(fabs(P.b0))).h,eta.h);
    // 1+3s+K[cY(1-th)+(1-3th)(1-eta)] = 1+3s+K[e-2-eta+th(3eta-e)], e=cY+3
    I e=cY+I(3.0); up(13,I(1.0)+s3+K*(e-I(2.0)-eta+th*(I(3.0)*eta-e))); up(14,-cY-I(1.5));
    I X=iv((s3-I(P.ch)*z-I(ymax)).lo(),s3.h); up(15,X*(X-g)-K*w*g*I(P.a1)); up(16,s3-g); }
  for(int j=0;j<200;j++){ I z=iv(v2*j/200,v2*(j+1)/200); I D=I(v2)-I(P.f1)*z; up(17,D); /* D>=this; K D(th-1)-ch z increasing in D */ up(18,sq(D/D0)-I(1.0)); up(19,K*D*(sq(D/D0)-I(1.0))-I(P.ch)*z);}
  bool ok=true; const char*nm[]={"f1","a0","a1","b0","b1","chat","H>0","p0","p1","q0","q1","q+k0p","wXL-2y","brace","cY<-1.5","sigma","g<3s","entryD","entryTh","entryT"}; for(int i=0;i<20;i++){printf("%s %.4g%s  ",nm[i],worst[i],worst[i]>0||(i==6&&worst[i]>=0)?"":" <-- FAIL"); if(!(worst[i]>0))ok=false;} printf("\nLemma constants s=1/%d v2=%g: %s\n",k,v2,ok?"VERIFIED":"not verified"); }
