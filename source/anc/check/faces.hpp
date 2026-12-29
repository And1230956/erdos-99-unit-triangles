// Exact fixed point evaluation of one face.
#pragma once
#include "ival.hpp"
#include "parameters.hpp"
#include <ctime>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>
constexpr int nw=15,nchan=2*nw+1;
using C=SC;
inline C mul(C x,C y){return {x.c*y.c-x.s*y.s,x.c*y.s+x.s*y.c};}
inline C sub(C x,C y){return {x.c-y.c,x.s-y.s};}
inline C conj(C x){return {x.c,-x.s};}
inline C rot(C x){return {-x.s,x.c};}
inline C times(C x,R r){return {x.c*r,x.s*r};}
inline C sixth(C x){C y=mul(mul(x,x),x);return mul(y,y);}
inline R dot(C x,C y){return x.c*y.c+x.s*y.s;}
inline R det(C x,C y){return x.c*y.s-x.s*y.c;}
inline R root(R p){
    require(p.h>=0);
    auto s=[](I c){
        require(c>=0&&c<120*one);
        B q=B(c)*one;
        I r=I(std::sqrt((long double)q));
        while(B(r)*r>q)--r;
        while(B(r+1)*(r+1)<=q)++r;
        require(r>=0&&B(r)*r<=q&&B(r+1)*(r+1)>q);
        return r;
    };
    return {s(std::max(I(0),p.l)),s(p.h)+1};
}
inline R decimal(I v){
    constexpr I D=10000000000LL;B num=B(v)*one;
    I q=small(num/D);
    return {q-1,q+1};
}
struct Wave{
    int k,l; C K,e;
    R a[2][9];
};
struct Calibration{
    int id;
    Wave f[nw];
    R g[5][2];
    C basic[6];
    R target;
    Calibration(int idx,int perMille=1010):id(idx),target(rat(perMille,1000)){
        require((idx==0||idx==1)&&perMille>=1000&&perMille<=1010);
        C J={R(1)/2,b};
        basic[0]=idx?C{b,R(1)/2}:C{1,0};
        for(int j=1;j<6;j++)basic[j]=mul(basic[j-1],J);
        R sum=0,ortho=0;
        for(int k=0;k<nw;k++){
            auto &w=f[k];const auto &p=W[id][k];
            w.k=p.k;w.l=p.l;
            for(int u=0;u<2;u++)for(int v=0;v<9;v++)w.a[u][v]=decimal(p.c[u][v]);
            w.K=mul(basic[0],C{R(w.k)+R(w.l)/2,w.l*b});
            R n=root(w.k*w.k+w.k*w.l+w.l*w.l);
            w.e=times(w.K,inv(n));
            sum=sum+w.e.c*w.a[0][0];ortho=ortho+w.e.s*w.a[0][0];
        }
        for(int j=0;j<5;j++)for(int k=0;k<2;k++)g[j][k]=decimal(spin[id][j][k]);
        require((sum-target*rat(idx?2139:2148,10000)).l>=0&&ortho.mag()<one/1000000000);
    }
};
// Recurrences preserve the full complex phases for the nonconstant terms.
inline void characters(const Calibration& d,C u,C*z){
    C x=trig(h*det(d.basic[0],u)),y=trig(h*det(d.basic[1],u));
    C a=mul(x,conj(y));
    C D=mul(x,y),F=mul(x,a),G=mul(y,conj(a));
    z[0]=x;
    if(d.id==0){
        z[1]=y;z[2]=a;
        z[3]=D;z[4]=F;z[5]=G;
        z[6]=mul(x,x);z[7]=mul(y,y);z[8]=mul(a,a);
        z[9]=mul(x,D);z[10]=mul(x,F);
        z[11]=mul(y,D);z[12]=mul(a,F);
        z[13]=mul(y,G);z[14]=mul(a,conj(G));
    }else{
        z[1]=a;z[2]=y;
        z[3]=F;z[4]=D;z[5]=conj(G);
        z[6]=mul(x,x);z[7]=mul(a,a);z[8]=mul(y,y);
        z[9]=mul(x,F);z[10]=mul(a,F);
        z[11]=mul(x,D);z[12]=mul(a,conj(G));
        z[13]=mul(y,D);z[14]=conj(mul(y,G));
    }
}
struct U{
    C v,nearby,w6;
    R tanhalf,fac;
    C phase[nw];
    U(const Calibration& d,C ray):v(ray){
        long double x=v.c.guess(),y=v.s.guess(),best=-2;int m=-1;
        for(int k=0;k<6;k++){
            const auto &a=d.basic[k];
            long double p=a.c.guess()*x+a.s.guess()*y;
            if(p>best)best=p,m=k;
        }
        require(m>=0);
        nearby=d.basic[m];
        R c=dot(nearby,v),s=det(nearby,v);
        require(c.l>one*4/5);
        tanhalf=s*inv(1+c);R r=4*c*c;
        fac=3*c*(r-3)*inv(r-1);
        w6=sixth(v);if(d.id)w6=times(w6,-1);
        characters(d,v,phase);
    }
    R part(const Wave&w,int j) const {
        R t=h*det(w.K,sub(v,nearby));
        R e=dot(w.e,nearby)-det(w.e,nearby)*tanhalf;
        // h*det(K,nearby) is an integral multiple of pi.
        R z=det(w.K,nearby);
        int n=std::lround(z.guess()/b.guess());
        require((z-b*n).mag()<one/4);
        R q=n%2?-1:1;
        return fac*e*q*sinc(t,q*phase[j].s);
    }
};
struct Face{
    R v[nchan]{};
    void edge(const Calibration &d,C dir,R len,R height,R oppCos,bool a0){
        // dir has norm one. Twice the relative midpoint is -height*i*dir.
        R h0=len/2,g=a0?R(std::max(I(0),std::max(oppCos.l,-oppCos.h)),oppCos.mag()):root(1-h0*h0);
        U u(d,mul(dir,C{h0,g})),v0(d,mul(dir,C{h0,-g}));
        C ph[nw];characters(d,times(rot(dir),-height),ph);
        R s=len*len,rho=(s-1)*(s-3),z=(2*s-5)/3;
        for(int j=0;j<nw;j++){
            const auto &w=d.f[j];
            R p=u.part(w,j)*v0.phase[j].c, q=v0.part(w,j)*u.phase[j].c;
            R x=dot(w.e,dir),y=det(w.e,dir);
            R X=x*(len*rho),Y=y*(len*rho),F=x*x-y*y;
            R P[9]={p+q,p*(u.w6.c-1)+q*(v0.w6.c-1),p*u.w6.s+q*v0.w6.s,X,Y,F*X,F*Y,X*z,Y*z};
            auto part=[&](int m){
                R val=0;
                for(int i=0;i<9;i++)val=val+w.a[m][i]*P[i];
                return val;
            };
            auto r=mul(C{part(0),part(1)},conj(ph[j]));
            v[2*j]=v[2*j]+r.c;v[2*j+1]=v[2*j+1]+r.s;
        }
        C F=sixth(dir),p=mul(dir,conj(mul(F,F)));
        R agg=0;
        for(int j=0;j<5;j++,p=mul(p,F))
            agg=agg+p.c*(d.g[j][0]+d.g[j][1]*z);
        v[30]=v[30]+agg*(len*rho);
    }
    R init(const Calibration &d,R a,R x,R y,R t,bool a0){
        R A=a+(pi/3-a)*x,B0=A+(pi-3*A)*y/2,C0=pi-A-B0;
        R H=inv(trig(a).s);
        C e=trig(t),vC=trig(C0),vA=trig(A),vB=trig(B0);
        edge(d,times(mul(e,conj(vB)),-1),H*vA.s,H*vA.c,vA.c,a0);
        edge(d,times(mul(e,vA),-1),H*vB.s,H*vB.c,vB.c,a0);
        edge(d,e,H*vC.s,H*vC.c,vC.c,a0);
        R E=(H*H*vA.s*vB.s*vC.s-b)/2;
        v[30]=v[30]-d.target*E;
        return E;
    }
};

