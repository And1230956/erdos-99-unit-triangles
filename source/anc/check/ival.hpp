// Outward integer intervals on a fixed grid.
#include <array>
#include <cmath>
#include <algorithm>
#include <iostream>
#include <cstdint>
#include <cstdlib>

using std::array;
using B=__int128;
using I=std::int64_t;
constexpr int bits=55;
constexpr I one=I(1)<<bits;
#define require(test) do {if(!(test)){std::cerr<<__FILE__<<" line "<<__LINE__<<" "<<#test<<std::endl;std::abort();}} while(0)
inline I small(B z){ 
    require(z>=-B(INT64_MAX)&&z<=B(INT64_MAX));return I(z);}
inline I down(B z){return small(z>>bits);} // floor division in C++20
inline I urat(B z,int m){require(m>=1);return small((z>0?z+m-1:z)/m);}
inline I drat(B z,int m){return -urat(-z,m);}
struct R {
   I l=0,h=0;
   R()=default;
   R(int t):l(small(B(t)*one)),h(l){}
   R(I a,I b):l(a),h(b){require(l<=h&&l>=-INT64_MAX);}
   long double guess() const{return (l+.0L+h)/(2*one);}
   I mag() const {return std::max(h,-l);}
};
inline R operator-(R a){return R(-a.h,-a.l);}
inline R operator+(R a,R b){return {small(B(a.l)+b.l),small(B(a.h)+b.h)};}
inline R operator-(R a,R b){return a+(-b);}
inline R operator*(R a,int k){
    B x=B(k)*a.l,y=B(k)*a.h;
    return {small(std::min(x,y)),small(std::max(x,y))};
}
inline R operator*(int k,R a){return a*k;}
inline R operator*(R a,R b){
    B p=B(a.l)*b.l,q=B(a.l)*b.h,r=B(a.h)*b.l,s=B(a.h)*b.h;
    return {down(std::min(std::min(p,q),std::min(r,s))),
            -down(-std::max(std::max(p,q),std::max(r,s)))};
}
inline R operator/(R a,int m){return {drat(a.l,m),urat(a.h,m)};}
inline R rat(int a,int m){return {drat(B(a)*one,m),urat(B(a)*one,m)};}
inline R inv(R a){
    if(a.h<0)return -inv(-a);
    require(a.l>0);
    B v=B(one)*one;
    return {small(v/a.h),small((v+a.l-1)/a.l)};
}
const R pi={113187804032455044,113187804032455045};
const R b={31201853486215849,31201853486215850};
const R h={130698018254241056,130698018254241057};
inline R widen(R a){return {small(B(a.l)-1),small(B(a.h)+1)};}
struct SC {R c,s;};
inline SC trig(R a){
   require(a.mag()<I(30)*one);
   int k=int(std::round(a.guess()/(pi.guess()/2)));
   R y=a-k*pi/2;
   require(y.mag()<one*4/5);
   R z=-y*y;
   R s=1,c=1;
   for(int j=10;j>=1;--j){
       s=1+z*s/((2*j)*(2*j+1));
       c=1+z*c/((2*j)*(2*j-1));
   }
   c=widen(c);s=widen(y*s);
   switch((k+44)%4){case 0:return {c,s};case 1:return {-s,c};case 2:return {-c,-s};default:return {s,-c};}
}
inline R sinc(R v,R sv){
    if(v.l>one/2||v.h<-one/2)return sv*inv(v);
    require(v.mag()<one*3/5);
    R z=-v*v,p=1;
    for(int j=9;j>=1;--j)p=1+z*p/((2*j)*(2*j+1));
    return widen(p);
}
