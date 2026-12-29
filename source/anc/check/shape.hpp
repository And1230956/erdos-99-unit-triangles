// On a product box, interpolate the 31 scalar amplitudes at 8^4 points.
// The final remainder bound applies to their trigonometric combination at any phase.
#pragma once
#include "faces.hpp"
#include "tables.hpp"
#include "phase.hpp"
#include <numeric>
#include <memory>
constexpr int NS=4096;
struct Cell{
    int i[4]={},n[4]={1,1,1,1};
    R map(int j,R r)const{
        if(j==0)return (pi/6)*(1+r);
        if(j==3)return 2*pi*r;
        return r;
    }
    R width(int j)const{return (j==0?pi/6:(j==3?pi*2:R(1)))/n[j];}
    bool left()const{return i[0]==0&&i[1]==0&&i[2]==0;}
    bool right()const{return i[0]==n[0]-1;}
    void samples(R X[4][8]) const{
        for(int j=0;j<4;j++){
            require(n[j]>=1&&n[j]<=2000000&&i[j]>=0&&i[j]<n[j]);
            for(int k=0;k<8;k++)X[j][k]=map(j,rat(20*i[j]+nodes[k],20*n[j]));
        }
    }
    void limits(int id,I *d)const{
        int m[3]={16,8,4},b[3],e[3];
        for(int j=0;j<3;j++){
            require(n[j]>=1&&n[j]<=2000000&&i[j]>=0&&i[j]<n[j]);
            b[j]=i[j]*m[j]/n[j];e[j]=((i[j]+1)*m[j]-1)/n[j];
        }
        std::fill_n(d,4,0);
        for(int a=b[0];a<=e[0];a++)for(int x=b[1];x<=e[1];x++)for(int y=b[2];y<=e[2];y++)
            for(int j=0;j<4;j++)d[j]=std::max(d[j],deriv[id][a][x][y][j]);
    }
};
inline I upfrac(B a,I d){
    require(a>=0&&d>=1);return small((a+d-1)/d);
}
struct Error{
    // coeff[a][x][y] does not depend on t
    I coeff[512];
    bool left,right,overflow=false;
    I part[4],normal[4]{};
    Error(const Cell &c,const I *d):left(c.left()),right(c.right()){
        require(!(left&&right));
        int order[4]={0,1,2,3};
        for(int j=0;j<4;j++){
            R v=c.width(j);
            require(v.h<=one);
            for(int k=0;k<3;k++)v=v*v;
            require(v.h<=one&&d[j]>=0);
            // input derivative unit 1e-6. max unscaled term 2^55 * 2^63 * 262.
            B t=B(v.h)*d[j];
            if(t>B(30)*one*1000000000000LL/262){part[j]=normal[j]=40*one;continue;}
            normal[j]=upfrac(t*52,1000000000000LL);
            part[j]=upfrac(t*262,1000000000000LL);
        }
        // descending errors; a first at the all-equilateral face, t last at the other zero
        std::sort(order+int(right),order+(left?3:4),[&](int i,int j){
            return normal[i]>normal[j]||(normal[i]==normal[j]&&i<j);
        });
        I mul[4]={1,21,441,9261},den[4]={1,10,100,1000};
        if(*std::max_element(normal,normal+4)>one/2){
            overflow=true;return;
        }
        for(int a=0;a<8;a++)for(int x=0;x<8;x++)for(int y=0;y<8;y++){
            int idx[3]={a,x,y};B e=0;
            for(int k=0;k<4;k++){
                int j=order[k];I u=normal[j];
                if(left){
                    if(j==3){
                        if(a+x+y>0)e+=upfrac(B(u)*105,10);
                        continue;
                    }
                    if(idx[j]==0)u=0;
                    if(idx[j]==1)u=part[j];
                }
                if(right){
                    if(a==7)u=0;
                    if(a==6&&j==0)u=part[j];
                    if(j!=0){
                        e+=upfrac(B(u)*mul[k-1]*(a==6?10:24),den[k-1]*(a==6?1:10));
                        continue;
                    }
                }
                e+=upfrac(B(u)*mul[k],den[k]);
            }
            coeff[(a*8+x)*8+y]=small(e);
        }
    }
};
inline void combine(Face *f,int stride){
    Face g[8];
    for(int k=1;k<7;k++)for(int j=0;j<nchan;j++){
        B l=0,r=0;
        for(int i=0;i<8;i++){
            B a=weights[k][i];const R v=f[i*stride].v[j];
            l+=a*(a<0?v.h:v.l);r+=a*(a<0?v.l:v.h);
        }
        g[k].v[j]={drat(l,denom[k]),urat(r,denom[k])};
    }
    for(int k=1;k<7;k++)f[k*stride]=g[k];
}
struct Workspace{
    Calibration d;
    Phase phase;
    Face f[NS];
    Workspace(int k):d(k),phase(d)
    {}
    void interpolate(const Cell&c){
        R X[4][8];c.samples(X);
        for(int a=0;a<8;a++)for(int x=0;x<8;x++)for(int y=0;y<8;y++){
            Face *r=f+((a*8+x)*8+y)*8;
            if((c.left()&&a+x+y==0)||(c.right()&&a==7)){
                std::fill_n(r,8,Face());
                continue;
            }
            for(int m=0;m<8;m++){
                r[m]=Face();
                r[m].init(d,X[0][a],X[1][x],X[2][y],X[3][m],c.i[0]==0&&a==0);
            }
        }
        for(int s=1;s<NS;s*=8)for(int j=0;j<NS;j+=8*s)for(int k=j;k<j+s;k++)combine(f+k,s);
    }
};

