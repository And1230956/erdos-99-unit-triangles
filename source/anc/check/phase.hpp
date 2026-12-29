// Certify the remaining two phase variables by periodic bilinear interpolation.
#pragma once
struct Phase{
    static constexpr int N=16,depth=10,size=N<<depth,Q=1<<30;
    int k[nw],l[nw],w[nw];
    struct Pair {int c,s;};
    Pair tab[size];
    static int entry(R x){
        B y=(B(x.l)+x.h)*Q;
        int v=int((y+one)>>(bits+1));
        require(v>=-Q && v<=Q && B(v-1)*one<=B(x.l)*Q && B(x.h)*Q<=B(v+1)*one);
        return v;
    }
    explicit Phase(const Calibration&d){
        for(int j=0;j<nw;++j){
            k[j]=d.f[j].k;l[j]=d.f[j].l;
            require(k[j]>=-3&&k[j]<=3&&l[j]>=-3&&l[j]<=3);
            w[j]=k[j]*k[j]+l[j]*l[j];
            require(w[j]>=1&&w[j]<=13);
        }
        for(int i=0;i<size;++i){
            auto z=trig(2*pi*rat(i,size));
            tab[i]={entry(z.c),entry(z.s)};
        }
    }
    struct Grid{
        const Phase &g;
        I u[2*nw];
        B cut,margin[depth+1];
        B eval(int x,int y)const{
            B sum=0;
            for(int j=0;j<nw;++j){
                auto z=g.tab[(g.k[j]*x+g.l[j]*y)&(size-1)];
                sum+=B(u[2*j])*z.c+B(u[2*j+1])*z.s;
            }
            return sum;
        }
        bool cell(int x,int y,int d,int level,B a,B b0,B c,B e)const{
            B m=std::max(std::max(a,b0),std::max(c,e));
            if(m<=margin[level])return true;
            if(m>cut||level==depth)return false;
            d/=2;++level;
            B o=eval(x+d,y+d),t=eval(x+d,y),v=eval(x+d,y+2*d);
            B left=eval(x,y+d),right=eval(x+2*d,y+d);
            return cell(x,y,d,level,a,t,left,o)
                && cell(x+d,y,d,level,t,b0,o,right)
                && cell(x,y+d,d,level,left,o,c,v)
                && cell(x+d,y+d,d,level,o,right,v,e);
        }
        bool run()const{
            constexpr int step=size/N;
            B rows[N][N];
            for(int y=0;y<N;y++)for(int x=0;x<N;x++)rows[y][x]=eval(x*step,y*step);
            for(int y=0;y<N;y++)for(int x=0;x<N;x++){
                int yy=(y+1)%N,xx=(x+1)%N;
                if(!cell(x*step,y*step,step,0,rows[y][x],rows[y][xx],rows[yy][x],rows[yy][xx]))return false;
            }
            return true;
        }
    };
    bool ok(const Face& f,I err) const{
        B room=-B(f.v[30].h)-err;
        if(room<0)return false;
        Grid search{*this,{},0,{}};
        B mass=0,weight=0,rough=0;
        auto get=[&](int i)->B{
            R z=f.v[i]; B a=(B(z.l)+z.h)>>1;
            search.u[i]=I(a);
            room-=z.h-a;
            return a<0?-a:a;
        };
        for(int j=0;j<nw;++j){
            B a=get(2*j),c=get(2*j+1);
            mass+=a+c;rough+=std::max(a,c);
            weight+=w[j]*(a+c+std::max(a,c));
        }
        if(mass+rough<=2*room)return true;
        search.cut=room*Q-mass;
        if(search.cut<0)return false;
        B rad=(B(5)*Q*weight+2*N*N-1)/(2*N*N);
        for(int j=0;j<=depth;++j){search.margin[j]=search.cut-rad;rad=(rad+3)/4;}
        return search.run();
    }
};

