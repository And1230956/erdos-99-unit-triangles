// Input is the list of boxes certified to cover the parameter domain by cover.py.
#include "shape.hpp"
int main(){
    int count;
    require((std::cin>>count)&&count>0);
    std::unique_ptr<Workspace> work[2];
    for(int j=0;j<count;j++){
        Cell c;int a;
        require((std::cin>>a)&&(a==0||a==1));
        if(!work[a])work[a]=std::make_unique<Workspace>(a);
        Workspace &w=*work[a];
        for(int i=0;i<4;i++){
            require((std::cin>>c.i[i]>>c.n[i])&&c.i[i]>=0&&c.i[i]<c.n[i]&&c.n[i]<=2000000);
        }
        I d[4];c.limits(a,d);
        Error err(c,d);
        require(!err.overflow);
        w.interpolate(c);
        for(int i=0;i<NS;i++){
            if(w.phase.ok(w.f[i],err.coeff[i/8]))continue;
            std::cerr<<"Not certified. Calibration "<<a<<", box";
            for(int k=0;k<4;k++)std::cerr<<' '<<c.i[k]<<'/'<<c.n[k];
            std::cerr<<", coefficient "<<i<<std::endl;
            return 1;
        }
        if((j+1)%100==0)std::cerr<<"Checked "<<j+1<<" of "<<count<<" boxes in worker"<<std::endl;
    }
    int extra;require(!(std::cin>>extra)&&std::cin.eof());
    std::cout<<count<<std::endl;
}

