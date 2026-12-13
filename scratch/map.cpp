#include <algorithm>
#include <array>
#include <cmath>
#ifdef PRECISE
#include "precise.hpp"
constexpr int order=32;
#else
using Real=double;
constexpr int order=20;
#endif
struct Jet {
    Real val,dy,dp;
    Jet operator+(Jet other)const{return {val+other.val,dy+other.dy,dp+other.dp};}
    Jet operator-(Jet other)const{return {val-other.val,dy-other.dy,dp-other.dp};}
    Jet operator*(Real scale)const{return {val*scale,dy*scale,dp*scale};}
    Jet operator*(Jet other)const{return {val*other.val,val*other.dy+dy*other.val,val*other.dp+dp*other.val};}
};
void evolve(Real energy,Real pos,Real mom,int count,Real* out){
    Real speed=sqrt(2*energy-pos*pos*(1-2*pos/3)-mom*mom);
    Jet xx{},yy{pos,1,0},px{speed,(pos*pos-pos)/speed,-mom/speed},py{mom,0,1};
    Real elapsed=0;
    const int limit=100*count;
    for(int step=0;step<limit;step++){
        Jet xs[order+2]={xx,px},ys[order+2]={yy,py};
        for(int deg=0;deg<order;deg++){
            Jet fx{},fy{};
            for(int idx=0;idx<=deg;idx++){
                int rev=deg-idx;
                fx=fx-xs[idx]*ys[rev];
                fy=fy+ys[idx]*ys[rev]-xs[idx]*xs[rev];
            }
            Real factor=Real(1)/((deg+1)*(deg+2));
            xs[deg+2]=(fx*2-xs[deg])*factor;
            ys[deg+2]=(fy-ys[deg])*factor;
        }
        auto eval=[&](Real dt){
            xx=yy=px=py={};
            for(int idx=order;idx>=0;idx--){
                xx=xx*dt+xs[idx]; yy=yy*dt+ys[idx];
                px=px*dt+xs[idx+1]*(idx+1); py=py*dt+ys[idx+1]*(idx+1);
            }
        };
        Real dt=.22,old=xx.val;
        eval(dt);
        if(old*xx.val<=0 && step && --count==0){
            for(int rep=0;rep<6;rep++){dt=dt-xx.val/px.val; eval(dt);}
            Jet delta={0,-xx.dy/px.val,-xx.dp/px.val};
            yy=yy+delta*py.val; py=py+delta*(yy.val*(yy.val-1));
            std::array<Real,7> result={yy.val,py.val,yy.dy,yy.dp,py.dy,py.dp,elapsed+dt};
            std::copy(result.begin(),result.end(),out); return;
        }
        elapsed=elapsed+dt;
    }
    for(int idx=0;idx<7;idx++)out[idx]=NAN;
}
#ifdef PRECISE
extern "C" void refine(Real* input,int count,Real* output){evolve(input[0],input[1],input[2],count,output);}
#else
extern "C" void iterate(double energy,double pos,double mom,int count,double* out){evolve(energy,pos,mom,count,out);}
#endif
