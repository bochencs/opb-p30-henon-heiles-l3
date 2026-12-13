#pragma once
#include <cmath>
struct Real {
    double hi,lo;
    Real(double high=0,double low=0):hi(high),lo(low){}
    static Real norm(double high,double low){
        double total=high+low;
        return {total,low-(total-high)};
    }
    Real operator-()const{return {-hi,-lo};}
    friend Real operator+(Real left,Real right){
        double total=left.hi+right.hi,offset=total-left.hi;
        return norm(total,((left.hi-(total-offset))+(right.hi-offset))+(left.lo+right.lo));
    }
    friend Real operator-(Real left,Real right){return left+(-right);}
    friend Real operator*(Real left,Real right){
        double prod=left.hi*right.hi;
        return norm(prod,std::fma(left.hi,right.hi,-prod)+(left.hi*right.lo+left.lo*right.hi));
    }
    friend Real operator/(Real left,Real right){
        double first=left.hi/right.hi;
        Real residual=left-right*first;
        return norm(first,(residual.hi+residual.lo)/right.hi);
    }
    friend bool operator<=(Real left,Real right){return (left-right).hi<=0;}
};
inline Real sqrt(Real val){
    Real approx=std::sqrt(val.hi);
    return approx+(val-approx*approx)/(2*approx);
}
