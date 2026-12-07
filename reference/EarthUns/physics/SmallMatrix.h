#pragma once
#include <algorithm>
#include <cmath>
#include "uns/core/Types.h"
namespace earth
{
inline bool inverse3(const double *m,double *a)
{
    const double d=m[0]*(m[4]*m[8]-m[5]*m[7])-m[1]*(m[3]*m[8]-m[5]*m[6])+m[2]*(m[3]*m[7]-m[4]*m[6]);
    const double scale=std::max({std::abs(m[0]),std::abs(m[4]),std::abs(m[8]),1e-300});
    if(std::abs(d)<1e-12*scale*scale*scale)return false;
    a[0]=(m[4]*m[8]-m[5]*m[7])/d;a[1]=(m[2]*m[7]-m[1]*m[8])/d;a[2]=(m[1]*m[5]-m[2]*m[4])/d;
    a[3]=(m[5]*m[6]-m[3]*m[8])/d;a[4]=(m[0]*m[8]-m[2]*m[6])/d;a[5]=(m[2]*m[3]-m[0]*m[5])/d;
    a[6]=(m[3]*m[7]-m[4]*m[6])/d;a[7]=(m[1]*m[6]-m[0]*m[7])/d;a[8]=(m[0]*m[4]-m[1]*m[3])/d;return true;
}
inline uns::Vec3 multiply3(const double *a,const uns::Vec3& x)
{return {a[0]*x.x+a[1]*x.y+a[2]*x.z,a[3]*x.x+a[4]*x.y+a[5]*x.z,a[6]*x.x+a[7]*x.y+a[8]*x.z};}
}
