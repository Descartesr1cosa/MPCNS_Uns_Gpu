#pragma once
#include <cmath>
#include <cstdint>
#ifdef __CUDACC__
#define HD __host__ __device__
#else
#define HD
#endif
struct V {
 double x=0,y=0,z=0;
 HD V()=default;
 HD V(double a,double b,double c):x(a),y(b),z(c){}
 HD V& operator+=(V b){x+=b.x;y+=b.y;z+=b.z;return *this;}
 HD V& operator-=(V b){x-=b.x;y-=b.y;z-=b.z;return *this;}
 HD V& operator*=(double s){x*=s;y*=s;z*=s;return *this;}
};
HD inline V operator+(V a,V b){return a+=b;}
HD inline V operator-(V a,V b){return a-=b;}
HD inline V operator*(double s,V a){return a*=s;}
HD inline V operator*(V a,double s){return a*=s;}
HD inline double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
HD inline V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
HD inline double norm(V a){return sqrt(dot(a,a));}
