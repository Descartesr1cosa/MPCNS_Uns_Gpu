#pragma once
// Earth checkpoint schema shared by the solver and the serial mesh preprocessor.
// B is the evolved PERTURBATION face flux; U_Earth contains rho, momentum, E1.
#include <array>
#include <cmath>
#include <cstring>
#include <limits>
#include <map>
#include <stdexcept>
#include "uns/io/MeshIO.h"

namespace earth::checkpoint
{
using Fields = std::map<std::string, uns::io::FieldRecord>;
using Signature = std::array<unsigned long long, 5>;

inline Signature signature(const uns::Mesh &m)
{
    // Sum of owned entity hashes: independent of partition and local numbering.
    // Include coordinates, oriented incidences, materials and boundary names.
    Signature out{};
    const auto &cx=m.cx;
    const uns::Incidence *inc[4]={nullptr,&cx.e2n,&cx.f2e,&cx.c2f};
    for(int d=0;d<4;++d)
    {
        out[d]=cx.ent[d].n_owned;
        for(uns::Id i=0;i<cx.ent[d].n_owned;++i)
        {
            unsigned long long h=14695981039346656037ull;
            auto add=[&](unsigned long long v){for(int b=0;b<8;++b){h^=(v>>(8*b))&255;h*=1099511628211ull;}};
            add(d);add(static_cast<unsigned long long>(cx.ent[d].gid[i]));
            if(d==0)
                for(double v:{m.x[i].x,m.x[i].y,m.x[i].z})
                {unsigned long long bits=0;static_assert(sizeof(bits)==sizeof(v));std::memcpy(&bits,&v,sizeof(v));add(bits);}
            else
            {
                const auto &a=*inc[d];add(a.count(i));
                for(auto k=a.begin(i);k<a.end(i);++k)
                {add(static_cast<unsigned long long>(cx.ent[d-1].gid[a.idx[k]]));add(static_cast<unsigned long long>(a.sgn[k]+1));}
                if(d==2){add(cx.face_tag[i]);for(unsigned char ch:m.tag_names.at(cx.face_tag[i]))add(ch);}
                if(d==3)add(cx.cell_material[i]);
            }
            // Mix the entity hash before the commutative sum.
            h^=h>>30;h*=0xbf58476d1ce4e5b9ull;h^=h>>27;h*=0x94d049bb133111ebull;h^=h>>31;
            out[4]+=h;
        }
    }
    return out;
}
inline std::vector<double> pack(const Signature &s)
{
    std::vector<double> v;
    for(auto x:s){v.push_back(double(x&0xffffffffull));v.push_back(double(x>>32));}
    return v;
}
inline const uns::io::FieldRecord &required(const Fields &f,const std::string &name,uns::Dim dim,int ncomp,std::size_t size)
{
    const auto it=f.find(name);
    if(it==f.end()||it->second.dim!=dim||it->second.ncomp!=ncomp||it->second.values.size()!=size)
        throw std::runtime_error("invalid Earth checkpoint field: "+name);
    for(double v:it->second.values)if(!std::isfinite(v))throw std::runtime_error("nonfinite Earth checkpoint field: "+name);
    return it->second;
}
inline bool is_earth(const Fields &f){return f.count("_earth_model")||f.count("U_Earth");}
inline void validate(const Fields &f,const Signature &s)
{
    const auto &model=required(f,"_earth_model",uns::Dim::Node,1,9).values;
    // version, L, V, n, gamma, dipole_eq_nT, dipole_tilt_deg, rho_min, p_min
    if(model[0]!=1||model[1]<=0||model[2]<=0||model[3]<=0||model[4]<=1||model[5]<0||model[7]<=0||model[8]<=0)
        throw std::runtime_error("unsupported or invalid Earth checkpoint model/units");
    if(required(f,"_earth_mesh",uns::Dim::Node,1,10).values!=pack(s))
        throw std::runtime_error("Earth checkpoint belongs to a different mesh (geometry/topology/global IDs)");
    if(required(f,"_time",uns::Dim::Node,1,1).values[0]<0)
        throw std::runtime_error("negative Earth checkpoint time");
    const double step=required(f,"_earth_step",uns::Dim::Node,1,1).values[0];
    if(step<0||step!=std::floor(step)||step>double(std::numeric_limits<long>::max())-1||step>9007199254740991.0)
        throw std::runtime_error("invalid Earth checkpoint step counter");
    required(f,"U_Earth",uns::Dim::Cell,5,5*s[3]);
    required(f,"B",uns::Dim::Face,1,s[2]);
    for(double age:required(f,"earth_first_order_age",uns::Dim::Cell,1,s[3]).values)
        if(age<0||age>8||age!=std::floor(age))throw std::runtime_error("invalid Earth fallback age");
}
inline Fields index(const std::vector<uns::io::FieldRecord> &records)
{
    Fields f;
    for(const auto &r:records)if(!f.emplace(r.name,r).second)throw std::runtime_error("duplicate checkpoint field: "+r.name);
    return f;
}
} // namespace earth::checkpoint
