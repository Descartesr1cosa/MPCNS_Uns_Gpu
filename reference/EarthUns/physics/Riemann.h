#pragma once
#include "physics/MHD.h"

namespace earth
{
// HLLD jump conditions of Miyoshi & Kusano (2005), written with vectors in
// the physical face frame. Solve for total B, then transform the flux back
// to E1 and subtract the stationary background stress. No B0 jump is diffused.
inline Flux hlld(Primitive l,Primitive r,const Vec3& B0,const Vec3& n,double bn,double gamma,bool* fallback=nullptr)
{
    if(fallback)*fallback=false;
    l.b+=(bn-dot(l.b,n))*n;r.b+=(bn-dot(r.b,n))*n;
    const double ul=dot(l.u,n),ur=dot(r.u,n);
    const double cl=fast_speed(l,B0,n,gamma),cr=fast_speed(r,B0,n,gamma);
    const double sl=std::min(ul-cl,ur-cr),sr=std::max(ul+cl,ur+cr);
    const auto fl=physical_flux(l,B0,n,gamma),fr=physical_flux(r,B0,n,gamma);
    const double speed=std::max(std::abs(sl),std::abs(sr));
    auto hll=[&]{
        if(fallback)*fallback=true;
        Flux f;f.speed=speed;
        if(sl>=0){f=fl;f.speed=speed;return f;}if(sr<=0){f=fr;f.speed=speed;return f;}
        const auto ql=conservative(l,gamma),qr=conservative(r,gamma);
        for(int k=0;k<5;++k)f.fluid[k]=(sr*fl.fluid[k]-sl*fr.fluid[k]+sl*sr*(qr[k]-ql[k]))/(sr-sl);
        f.induction=(sr*fl.induction-sl*fr.induction+sl*sr*(r.b-l.b))*(1/(sr-sl));return f;
    };
    if(sl>=0){auto f=fl;f.speed=speed;return f;}
    if(sr<=0){auto f=fr;f.speed=speed;return f;}
    struct State{double rho,E;Vec3 u,B;};
    const Vec3 bl=B0+l.b,br=B0+r.b;
    const double Bn=dot(bl,n),ptl=l.p+0.5*dot(bl,bl),ptr=r.p+0.5*dot(br,br);
    const double al=l.rho*(sl-ul),ar=r.rho*(sr-ur);
    const double sm=(ar*ur-al*ul+ptl-ptr)/(ar-al);
    const double pt=ptl+al*(sm-ul);
    if(!std::isfinite(sm)||!std::isfinite(pt)||pt<=0||sm<=sl||sm>=sr)return hll();
    const State L{l.rho,conservative(l,gamma)[4]+dot(B0,l.b)+0.5*dot(B0,B0),l.u,bl};
    const State R{r.rho,conservative(r,gamma)[4]+dot(B0,r.b)+0.5*dot(B0,B0),r.u,br};
    auto admissible=[](const State& q){return std::isfinite(q.E)&&q.rho>0&&
        q.E-0.5*q.rho*dot(q.u,q.u)-0.5*dot(q.B,q.B)>0;};
    auto star=[&](const State& q,double s,double un,double ptotal,State& a){
        const double d=q.rho*(s-un)*(s-sm)-Bn*Bn;
        const Vec3 bt=q.B-Bn*n;
        a.rho=q.rho*(s-un)/(s-sm);
        if(std::abs(d)<1e-12*(q.rho*(s-un)*(s-un)+Bn*Bn))
        {
            if(dot(bt,bt)>1e-20*std::max(1.0,Bn*Bn))return false;
            a.u=q.u+(sm-un)*n;a.B=Bn*n;
        }
        else
        {
            a.u=q.u+(sm-un)*n-(Bn*(sm-un)/d)*bt;
            a.B=Bn*n+((q.rho*(s-un)*(s-un)-Bn*Bn)/d)*bt;
        }
        a.E=((s-un)*q.E-ptotal*un+pt*sm+Bn*(dot(q.u,q.B)-dot(a.u,a.B)))/(s-sm);
        return admissible(a);
    };
    State ls,rs;if(!star(L,sl,ul,ptl,ls)||!star(R,sr,ur,ptr,rs))return hll();
    // Transform jump increments directly into the split variables. This
    // avoids subtracting two large background energy fluxes after the solve.
    auto jump=[&](Flux f,double s,const State& a,const State& b){
        f.fluid[0]+=s*(a.rho-b.rho);
        const Vec3 dm=s*(a.rho*a.u-b.rho*b.u),db=s*(a.B-b.B);
        f.fluid[1]+=dm.x;f.fluid[2]+=dm.y;f.fluid[3]+=dm.z;
        f.fluid[4]+=s*(a.E-b.E)-dot(B0,db);f.induction+=db;f.speed=speed;return f;
    };
    const double rl=std::sqrt(ls.rho),rr=std::sqrt(rs.rho);
    const double sal=sm-std::abs(Bn)/rl,sar=sm+std::abs(Bn)/rr;
    if(sal>=0)return jump(fl,sl,ls,L);
    if(sar<=0)return jump(fr,sr,rs,R);
    if(std::abs(Bn)<1e-12*std::sqrt(std::max(pt,1e-30)))return sm>=0?jump(fl,sl,ls,L):jump(fr,sr,rs,R);
    const double sign=Bn>=0?1.0:-1.0;
    const Vec3 uu=(rl*ls.u+rr*rs.u+sign*(rs.B-ls.B))*(1/(rl+rr));
    const Vec3 bb=(rl*rs.B+rr*ls.B+sign*rl*rr*(rs.u-ls.u))*(1/(rl+rr));
    State ld=ls,rd=rs;ld.u=rd.u=uu;ld.B=rd.B=bb;
    ld.E=ls.E-rl*sign*(dot(ls.u,ls.B)-dot(uu,bb));
    rd.E=rs.E+rr*sign*(dot(rs.u,rs.B)-dot(uu,bb));
    if(!admissible(ld)||!admissible(rd))return hll();
    return sm>=0?jump(jump(fl,sl,ls,L),sal,ld,ls):jump(jump(fr,sr,rs,R),sar,rd,rs);
}
// Keep LLF in low-beta cells, where the current curvilinear CT/HLLD coupling
// has not passed global startup tests. Outside that region HLLD resolves the
// contact/Alfven families; both choices use the same normal CT magnetic field.
inline Flux hybrid_flux(Primitive l,Primitive r,const Vec3& B0,const Vec3& n,double bn,double gamma,
                        double min_beta,bool force_llf=false,bool* used_hlld=nullptr)
{
    l.b+=(bn-dot(l.b,n))*n;r.b+=(bn-dot(r.b,n))*n;
    const auto beta=[&](const Primitive& w){const Vec3 B=B0+w.b;return 2*w.p/std::max(dot(B,B),1e-30);};
    const bool use=!force_llf&&std::min(beta(l),beta(r))>=min_beta;
    if(used_hlld)*used_hlld=use;
    return use?hlld(l,r,B0,n,bn,gamma):rusanov(l,r,B0,n,bn,gamma);
}
} // namespace earth
