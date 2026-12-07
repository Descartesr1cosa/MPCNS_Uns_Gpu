#include "driver/EarthSolver.h"
#include "physics/Riemann.h"
#include "physics/SmallMatrix.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include "induction/Current.h"
#include "uns/geometry/Reconstruct.h"
#include "uns/io/VtkWriter.h"

namespace earth
{
using namespace uns;
namespace
{
bool finite(const Vec3 &v) { return std::isfinite(v.x)&&std::isfinite(v.y)&&std::isfinite(v.z); }
Vec3 vector_param(const Params &p, const char *key, Vec3 def)
{
    if (!p.has(key)) return def;
    const auto v=p.get_doubles(key);
    if (v.size()!=3) throw std::runtime_error(std::string(key)+" needs three components");
    return {v[0],v[1],v[2]};
}
double blend(double r, double centre, double width)
{
    const double t=std::clamp((r-centre)/width+0.5,0.0,1.0);
    return t*t*(3-2*t);
}
}

EarthParams EarthParams::from_params(const Params &p)
{
    EarthParams e;
    e.L=p.get_double("earth_radius_m",e.L);
    e.V=p.get_double("earth_velocity_ref_m_s",e.V);
    e.n=p.get_double("earth_density_ref_m3",e.n);
    e.gamma=p.get_double("gamma",e.gamma);
    e.cfl=p.get_double("CFL",e.cfl);
    e.sw_n_cc=p.get_double("sw_n_cc",e.sw_n_cc);
    e.sw_p_nPa=p.get_double("sw_p_nPa",e.sw_p_nPa);
    e.sw_u_kms=vector_param(p,"sw_u_kms",e.sw_u_kms);
    e.sw_B_nT=vector_param(p,"sw_B_nT",e.sw_B_nT);
    e.dipole_eq_nT=p.get_double("earth_dipole_eq_nT",e.dipole_eq_nT);
    e.dipole_tilt_deg=p.get_double("earth_dipole_tilt_deg",e.dipole_tilt_deg);
    e.inner_n_cc=p.get_double("earth_inner_n_cc",e.inner_n_cc);
    e.inner_p_nPa=p.get_double("earth_inner_p_nPa",e.inner_p_nPa);
    e.initial_density_power=p.get_double("earth_initial_density_power",e.initial_density_power);
    e.initial_density_radius=p.get_double("earth_initial_density_radius",e.initial_density_radius);
    e.initial_background_n_cc=p.get_double("earth_initial_background_n_cc",e.initial_background_n_cc);
    e.thermal_slope_fraction=p.get_double("earth_thermal_slope_fraction",e.thermal_slope_fraction);
    e.hlld_min_beta=p.get_double("earth_hlld_min_beta",e.hlld_min_beta);
    e.inner_bc=p.get_string("earth_inner_bc",e.inner_bc);
    e.transition_r=p.get_double("earth_transition_r",e.transition_r);
    e.transition_width=p.get_double("earth_transition_width",e.transition_width);
    e.rho_floor=p.get_double("earth_rho_min",e.rho_floor);
    e.p_floor=p.get_double("earth_p_min",e.p_floor);
    e.end_s=p.get_double("earth_end_time_s",e.end_s);
    e.sample_interval_s=p.get_double("earth_sample_interval_s",e.sample_interval_s);
    e.wall_limit_s=p.get_double("earth_wall_limit_s",e.wall_limit_s);
    e.ct_energy_sync=p.get_bool("earth_ct_energy_sync",e.ct_energy_sync);
    e.ct_energy_flux=p.get_bool("earth_ct_energy_flux",e.ct_energy_flux);
    e.second_order=p.get_bool("earth_second_order",e.second_order);
    e.uct=p.get_double("earth_uct",e.uct);
    e.solar_wind_boundary=p.get_bool("earth_solar_wind_boundary",e.solar_wind_boundary);
    e.screen_radius=p.get_double("earth_screen_radius",e.screen_radius);
    e.screen_width=p.get_double("earth_screen_width",e.screen_width);
    e.max_steps=p.get_int("max_Nstep",e.max_steps);
    e.probe_gid=p.get_int("earth_probe_gid",e.probe_gid);
    e.log_every=p.get_int("log_every",e.log_every);
    e.output_every=p.get_int("output_every",e.output_every);
    e.max_retries=p.get_int("earth_max_retries",e.max_retries);
    e.write_vtk=p.get_bool("write_vtk",e.write_vtk);
    e.write_csv=p.get_bool("earth_write_csv",e.write_csv);
    e.write_fields=p.get_bool("write_fields",e.write_fields);
    e.restart_every=p.get_int("restart_step",e.restart_every);
    e.init_fields=p.get_string("init_fields","");
    e.initialization=p.get_string("earth_initialization",e.initialization);
    e.bc_default=p.get_string("bc_default",e.bc_default);
    e.output_dir=p.get_string("output_dir",e.output_dir);
    e.riemann=p.get_string("earth_riemann",e.riemann);
    e.ct_scheme=p.get_string("earth_ct_scheme",e.ct_scheme);
    e.validate();
    return e;
}

void EarthParams::validate() const
{
    for (double x : {L,V,n,sw_n_cc,sw_p_nPa,inner_n_cc,inner_p_nPa,transition_width,rho_floor,p_floor})
        if (!std::isfinite(x)||x<=0) throw std::runtime_error("Earth units, densities, pressures, width and positivity bounds must be finite and positive");
    if (!std::isfinite(gamma)||gamma<=1||!std::isfinite(cfl)||cfl<=0||cfl>0.5)
        throw std::runtime_error("Earth requires gamma > 1 and 0 < CFL <= 0.5");
    if (!finite(sw_u_kms)||!finite(sw_B_nT)||!std::isfinite(dipole_eq_nT)||dipole_eq_nT<0||
        !std::isfinite(dipole_tilt_deg)||!std::isfinite(transition_r)||!std::isfinite(end_s)||end_s<0||
        max_steps<0||max_retries<0||max_retries>20||output_every<0||log_every<0||restart_every<0)
        throw std::runtime_error("invalid Earth field or run control parameters");
    if (!std::isfinite(sample_interval_s)||sample_interval_s<0||!std::isfinite(wall_limit_s)||wall_limit_s<0)
        throw std::runtime_error("Earth sample interval and wall limit must be finite and nonnegative");
    if (!std::isfinite(uct)||uct<0||uct>1) throw std::runtime_error("earth_uct must be in [0,1]");
    if (!std::isfinite(screen_radius)||!std::isfinite(screen_width)||screen_width<=0||screen_radius<=screen_width/2)
        throw std::runtime_error("Earth screening requires positive width and radius > width/2");
    if (initialization!="uniform"&&initialization!="magnetosphere"&&initialization!="static") throw std::runtime_error("earth_initialization: uniform | magnetosphere | static");
    if (!std::isfinite(initial_density_power)||initial_density_power<0||initial_density_power>12||
        !std::isfinite(initial_density_radius)||initial_density_radius<=0||
        !std::isfinite(initial_background_n_cc)||initial_background_n_cc<=0||
        !std::isfinite(thermal_slope_fraction)||thermal_slope_fraction<=0||thermal_slope_fraction>1)
        throw std::runtime_error("invalid Earth initial density profile or thermal slope fraction");
    if(inner_bc!="reflect"&&inner_bc!="field_outflow")throw std::runtime_error("earth_inner_bc: reflect | field_outflow");
    if (bc_default!="farfield"&&bc_default!="outflow"&&bc_default!="inflow") throw std::runtime_error("Earth bc_default: farfield | outflow | inflow");
    if(riemann!="llf"&&riemann!="hlld"&&riemann!="hybrid")throw std::runtime_error("earth_riemann: llf | hlld | hybrid");
    if(!std::isfinite(hlld_min_beta)||hlld_min_beta<=0)throw std::runtime_error("earth_hlld_min_beta must be positive");
    if(ct_scheme!="weighted"&&ct_scheme!="contact")throw std::runtime_error("earth_ct_scheme: weighted | contact");
}

Vec3 EarthParams::moment() const
{
    const double a=dipole_tilt_deg*3.14159265358979323846/180;
    return (-dipole_eq_nT*1e-9/field_ref())*Vec3(std::sin(a),0,std::cos(a));
}
Primitive EarthParams::solar_wind() const
{
    return {sw_n_cc*1e6/n,(1e3/V)*sw_u_kms,sw_p_nPa*1e-9/pressure_ref(),(1e-9/field_ref())*sw_B_nT};
}

EarthSolver::EarthSolver(MPI_Comm comm, const LocalMesh &lm, const EarthParams &prm)
    : comm_(comm),lm_(lm),p_(prm),geo_(compute_geometry(lm.mesh)),ex_(comm,lm)
{
    p_.validate();
    MPI_Comm_rank(comm_,&rank_);
    const auto &cx=lm_.mesh.cx;
    const auto report=check_geometry(lm_.mesh,geo_);
    int invalid=report.ok?0:1;
    for (auto m:cx.cell_material) if (m!=kFluid) invalid=1;
    if (p_.dipole_eq_nT>0)
        for (auto x:lm_.mesh.x) if (norm(x)<0.1) invalid=1;
    MPI_Allreduce(MPI_IN_PLACE,&invalid,1,MPI_INT,MPI_MAX,comm_);
    if (invalid) throw std::runtime_error("Earth requires positive geometry, fluid cells only, and an excised dipole origin");
    boundary_.assign(cx.n_faces(),Boundary::Interior);
    edge_bc_.assign(cx.n_edges(),0);
    for (Id f=0;f<cx.n_faces();++f)
    {
        if (cx.f2c.count(f)!=1||cx.face_tag[f]==0) continue; // not an MPI truncation
        const int tag=cx.face_tag[f];
        const auto &name=lm_.mesh.tag_names.at(tag);
        const double sign=cx.f2c.sgn[cx.f2c.begin(f)];
        const Vec3 nout=sign/geo_.face_area_mag[f]*geo_.face_area[f];
        if (name=="inner") boundary_[f]=Boundary::Inner;
        else if (p_.bc_default=="inflow"||(p_.bc_default=="farfield"&&dot(p_.sw_u_kms,nout)<0)) boundary_[f]=Boundary::Inflow;
        else boundary_[f]=Boundary::Outflow;
        const int mode=boundary_[f]==Boundary::Inner?2:boundary_[f]==Boundary::Inflow?1:0;
        for (auto k=cx.f2e.begin(f);k<cx.f2e.end(f);++k) edge_bc_[cx.f2e.idx[k]]=std::max(edge_bc_[cx.f2e.idx[k]],mode);
    }
    // The vector-potential taper must be identically zero on the complete
    // inflow surface. Otherwise fixed IMF EMF would freeze an inconsistent Bn.
    invalid=0;
    if (p_.solar_wind_boundary&&p_.dipole_eq_nT>0)
        for (Id e=0;e<cx.ent[1].n_owned;++e)
            if (edge_bc_[e]==1)
            {
                const Vec3 v=geo_.edge_vec[e],mid=geo_.edge_mid[e];
                const double t=std::clamp(-dot(mid,v)/dot(v,v),-0.5,0.5);
                if (norm(mid+t*v)<=p_.screen_radius+p_.screen_width/2) invalid=1;
            }
    MPI_Allreduce(MPI_IN_PLACE,&invalid,1,MPI_INT,MPI_MAX,comm_);
    if (invalid) throw std::runtime_error("dipole screening transition overlaps inflow boundary; enlarge domain or shrink screening radius");
    U_.resize(5*cx.n_cells()); w_.resize(cx.n_cells());
    phi_.resize(cx.n_faces());
    init_stencils_();
    init_background_();
}

void EarthSolver::init_stencils_()
{
    const auto &cx=lm_.mesh.cx;
    // An interior four-cell/four-face edge has the four sectors assumed by
    // contact CT. A hanging-node T edge does not. Physical boundary edges
    // have fewer neighbours because the exterior is excised, not because
    // of refinement; retain their original boundary/contact construction.
    nonconformal_edge_.assign(cx.n_edges(),false);
    for(Id e=0;e<cx.n_edges();++e)
    {
        bool physical_boundary=false;
        for(auto k=cx.e2f.begin(e);k<cx.e2f.end(e);++k)
            physical_boundary=physical_boundary||boundary_[cx.e2f.idx[k]]!=Boundary::Interior;
        nonconformal_edge_[e]=!physical_boundary&&
            (cx.e2f.count(e)!=4||geo_.ec_ptr[e+1]-geo_.ec_ptr[e]!=4);
    }
    // Fixed-mesh linear map from canonical face fluxes to cell vectors.
    // Signs cancel in n_out * Phi_out; retain the common reconstruction's
    // area weighting and singular-matrix threshold, including outer halos.
    magnetic_weights_.assign(cx.c2f.idx.size(),{});
    for(Id c=0;c<cx.n_cells();++c)
    {
        double m[9]={},inv[9];
        for(auto k=cx.c2f.begin(c);k<cx.c2f.end(c);++k)
        {
            const Id f=cx.c2f.idx[k];const double area=geo_.face_area_mag[f];
            const auto n=geo_.face_area[f]*(1/area);const double v[3]={n.x,n.y,n.z};
            for(int i=0;i<3;++i)for(int j=0;j<3;++j)m[3*i+j]+=area*v[i]*v[j];
        }
        if(inverse3(m,inv))for(auto k=cx.c2f.begin(c);k<cx.c2f.end(c);++k)
        {const Id f=cx.c2f.idx[k];magnetic_weights_[k]=multiply3(inv,geo_.face_area[f])*(1/geo_.face_area_mag[f]);}
    }
    gradient_weights_.assign(cx.c2f.idx.size(),{});
    gradients_data_.resize(24*cx.n_cells());
    first_order_age_.assign(cx.n_cells(),0);
    thermal_theta_.assign(cx.n_cells(),1);
    inner_region_.resize(cx.n_cells());
    for(Id c=0;c<cx.n_cells();++c)inner_region_[c]=norm(geo_.cell_center[c])<7;
    for(Id c=0;c<cx.ent[3].n_owned;++c)
    {
        double m[9]={},a[9];std::vector<Vec3> offsets;
        for(auto k=cx.c2f.begin(c);k<cx.c2f.end(c);++k)
        {
            const Id f=cx.c2f.idx[k];Vec3 d;
            if(cx.f2c.count(f)==2)
            {const auto j=cx.f2c.begin(f);const Id other=cx.f2c.idx[j]==c?cx.f2c.idx[j+1]:cx.f2c.idx[j];d=geo_.cell_center[other]-geo_.cell_center[c];}
            else
            {const Vec3 n=geo_.face_area[f]*(1/geo_.face_area_mag[f]);d=2*dot(geo_.face_center[f]-geo_.cell_center[c],n)*n;}
            offsets.push_back(d);const double v[3]={d.x,d.y,d.z};
            for(int i=0;i<3;++i)for(int j=0;j<3;++j)m[3*i+j]+=v[i]*v[j]/dot(d,d);
        }
        if(inverse3(m,a))for(auto k=cx.c2f.begin(c);k<cx.c2f.end(c);++k)
        {const auto d=offsets[k-cx.c2f.begin(c)];gradient_weights_[k]=multiply3(a,d)*(1/dot(d,d));}
    }
    electric_weights_.resize(cx.f2e.idx.size());electric_normal_.resize(cx.n_faces());
    if(!p_.ct_energy_flux)return;
    for(Id f=0;f<cx.n_faces();++f)
    {
        double m[9]={},a[9],perimeter=0;const Vec3 n=geo_.face_area[f]*(1/geo_.face_area_mag[f]);
        for(auto k=cx.f2e.begin(f);k<cx.f2e.end(f);++k)
        {const Id e=cx.f2e.idx[k];const auto t=geo_.edge_vec[e]*(1/geo_.edge_len[e]);const double v[3]={t.x,t.y,t.z};
            perimeter+=geo_.edge_len[e];for(int i=0;i<3;++i)for(int j=0;j<3;++j)m[3*i+j]+=geo_.edge_len[e]*v[i]*v[j];}
        const double v[3]={n.x,n.y,n.z};for(int i=0;i<3;++i)for(int j=0;j<3;++j)m[3*i+j]+=perimeter*v[i]*v[j];
        if(!inverse3(m,a))throw std::runtime_error("singular CT electric reconstruction");
        electric_normal_[f]=perimeter*multiply3(a,n);
        for(auto k=cx.f2e.begin(f);k<cx.f2e.end(f);++k)
        {const Id e=cx.f2e.idx[k];electric_weights_[k]=multiply3(a,geo_.edge_vec[e])*(1/geo_.edge_len[e]);}
    }
}

std::vector<Vec3> EarthSolver::reconstruct_(const std::vector<double>& flux) const
{
    const auto &cx=lm_.mesh.cx;std::vector<Vec3> b(cx.n_cells());
    for(Id c=0;c<cx.n_cells();++c)
        for(auto k=cx.c2f.begin(c);k<cx.c2f.end(c);++k)b[c]+=flux[cx.c2f.idx[k]]*magnetic_weights_[k];
    return b;
}

Primitive EarthSolver::ghost_(Id f,const Primitive& inside) const
{
    Primitive g=inside;
    if(boundary_[f]==Boundary::Inner)
        g.u=p_.inner_bc=="reflect"?-1.0*inside.u:2*inner_state_(f,inside).u-inside.u;
    if(boundary_[f]==Boundary::Inflow){g=p_.solar_wind();if(p_.solar_wind_boundary)g.b-=B0face_[f];}
    return g;
}

Primitive EarthSolver::inner_state_(Id f,const Primitive& inside) const
{
    Primitive w=inside;
    const auto &cx=lm_.mesh.cx;
    const Vec3 n=geo_.face_area[f]*(1/geo_.face_area_mag[f]);
    w.b+=(phi_[f]/geo_.face_area_mag[f]-dot(w.b,n))*n;
    const Vec3 B=w.b+B0face_[f];
    const Vec3 outward=cx.f2c.sgn[cx.f2c.begin(f)]*n;
    w.u=dot(B,B)>1e-30?dot(inside.u,B)/dot(B,B)*B:Vec3();
    if(dot(w.u,outward)<0)w.u={}; // no mass injection from the excised sphere
    return w; // u parallel B: E=0 is compatible with the anchored inner CT flux
}

void EarthSolver::gradients_()
{
    std::fill(gradients_data_.begin(),gradients_data_.end(),0);
    const auto &cx=lm_.mesh.cx;
    auto values=[](const Primitive& w){return std::array<double,8>{w.rho,w.u.x,w.u.y,w.u.z,w.p,w.b.x,w.b.y,w.b.z};};
    for(Id c=0;c<cx.ent[3].n_owned;++c)
    {
        const auto wc=values(w_[c]);auto lo=wc,hi=wc;Vec3 g[8];
        for(auto k=cx.c2f.begin(c);k<cx.c2f.end(c);++k)
        {
            const Id f=cx.c2f.idx[k];Primitive neighbour;
            if(cx.f2c.count(f)==2)
            {const auto j=cx.f2c.begin(f);neighbour=w_[cx.f2c.idx[j]==c?cx.f2c.idx[j+1]:cx.f2c.idx[j]];}
            else neighbour=ghost_(f,w_[c]);
            const auto wn=values(neighbour);
            for(int q=0;q<8;++q){g[q]+=(wn[q]-wc[q])*gradient_weights_[k];lo[q]=std::min(lo[q],wn[q]);hi[q]=std::max(hi[q],wn[q]);}
        }
        for(int q=0;q<8;++q)
        {
            double theta=1;
            for(auto k=cx.c2f.begin(c);k<cx.c2f.end(c);++k)
            {
                const double delta=dot(g[q],geo_.face_center[cx.c2f.idx[k]]-geo_.cell_center[c]);
                if(delta>1e-30)theta=std::min(theta,(hi[q]-wc[q])/delta);
                if(delta< -1e-30)theta=std::min(theta,(lo[q]-wc[q])/delta);
                if((q==0||q==4)&&std::abs(delta)>1e-30)theta=std::min(theta,.5*wc[q]/std::abs(delta));
            }
            g[q]*=std::clamp(theta,0.0,1.0);const auto i=24*c+3*q;
            gradients_data_[i]=g[q].x;gradients_data_[i+1]=g[q].y;gradients_data_[i+2]=g[q].z;
        }
        // In a cold magnetized cell, separately bounded primitives can still
        // introduce face kinetic/magnetic variations much larger than its
        // entire thermal energy. Limit those two reconstructions together;
        // density contacts and small-amplitude waves retain their slopes.
        double thermal_theta=1;
        for(auto k=cx.c2f.begin(c);k<cx.c2f.end(c);++k)
        {
            const auto dx=geo_.face_center[cx.c2f.idx[k]]-geo_.cell_center[c];
            const Vec3 dv{dot(g[1],dx),dot(g[2],dx),dot(g[3],dx)},db{dot(g[5],dx),dot(g[6],dx),dot(g[7],dx)};
            const double variation=w_[c].rho*(std::abs(dot(w_[c].u,dv))+.5*dot(dv,dv))+std::abs(dot(w_[c].b,db))+.5*dot(db,db);
            if(variation>0)thermal_theta=std::min(thermal_theta,p_.thermal_slope_fraction*w_[c].p/((p_.gamma-1)*variation));
        }
        thermal_theta_[c]=thermal_theta;
        for(int q:{1,2,3,5,6,7})for(int a=0;a<3;++a)gradients_data_[24*c+3*q+a]*=thermal_theta;
    }
    ex_.forward(Dim::Cell,gradients_data_.data(),24);
}

Primitive EarthSolver::face_state_(Id c,Id f) const
{
    Primitive w=w_[c];if(!p_.second_order||first_order_age_[c]>0)return w;
    const Vec3 d=geo_.face_center[f]-geo_.cell_center[c];double v[8]={w.rho,w.u.x,w.u.y,w.u.z,w.p,w.b.x,w.b.y,w.b.z};
    for(int q=0;q<8;++q){const auto i=24*c+3*q;v[q]+=gradients_data_[i]*d.x+gradients_data_[i+1]*d.y+gradients_data_[i+2]*d.z;}
    return {v[0],{v[1],v[2],v[3]},v[4],{v[5],v[6],v[7]}};
}

bool EarthSolver::downgrade_()
{
    if(!p_.second_order)return false;
    const auto &cx=lm_.mesh.cx;
    auto bad=[&](Id c){const auto &w=w_[c];return !std::isfinite(w.rho)||!std::isfinite(w.p)||!finite(w.u)||!finite(w.b)||w.rho<p_.rho_floor||w.p<p_.p_floor;};
    int changed=0;
    for(Id c=0;c<cx.ent[3].n_owned;++c)
    {
        bool near=bad(c);
        for(auto k=cx.c2f.begin(c);k<cx.c2f.end(c);++k)
            for(auto j=cx.f2e.begin(cx.c2f.idx[k]);j<cx.f2e.end(cx.c2f.idx[k]);++j)
                for(auto q=geo_.ec_ptr[cx.f2e.idx[j]];q<geo_.ec_ptr[cx.f2e.idx[j]+1];++q)near=near||bad(geo_.ec_cell[q]);
        if(near){if(first_order_age_[c]==0)changed=1;first_order_age_[c]=8;}
    }
    ex_.forward(Dim::Cell,first_order_age_.data());
    MPI_Allreduce(MPI_IN_PLACE,&changed,1,MPI_INT,MPI_MAX,comm_);return changed!=0;
}

void EarthSolver::curl_potential_(const std::function<Vec3(const Vec3&)> &potential, std::vector<double> &phi)
{
    const auto &cx=lm_.mesh.cx;
    // Four-point Gauss-Legendre integral on each STRAIGHT mesh edge.
    const double x[4]={-0.8611363115940526,-0.3399810435848563,0.3399810435848563,0.8611363115940526};
    const double w[4]={0.3478548451374538,0.6521451548625461,0.6521451548625461,0.3478548451374538};
    std::vector<double> a(cx.n_edges(),0);
    for (Id e=0;e<cx.ent[1].n_owned;++e)
        for (int q=0;q<4;++q) a[e]+=0.5*w[q]*dot(potential(geo_.edge_mid[e]+0.5*x[q]*geo_.edge_vec[e]),geo_.edge_vec[e]);
    ex_.forward(Dim::Edge,a.data());
    phi.assign(cx.n_faces(),0);
    for (Id f=0;f<cx.n_faces();++f)
        for (auto k=cx.f2e.begin(f);k<cx.f2e.end(f);++k) phi[f]+=cx.f2e.sgn[k]*a[cx.f2e.idx[k]];
    ex_.forward(Dim::Face,phi.data());
}
void EarthSolver::init_background_()
{
    const auto m=p_.moment();
    curl_potential_([&](const Vec3 &x){return dipole_potential(x,m);},phi0_);
    B0cell_=reconstruct_(phi0_);
    B0edge_.resize(lm_.mesh.cx.n_edges());
    for(Id e=0;e<lm_.mesh.cx.n_edges();++e)B0edge_[e]=dipole_field(geo_.edge_mid[e],m);
    std::vector<double> background(3*B0cell_.size());
    for (std::size_t c=0;c<B0cell_.size();++c)
    {background[3*c]=B0cell_[c].x;background[3*c+1]=B0cell_[c].y;background[3*c+2]=B0cell_[c].z;}
    ex_.forward(Dim::Cell,background.data(),3);
    for (std::size_t c=0;c<B0cell_.size();++c) B0cell_[c]={background[3*c],background[3*c+1],background[3*c+2]};
    B0face_.resize(lm_.mesh.cx.n_faces());
    for (Id f=0;f<lm_.mesh.cx.n_faces();++f)
    {
        const Vec3 n=geo_.face_area[f]*(1.0/geo_.face_area_mag[f]);
        const Vec3 b=dipole_field(geo_.face_center[f],m);
        B0face_[f]=b+(phi0_[f]/geo_.face_area_mag[f]-dot(b,n))*n;
    }
}
void EarthSolver::initialize()
{
    if(!p_.init_fields.empty()){load_checkpoint_();return;}
    const auto sw=p_.solar_wind();
    initialize_analytic([&](const Vec3 &x){
        Primitive w=sw;
        if (p_.initialization=="magnetosphere")
        {
            const double f=blend(norm(x),p_.transition_r,p_.transition_width);
            const double ni=p_.initial_background_n_cc+(p_.inner_n_cc-p_.initial_background_n_cc)*
                std::pow(std::min(1.0,p_.initial_density_radius/norm(x)),p_.initial_density_power);
            w.rho=(1-f)*ni*1e6/p_.n+f*sw.rho;
            w.p=(1-f)*p_.inner_p_nPa*1e-9/p_.pressure_ref()+f*sw.p;
            w.u=f*sw.u;
        }
        if(p_.initialization=="static")
        {w.rho=p_.inner_n_cc*1e6/p_.n;w.p=p_.inner_p_nPa*1e-9/p_.pressure_ref();w.u={};}
        return w;
    },[&](const Vec3 &x){
        Vec3 a=0.5*cross(sw.b,x);
        if (p_.solar_wind_boundary) a-=blend(norm(x),p_.screen_radius,p_.screen_width)*dipole_potential(x,p_.moment());
        return a;
    });
}
void EarthSolver::initialize_analytic(const std::function<Primitive(const Vec3&)> &fluid,
                                       const std::function<Vec3(const Vec3&)> &potential)
{
    curl_potential_(potential,phi_);
    b_=reconstruct_(phi_);
    for (Id c=0;c<lm_.mesh.cx.n_cells();++c)
    {
        auto w=fluid(geo_.cell_center[c]);
        w.b=b_[c];
        const auto q=conservative(w,p_.gamma);
        std::copy(q.begin(),q.end(),U_.begin()+5*c);
    }
    finish_initialize_();
}
void EarthSolver::finish_initialize_()
{
    prepared_=false;hybrid_hlld_area_=face_area_sum_=0;
    time_=last_dt_=mass0_=energy0_=mass_exchange_=energy_exchange_=0;
    energy_sync_=energy_sync_abs_=0;sample_time_=-1;sampled_.clear();failure_detail_.clear();
    inner_mass_exchange_=inner_energy_exchange_=0;
    inner_region_mass0_=inner_region_advective_mass_=inner_region_riemann_mass_=0;
    steps_=rejected_=0;probe_step_=-1; pvd_.clear(); initialized_=true;
    segment_start_step_=0;segment_start_time_=0;log_started_=false;
    first_order_updates_=0;std::fill(first_order_age_.begin(),first_order_age_.end(),0);
    if (!admissible_()) throw std::runtime_error("inadmissible Earth initial state");
    auto d=diagnostics(); mass0_=d.mass; energy0_=d.energy;inner_region_mass0_=d.inner_region_mass;
}
void EarthSolver::prepare()
{
    if(prepared_)return;
    ex_.forward(Dim::Cell,U_.data(),5);
    ex_.forward(Dim::Face,phi_.data());
    const auto &cx=lm_.mesh.cx;
    b_=reconstruct_(phi_);
    for (Id c=0;c<cx.n_cells();++c) w_[c]=primitive(&U_[5*c],b_[c],p_.gamma);
    // Ghost cell reconstructions may see an incomplete outer halo. Copy the
    // owner's derived state; an owned edge then sees complete cell states.
    std::vector<double> derived(8*cx.n_cells());
    for (Id c=0;c<cx.ent[3].n_owned;++c)
    {
        const auto &w=w_[c];
        const double a[8]={w.rho,w.u.x,w.u.y,w.u.z,w.p,w.b.x,w.b.y,w.b.z};
        std::copy(a,a+8,derived.begin()+8*c);
    }
    ex_.forward(Dim::Cell,derived.data(),8);
    for (Id c=cx.ent[3].n_owned;c<cx.n_cells();++c)
    {
        const double *v=&derived[8*c];
        w_[c]={v[0],{v[1],v[2],v[3]},v[4],{v[5],v[6],v[7]}};
        b_[c]=w_[c].b;
    }
    prepared_=true;
}
bool EarthSolver::admissible_()
{
    prepare();
    int bad=0;
    double lowest=std::numeric_limits<double>::max();
    for (Id c=0;c<lm_.mesh.cx.ent[3].n_owned;++c)
    {
        const auto &w=w_[c];
        if (!std::isfinite(w.rho)||!std::isfinite(w.p)||!finite(w.u)||!finite(w.b)||w.rho<p_.rho_floor||w.p<p_.p_floor)
        {
            bad=1;
            if (!std::isfinite(w.p)||w.p<lowest)
            {
                lowest=w.p;const Vec3 x=geo_.cell_center[c];
                std::ostringstream msg;msg<<" gid="<<lm_.mesh.cx.ent[3].gid[c]<<" xyz_Re=("<<x.x<<","<<x.y<<","<<x.z
                    <<") rho="<<w.rho<<" p="<<w.p;
                failure_detail_=msg.str();
            }
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm_);
    return bad==0;
}

void EarthSolver::rhs_(std::vector<double> &du, std::vector<double> &dphi, double &dt,
                       double &mass_rate, double &energy_rate, std::vector<Vec3> &db_fv,
                       std::array<double,4> &inner_rates)
{
    prepare();
    if(p_.second_order)gradients_();
    const auto &cx=lm_.mesh.cx;
    du.assign(U_.size(),0); dphi.assign(phi_.size(),0);
    db_fv.assign(cx.n_cells(),{});
    std::vector<Vec3> ef(cx.n_faces()),bf(cx.n_faces());
    std::vector<double> spectral(cx.n_cells(),0);
    mass_rate=energy_rate=0;
    inner_rates={0,0,0,0};hybrid_hlld_area_=face_area_sum_=0;
    const auto sw=p_.solar_wind();
    for (Id f=0;f<cx.n_faces();++f)
    {
        const double area=geo_.face_area_mag[f];
        const Vec3 n=(1.0/area)*geo_.face_area[f];
        Id l=-1,r=-1;
        for (auto k=cx.f2c.begin(f);k<cx.f2c.end(f);++k)
            (cx.f2c.sgn[k]>0?l:r)=cx.f2c.idx[k];
        Primitive wl=face_state_(l>=0?l:r,f), wr=face_state_(r>=0?r:l,f);
        if (l<0||r<0)
        {
            (l<0?wl:wr)=ghost_(f,l>=0?wl:wr);
        }
        if(boundary_[f]==Boundary::Inner&&p_.inner_bc=="field_outflow")
            wl=wr=inner_state_(f,l>=0?wl:wr);
        const bool force_llf=(l>=0&&first_order_age_[l]>0)||(r>=0&&first_order_age_[r]>0);
        bool used_hlld=false;
        const auto flux=p_.riemann=="hybrid"?hybrid_flux(wl,wr,B0face_[f],n,phi_[f]/area,p_.gamma,p_.hlld_min_beta,force_llf,&used_hlld):
            p_.riemann=="hlld"?hlld(wl,wr,B0face_[f],n,phi_[f]/area,p_.gamma):rusanov(wl,wr,B0face_[f],n,phi_[f]/area,p_.gamma);
        if(f<cx.ent[2].n_owned){face_area_sum_+=area;if(used_hlld)hybrid_hlld_area_+=area;}
        const double central_mass=.5*(wl.rho*dot(wl.u,n)+wr.rho*dot(wr.u,n));
        // The Riemann induction flux determines only tangential E. On a warped
        // polygon, its edges are not exactly perpendicular to the area normal;
        // discarding the normal component would spuriously evolve a uniform B.
        // Restore that unconstrained component from the central physical E.
        const Vec3 ec=-0.5*(cross(wl.u,wl.b+B0face_[f])+cross(wr.u,wr.b+B0face_[f]));
        ef[f]=-1.0*cross(n,flux.induction)+dot(ec,n)*n;
        bf[f]=0.5*(wl.b+wr.b);bf[f]+=(phi_[f]/area-dot(bf[f],n))*n;
        for (auto k=cx.f2c.begin(f);k<cx.f2c.end(f);++k)
        {
            const Id c=cx.f2c.idx[k];
            if (c>=cx.ent[3].n_owned) continue;
            const double s=cx.f2c.sgn[k]*area;
            for (int m=0;m<5;++m) du[5*c+m]-=s*flux.fluid[m]/geo_.cell_volume[c];
            db_fv[c]-=(s/geo_.cell_volume[c])*flux.induction;
            spectral[c]+=area*flux.speed;
            if(inner_region_[c])
            {inner_rates[2]-=s*central_mass;inner_rates[3]-=s*(flux.fluid[0]-central_mass);}
            if (boundary_[f]!=Boundary::Interior)
            {
                mass_rate-=s*flux.fluid[0]; energy_rate-=s*flux.fluid[4];
                if(boundary_[f]==Boundary::Inner){inner_rates[0]-=s*flux.fluid[0];inner_rates[1]-=s*flux.fluid[4];}
            }
        }
    }
    std::vector<double> edge(cx.n_edges(),0);
    for (Id e=0;e<cx.ent[1].n_owned;++e)
    {
        // Metric-weighted flux-CT. Dissipation comes from the fast-wave LLF
        // induction flux at faces; no diffusion of B0 is added.
        for (auto k=cx.e2f.begin(e);k<cx.e2f.end(e);++k)
            edge[e]+=geo_.ef_weight[k]*dot(ef[cx.e2f.idx[k]],geo_.edge_vec[e]);
        // The four-quadrant contact correction is not defined on a
        // hanging-node/T edge. Use metric transverse LLF completion there.
        const bool regular_contact=p_.ct_scheme=="contact"&&!nonconformal_edge_[e];
        const double transverse_uct=p_.ct_scheme=="contact"&&!regular_contact?.5:p_.uct;
        if(regular_contact)
        {
            // Gardiner-Stone E^0 correction: the planar 1-D edge EMF equals
            // the chosen face Riemann EMF, including its actual dissipation.
            double central=0;
            const Vec3 bg=B0edge_[e];
            for(auto k=geo_.ec_ptr[e];k<geo_.ec_ptr[e+1];++k)
            {const auto &w=w_[geo_.ec_cell[k]];central+=geo_.ec_weight[k]*dot(-1.0*cross(w.u,w.b+bg),geo_.edge_vec[e]);}
            edge[e]=2*edge[e]-central;
        }
        else if (transverse_uct>0)
        {
            const Vec3 th=geo_.edge_vec[e]*(1.0/geo_.edge_len[e]);
            Vec3 be;
            for (auto k=geo_.ec_ptr[e];k<geo_.ec_ptr[e+1];++k) be+=geo_.ec_weight[k]*w_[geo_.ec_cell[k]].b;
            double transverse=0;
            for (auto k=cx.e2f.begin(e);k<cx.e2f.end(e);++k)
            {
                const Id f=cx.e2f.idx[k];
                const Vec3 n=geo_.face_area[f]*(1.0/geo_.face_area_mag[f]);
                Vec3 m=geo_.face_center[f]-geo_.edge_mid[e];m-=dot(m,th)*th;
                const double length=norm(m);if(length<=0)continue;m*=1.0/length;
                double speed=0;
                for (auto q=geo_.ec_ptr[e];q<geo_.ec_ptr[e+1];++q)
                {
                    const Id c=geo_.ec_cell[q];
                    speed=std::max(speed,std::abs(dot(w_[c].u,m))+fast_speed(w_[c],B0cell_[c],m,p_.gamma));
                }
                // Arithmetic averaging halves LLF magnetic diffusion in a
                // planar 1-D problem. This adds the missing transverse half.
                // Subtracting the edge mean makes a constant vector cancel
                // exactly even on warped polygons of arbitrary valence.
                transverse+=geo_.ef_weight[k]*speed*dot(th,cross(m,n))*(phi_[f]/geo_.face_area_mag[f]-dot(be,n));
            }
            edge[e]+=2*transverse_uct*geo_.edge_len[e]*transverse;
        }
        if (edge_bc_[e]==1)
            edge[e]=dot(-1.0*cross(sw.u,sw.b+(p_.solar_wind_boundary?Vec3():B0edge_[e])),geo_.edge_vec[e]);
        if (edge_bc_[e]==2) edge[e]=0; // normal flux through inner surface stays fixed
    }
    ex_.forward(Dim::Edge,edge.data());
    if(p_.ct_energy_flux)
        for(Id f=0;f<cx.n_faces();++f)
        {
            // Fit the SAME edge line integrals used by CT. The normal E is
            // immaterial to the face Poynting flux and regularizes a planar fit.
            const double area=geo_.face_area_mag[f];const Vec3 n=geo_.face_area[f]*(1/area);
            Vec3 ect=dot(n,ef[f])*electric_normal_[f];
            for(auto k=cx.f2e.begin(f);k<cx.f2e.end(f);++k)
                ect+=edge[cx.f2e.idx[k]]*electric_weights_[k];
            const double correction=dot(cross(ect-ef[f],bf[f]),n);
            for(auto k=cx.f2c.begin(f);k<cx.f2c.end(f);++k)
            {
                const Id c=cx.f2c.idx[k];if(c>=cx.ent[3].n_owned)continue;
                const double s=cx.f2c.sgn[k]*area;
                du[5*c+4]-=s*correction/geo_.cell_volume[c];
                if(boundary_[f]!=Boundary::Interior)energy_rate-=s*correction;
                if(boundary_[f]==Boundary::Inner)inner_rates[1]-=s*correction;
            }
        }
    for (Id f=0;f<cx.n_faces();++f)
        for (auto k=cx.f2e.begin(f);k<cx.f2e.end(f);++k) dphi[f]-=cx.f2e.sgn[k]*edge[cx.f2e.idx[k]];
    if(p_.probe_gid>=0&&steps_%25==0&&probe_step_!=steps_){probe_(du,dphi,db_fv);probe_step_=steps_;}
    dt=std::numeric_limits<double>::max();
    for (Id c=0;c<cx.ent[3].n_owned;++c)
        if (spectral[c]>0) dt=std::min(dt,p_.cfl*geo_.cell_volume[c]/spectral[c]);
    ex_.allreduce(&dt,1,MPI_MIN);
}

void EarthSolver::probe_(const std::vector<double>& du,const std::vector<double>& dphi,const std::vector<Vec3>& db_fv)
{
    const auto &cx=lm_.mesh.cx;
    const auto dbct=reconstruct_(dphi);
    collective_io_([&]{for(Id c=0;c<cx.ent[3].n_owned;++c)if(cx.ent[3].gid[c]==p_.probe_gid){
        const auto &w=w_[c];const double kin=dot(w.u,Vec3(du[5*c+1],du[5*c+2],du[5*c+3]))-0.5*dot(w.u,w.u)*du[5*c];
        const double magct=dot(w.b,dbct[c]),magfv=dot(w.b,db_fv[c]);
        std::ofstream f(p_.output_dir+"/pressure_probe.csv",steps_==0?std::ios::trunc:std::ios::app);
        if(!f)throw std::runtime_error("cannot write pressure probe");
        if(steps_==0)f<<"step,time_s,gid,rho_nd,p_nd,E1_rate,kinetic_rate,b_CT_rate,b_FV_rate,pressure_rate_CT,pressure_rate_FV\n";
        f<<std::setprecision(17)<<steps_<<','<<time_*p_.time_ref()<<','<<p_.probe_gid<<','<<w.rho<<','<<w.p<<','
            <<du[5*c+4]<<','<<kin<<','<<magct<<','<<magfv<<','<<(p_.gamma-1)*(du[5*c+4]-kin-magct)<<','<<(p_.gamma-1)*(du[5*c+4]-kin-magfv)<<'\n';
    }});
}

void EarthSolver::sync_energy_(const std::vector<Vec3> &b_fv, double &change, double &absolute_change)
{
    change=absolute_change=0;
    if (!p_.ct_energy_sync) return;
    // E1 contains b^2/2, NOT B_total^2/2. Preserve the FV gas/kinetic energy
    // when replacing its cell magnetic predictor with the CT reconstruction.
    // This is a non-conservative operation, explicitly included in the ledger.
    prepare();
    for (Id c=0;c<lm_.mesh.cx.ent[3].n_owned;++c)
    {
        const double delta=0.5*(dot(b_[c],b_[c])-dot(b_fv[c],b_fv[c]));
        U_[5*c+4]+=delta;
        change+=delta*geo_.cell_volume[c];
        absolute_change+=std::abs(delta)*geo_.cell_volume[c];
    }
    prepared_=false;
}
double EarthSolver::step(double dt_max)
{
    if (!initialized_) initialize();
    if (!std::isfinite(dt_max)||dt_max<=0) throw std::runtime_error("Earth step bound must be finite and positive");
    const auto &cx=lm_.mesh.cx;
    const auto u0=U_, f0=phi_;
    if(p_.second_order){for(Id c=0;c<cx.ent[3].n_owned;++c)first_order_age_[c]=std::max(0.0,first_order_age_[c]-1);ex_.forward(Dim::Cell,first_order_age_.data());}
    std::vector<double> k1,l1,k2,l2;
    std::vector<Vec3> db1,db2,predictor;
    double bound,m1,e1,m2,e2;
    std::array<double,4> inner1,inner2;
    rhs_(k1,l1,bound,m1,e1,db1,inner1);
    const auto b0=b_;
    // Leave room for a small increase in wave speeds in the second RK stage.
    // Taking exactly bound otherwise causes a pointless half-step retry whenever
    // the stage-2 CFL bound decreases even by round-off.
    double dt=std::min(dt_max,0.9*bound);
    for (int attempt=0;attempt<=p_.max_retries;++attempt)
    {
        if (!std::isfinite(dt)||dt<=0||time_+dt==time_)
        {
            U_=u0;phi_=f0;prepared_=false;prepare();
            throw std::runtime_error("Earth timestep underflow or non-finite CFL bound");
        }
        U_=u0; phi_=f0;
        for (Id c=0;c<cx.ent[3].n_owned;++c)
            for (int m=0;m<5;++m) U_[5*c+m]+=dt*k1[5*c+m];
        for (Id f=0;f<cx.ent[2].n_owned;++f) phi_[f]+=dt*l1[f];
        prepared_=false;
        predictor=b0;
        for (Id c=0;c<cx.ent[3].n_owned;++c) predictor[c]+=dt*db1[c];
        double corr1=0,abs1=0,corr2=0,abs2=0;
        sync_energy_(predictor,corr1,abs1);
        bool ok=admissible_();
        if (ok)
        {
            double bound2;
            rhs_(k2,l2,bound2,m2,e2,db2,inner2);
            ok=dt<=bound2*(1+1e-12);
            if (ok)
            {
                // Shu-Osher form: a second Euler step, then convex average.
                // Both optional energy corrections receive weight 1/2.
                predictor=b_;
                for (Id c=0;c<cx.ent[3].n_owned;++c)
                {
                    for (int m=0;m<5;++m) U_[5*c+m]+=dt*k2[5*c+m];
                    predictor[c]+=dt*db2[c];
                }
                for (Id f=0;f<cx.ent[2].n_owned;++f) phi_[f]+=dt*l2[f];
                prepared_=false;
                sync_energy_(predictor,corr2,abs2);
                for (Id c=0;c<cx.ent[3].n_owned;++c)
                    for (int m=0;m<5;++m) U_[5*c+m]=0.5*(u0[5*c+m]+U_[5*c+m]);
                for (Id f=0;f<cx.ent[2].n_owned;++f) phi_[f]=0.5*(f0[f]+phi_[f]);
                prepared_=false;
                ok=admissible_();
            }
        }
        if (ok)
        {
            time_+=dt; last_dt_=dt; ++steps_;
            mass_exchange_+=0.5*dt*(m1+m2); energy_exchange_+=0.5*dt*(e1+e2);
            inner_mass_exchange_+=0.5*dt*(inner1[0]+inner2[0]);inner_energy_exchange_+=0.5*dt*(inner1[1]+inner2[1]);
            inner_region_advective_mass_+=.5*dt*(inner1[2]+inner2[2]);inner_region_riemann_mass_+=.5*dt*(inner1[3]+inner2[3]);
            energy_sync_+=0.5*(corr1+corr2);energy_sync_abs_+=0.5*(abs1+abs2);
            for(Id c=0;c<cx.ent[3].n_owned;++c)if(first_order_age_[c]>0)++first_order_updates_;
            return dt;
        }
        ++rejected_;
        const bool downgraded=downgrade_();
        if(downgraded)
        {
            // Recompute ALL shared face fluxes and CT EMFs after the local
            // order change. Cell energy is never clipped; conservation and
            // the discrete curl are preserved across the fallback interface.
            U_=u0;phi_=f0;prepared_=false;rhs_(k1,l1,bound,m1,e1,db1,inner1);dt=std::min(dt,0.9*bound);
        }
        else dt*=0.5;
    }
    U_=u0; phi_=f0;prepared_=false; prepare();
    throw std::runtime_error("Earth SSPRK2 rejected all retries at t="+std::to_string(time_*p_.time_ref())+
        " s; no floors applied; last trial:"+failure_detail_);
}

EarthSolver::Diagnostics EarthSolver::diagnostics()
{
    prepare();
    const auto &cx=lm_.mesh.cx;
    double mn[2]={1e300,1e300},mx[3]={0,0,0},sum[15]={0,0,mass_exchange_,energy_exchange_,energy_sync_,energy_sync_abs_,double(first_order_updates_),double(cx.ent[3].n_owned),inner_mass_exchange_,inner_energy_exchange_,0,inner_region_advective_mass_,inner_region_riemann_mass_,hybrid_hlld_area_,face_area_sum_};
    for (Id c=0;c<cx.ent[3].n_owned;++c)
    {
        mn[0]=std::min(mn[0],w_[c].rho); mn[1]=std::min(mn[1],w_[c].p);
        mx[2]=std::max(mx[2],norm(w_[c].u));
        sum[0]+=U_[5*c]*geo_.cell_volume[c]; sum[1]+=U_[5*c+4]*geo_.cell_volume[c];
        if(inner_region_[c])sum[10]+=U_[5*c]*geo_.cell_volume[c];
        double div=0,den=0;
        for (auto k=cx.c2f.begin(c);k<cx.c2f.end(c);++k)
        {
            const Id f=cx.c2f.idx[k];
            div+=cx.c2f.sgn[k]*(phi_[f]+phi0_[f]);
            den+=std::abs(phi_[f])+std::abs(phi0_[f]);
        }
        mx[0]=std::max(mx[0],std::abs(div)/std::max(den,1e-300));
        mx[1]=std::max(mx[1],std::abs(div)/geo_.cell_volume[c]);
    }
    ex_.allreduce(mn,2,MPI_MIN); ex_.allreduce(mx,3,MPI_MAX); ex_.allreduce(sum,15,MPI_SUM);
    Diagnostics d;
    d.time_s=time_*p_.time_ref(); d.dt_s=last_dt_*p_.time_ref(); d.step=steps_; d.rejected=rejected_;
    d.rho_min=mn[0]; d.p_min=mn[1]; d.div_b=mx[0]; d.div_b_abs=mx[1]; d.max_speed=mx[2];
    d.mass=sum[0]; d.energy=sum[1];
    d.mass_balance_error=(sum[0]-mass0_-sum[2])/std::max(std::abs(mass0_),1.0);
    d.energy_balance_error=(sum[1]-energy0_-sum[3])/std::max(std::abs(energy0_),1.0);
    d.energy_sync=sum[4];d.energy_sync_abs=sum[5];
    d.energy_budget_error=(sum[1]-energy0_-sum[3]-sum[4])/std::max(std::abs(energy0_),1.0);
    d.first_order_update_fraction=steps_>segment_start_step_?sum[6]/((steps_-segment_start_step_)*sum[7]):0;
    d.inner_mass_exchange=sum[8];d.inner_energy_exchange=sum[9];
    d.inner_region_mass=sum[10];d.inner_region_advective_mass=sum[11];d.inner_region_riemann_mass=sum[12];
    d.inner_region_balance=(sum[10]-inner_region_mass0_-sum[11]-sum[12])/std::max(1.,inner_region_mass0_);
    d.hybrid_hlld_area_fraction=sum[13]/std::max(sum[14],1e-300);
    return d;
}
void EarthSolver::log_(const Diagnostics &d)
{
    collective_io_([&] {
    if (rank_!=0) return;
    std::printf("[Earth] step=%ld t=%.6g s dt=%.3g s divB=%.3e min(rho,p)=(%.3e,%.3e) balance(m,E1)=(%.2e,%.2e) rejected=%ld\n",
        d.step,d.time_s,d.dt_s,d.div_b,d.rho_min,d.p_min,d.mass_balance_error,d.energy_balance_error,d.rejected);
    std::fflush(stdout);
    std::ofstream f(p_.output_dir+"/diagnostics.csv",!log_started_?std::ios::trunc:std::ios::app);
    if (!f) throw std::runtime_error("cannot write Earth diagnostics");
    if (!log_started_) f<<"step,time_s,dt_s,divB_relative,divB_abs_nd,rho_min_nd,p_min_nd,mass_nd,E1_nd,mass_balance_error,E1_balance_error,rejected,E1_sync_nd,E1_sync_abs_nd,E1_budget_error,first_order_update_fraction,inner_mass_exchange_nd,inner_E1_exchange_nd,inner_region_mass_nd,inner_region_advective_mass_nd,inner_region_riemann_mass_nd,inner_region_balance,hybrid_hlld_area_fraction\n";
    f<<std::setprecision(17)<<d.step<<','<<d.time_s<<','<<d.dt_s<<','<<d.div_b<<','<<d.div_b_abs<<','<<d.rho_min<<','<<d.p_min<<','
     <<d.mass<<','<<d.energy<<','<<d.mass_balance_error<<','<<d.energy_balance_error<<','<<d.rejected<<','<<d.energy_sync<<','<<d.energy_sync_abs<<','<<d.energy_budget_error<<','<<d.first_order_update_fraction<<','<<d.inner_mass_exchange<<','<<d.inner_energy_exchange<<','
     <<d.inner_region_mass<<','<<d.inner_region_advective_mass<<','<<d.inner_region_riemann_mass<<','<<d.inner_region_balance<<','<<d.hybrid_hlld_area_fraction<<'\n';
    f.flush();
    if (!f) throw std::runtime_error("cannot complete Earth diagnostics write");
    });
    log_started_=true;
}
void EarthSolver::collective_io_(const std::function<void()> &action)
{
    int bad=0;
    std::string error;
    try {action();} catch (const std::exception &e) {bad=1;error=e.what();}
    MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm_);
    if (bad) throw std::runtime_error(error.empty()?"Earth I/O failed on another MPI rank":error);
}
std::vector<double> EarthSolver::current_()
{
    std::vector<double> b(3*b_.size()),j(b.size());
    for (std::size_t c=0;c<b_.size();++c) {b[3*c]=b_[c].x;b[3*c+1]=b_[c].y;b[3*c+2]=b_[c].z;}
    mhd::CellCurrent current(lm_,geo_);
    current.apply(ex_,b.data(),j.data()); // curl B0 = 0 analytically
    for (auto &v:j) v*=p_.field_ref()*1e9/(1.25663706212e-6*p_.L); // nA/m^2
    return j;
}
void EarthSolver::sample_()
{
    prepare();
    if(p_.second_order)gradients_();
    const auto &cx=lm_.mesh.cx;
    const double t=time_*p_.time_ref();
    if (sample_time_>=0&&std::abs(t-sample_time_)<1e-9) return;
    // Volume-weighted L1 changes at fixed PHYSICAL intervals; not per-step
    // residuals, which spuriously shrink when the timestep collapses.
    double sums[16]={};
    if (!sampled_.empty())
        for (Id c=0;c<cx.ent[3].n_owned;++c)
        {
            const auto &w=w_[c],&old=sampled_[c];
            const double diff[4]={std::abs(w.rho-old.rho),std::abs(w.p-old.p),norm(w.u-old.u),norm(w.b-old.b)};
            const double scale[4]={std::max(old.rho,p_.rho_floor),std::max(old.p,p_.p_floor),std::max(norm(old.u),1e-3),std::max(norm(old.b),1e-4)};
            const Vec3 x=geo_.cell_center[c];
            const bool dayside=x.x>0&&norm(x)>5&&norm(x)<18;
            for (int region=0;region<2;++region)
                if (region==0||dayside)
                    for (int q=0;q<4;++q)
                    {sums[8*region+q]+=geo_.cell_volume[c]*diff[q];sums[8*region+4+q]+=geo_.cell_volume[c]*scale[q];}
        }
    ex_.allreduce(sums,16,MPI_SUM);
    // Physical-time regional inventories and ACTUAL thermal slope attenuation.
    // Regions overlap intentionally; they are diagnostics, not extra sources.
    double inventory[36]={},changes[32]={};
    for(Id c=0;c<cx.ent[3].n_owned;++c)
    {
        const auto &w=w_[c];const auto x=geo_.cell_center[c];const double r=norm(x),V=geo_.cell_volume[c];
        const bool use[4]={true,r<7,x.x>0&&r>5&&r<18,x.x< -10};
        for(int region=0;region<4;++region)if(use[region])
        {
            double *a=inventory+9*region;
            a[0]+=V;a[1]+=V*w.rho;a[2]+=V*w.p/(p_.gamma-1);a[3]+=V*U_[5*c+4];
            a[4]+=V*w.rho*std::log(w.p/std::pow(w.rho,p_.gamma));
            a[5]+=V*thermal_theta_[c];a[6]+=V*(thermal_theta_[c]<.5);
            a[7]+=.5*V*w.rho*dot(w.u,w.u);a[8]+=.5*V*dot(w.b,w.b);
            if(!sampled_.empty())
            {
                const auto &o=sampled_[c];const double delta[4]={std::abs(w.rho-o.rho),std::abs(w.p-o.p),norm(w.u-o.u),norm(w.b-o.b)};
                const double scale[4]={std::max(o.rho,p_.rho_floor),std::max(o.p,p_.p_floor),std::max(norm(o.u),1e-3),std::max(norm(o.b),1e-4)};
                for(int q=0;q<4;++q){changes[8*region+q]+=V*delta[q];changes[8*region+4+q]+=V*scale[q];}
            }
        }
    }
    ex_.allreduce(inventory,36,MPI_SUM);ex_.allreduce(changes,32,MPI_SUM);
    const auto j=current_();
    collective_io_([&] {
        if (rank_==0)
        {
            std::ofstream f(p_.output_dir+"/steady_history.csv",sample_time_<0?std::ios::trunc:std::ios::app);
            if (!f) throw std::runtime_error("cannot write steady history");
            if (sample_time_<0) f<<"time_s,interval_s,global_rho,global_p,global_u,global_b,dayside_rho,dayside_p,dayside_u,dayside_b\n";
            f<<std::setprecision(17)<<t<<','<<(sample_time_<0?0:t-sample_time_);
            for (int region=0;region<2;++region)
                for (int q=0;q<4;++q)
                {f<<',';if (sample_time_>=0) f<<sums[8*region+q]/std::max(sums[8*region+4+q],1e-300);}
            f<<'\n';f.flush();if(!f)throw std::runtime_error("steady history write failed");
            std::ofstream regions(p_.output_dir+"/region_history.csv",sample_time_<0?std::ios::trunc:std::ios::app);
            if(!regions)throw std::runtime_error("cannot write regional history");
            if(sample_time_<0)regions<<"time_s,region,volume_Re3,mass_nd,thermal_nd,E1_nd,entropy_proxy_nd,thermal_theta_mean,theta_below_half_volume_fraction,kinetic_nd,perturbation_magnetic_nd,rho_change,p_change,u_change,b_change\n";
            const char *names[4]={"global","inner_r_lt_7","dayside","tail_x_lt_minus10"};
            for(int reg=0;reg<4;++reg)
            {
                const double *a=inventory+9*reg;regions<<std::setprecision(17)<<t<<','<<names[reg];
                for(int q=0;q<9;++q)regions<<','<<((q==5||q==6)?a[q]/std::max(a[0],1e-300):a[q]);
                for(int q=0;q<4;++q){regions<<',';if(sample_time_>=0)regions<<changes[8*reg+q]/std::max(changes[8*reg+4+q],1e-300);}
                regions<<'\n';
            }
            regions.flush();if(!regions)throw std::runtime_error("regional history write failed");
        }
        char name[80];std::snprintf(name,sizeof name,"/axis_r%05d.csv",rank_);
        std::ofstream f(p_.output_dir+name,sample_time_<0?std::ios::trunc:std::ios::app);
        if (!f) throw std::runtime_error("cannot write axis history");
        if (sample_time_<0) f<<"time_s,gid,x_Re,x_lo_Re,x_hi_Re,n_cm3,p_nPa,ux_km_s,Bx_nT,By_nT,Bz_nT,J_nA_m2,Mfast_x,beta_star,thermal_theta\n";
        f<<std::setprecision(17);
        std::vector<Id> nodes;
        for (Id c=0;c<cx.ent[3].n_owned;++c)
        {
            const Vec3 x=geo_.cell_center[c];
            if (x.x<=0||std::abs(x.y)>1e-8||std::abs(x.z)>1e-8) continue;
            const auto &w=w_[c];const Vec3 B=B0cell_[c]+w.b, bn=B*(p_.field_ref()*1e9);
            cx.cell_nodes(c,nodes);double lo=1e300,hi=-1e300;
            for (auto v:nodes) {lo=std::min(lo,lm_.mesh.x[v].x);hi=std::max(hi,lm_.mesh.x[v].x);}
            const double mag=dot(B,B),J=norm(Vec3(j[3*c],j[3*c+1],j[3*c+2]));
            f<<t<<','<<cx.ent[3].gid[c]<<','<<x.x<<','<<lo<<','<<hi<<','<<w.rho*p_.n/1e6<<','<<w.p*p_.pressure_ref()*1e9<<','
                <<w.u.x*p_.V/1e3<<','<<bn.x<<','<<bn.y<<','<<bn.z<<','<<J<<','
                <<std::abs(w.u.x)/fast_speed(w,B0cell_[c],{1,0,0},p_.gamma)<<','
                <<2*(w.p+w.rho*dot(w.u,w.u))/std::max(mag,1e-300)<<','<<thermal_theta_[c]<<'\n';
        }
        f.flush();if(!f)throw std::runtime_error("axis history write failed");
    });
    sampled_=w_;sample_time_=t;
}
void EarthSolver::run()
{
    if (!initialized_) initialize();
    collective_io_([&]{std::filesystem::create_directories(p_.output_dir);});
    if (rank_==0)
        std::printf("EarthUns: single-fluid ideal MHD / SSPRK2, fixed conducting inner boundary\n"
                    "units: L=%.8g m, V=%.8g m/s, B=%.8g nT, p=%.8g nPa, time=%.8g s; ranks=%d\n",
                    p_.L,p_.V,p_.field_ref()*1e9,p_.pressure_ref()*1e9,p_.time_ref(),lm_.nranks);
    if(rank_==0)std::printf("Riemann=%s; reconstruction order=%d; CT=%s; conservative CT energy flux=%d\n",p_.riemann.c_str(),p_.second_order?2:1,p_.ct_scheme.c_str(),int(p_.ct_energy_flux));
    if(rank_==0&&p_.ct_scheme=="contact")std::printf("CT topology policy: four-sector contact; interior non-four-sector edges use transverse LLF (0.5); physical boundaries retain contact\n");
    if (rank_==0) std::printf("CT energy synchronization: %s; transverse CT coefficient %.3g; total-IMF inflow %s; sample interval %.4g s; wall limit %.4g s\n",
        p_.ct_energy_sync?"ON (non-conservative, budgeted)":"OFF",p_.uct,p_.solar_wind_boundary?"ON":"OFF",p_.sample_interval_s,p_.wall_limit_s);
    log_(diagnostics());
    if (p_.write_vtk) write_vtk();
    if (p_.sample_interval_s>0) sample_();
    const double end=p_.end_s/p_.time_ref();
    const double wall0=MPI_Wtime();
    double next_sample=p_.sample_interval_s>0?(std::floor((time_*p_.time_ref()+1e-9)/p_.sample_interval_s)+1)*p_.sample_interval_s:0;
    const long run_start_step=steps_;
    std::string stop="",failure;
    try
    {
        while (time_<end*(1-1e-12)&&steps_-run_start_step<p_.max_steps)
        {
            double bound=end-time_;
            if (p_.sample_interval_s>0) bound=std::min(bound,next_sample/p_.time_ref()-time_);
            step(bound);
            if (p_.log_every>0&&steps_%p_.log_every==0) log_(diagnostics());
            if (p_.write_vtk&&p_.output_every>0&&steps_%p_.output_every==0) write_vtk();
            if (p_.sample_interval_s>0&&time_*p_.time_ref()>=next_sample-1e-9)
            {sample_();next_sample+=p_.sample_interval_s;}
            if(p_.write_fields&&p_.restart_every>0&&steps_%p_.restart_every==0)
                write_checkpoint(p_.output_dir+"/fields_final.unsb");
            if (p_.wall_limit_s>0&&steps_%50==0)
            {
                double elapsed=MPI_Wtime()-wall0;ex_.allreduce(&elapsed,1,MPI_MAX);
                if (elapsed>=p_.wall_limit_s) {stop="wall_limit";break;}
            }
        }
    }
    catch (const std::exception &e) {stop="numerical_failure";failure=e.what();}
    if (stop.empty()) stop=time_>=end*(1-1e-12)?"end_time":"step_limit";
    if (p_.sample_interval_s>0) sample_();
    if (steps_>0&&(p_.log_every==0||steps_%p_.log_every!=0)) log_(diagnostics());
    if (p_.write_vtk) write_vtk();
    if (p_.write_csv) write_cells_csv();
    if(p_.write_fields)write_checkpoint(p_.output_dir+"/fields_final.unsb");
    collective_io_([&]{if(rank_==0){
        std::ofstream f(p_.output_dir+"/run_status.txt");
        f<<std::setprecision(17)<<"stop="<<stop<<"\ntime_s="<<time_*p_.time_ref()<<"\nsteps="<<steps_
            <<"\nwall_seconds="<<MPI_Wtime()-wall0<<"\nct_energy_sync="<<int(p_.ct_energy_sync)
            <<"\nuct="<<p_.uct<<"\nsolar_wind_boundary="<<int(p_.solar_wind_boundary)<<"\nerror="<<failure<<'\n';
        f<<"riemann="<<p_.riemann<<"\nsecond_order="<<int(p_.second_order)<<"\nct_scheme="<<p_.ct_scheme<<"\nct_energy_flux="<<int(p_.ct_energy_flux)<<'\n';
        f<<"inner_bc="<<p_.inner_bc<<"\ninitialization="<<p_.initialization<<"\ninitial_density_power="<<p_.initial_density_power<<"\nthermal_slope_fraction="<<p_.thermal_slope_fraction<<'\n';
        f<<"hlld_min_beta="<<p_.hlld_min_beta<<'\n';
        f<<"ct_nonconformal_policy="<<(p_.ct_scheme=="contact"?"interior_transverse_llf_0.5":"configured_weighted")<<'\n';
        f<<"restart_source="<<p_.init_fields<<"\nsegment_start_time_s="<<segment_start_time_*p_.time_ref()
         <<"\nsegment_steps="<<steps_-segment_start_step_<<"\nbudget_scope=current_segment\n";
        f.flush();if(!f)throw std::runtime_error("status write failed");
        std::printf("EarthUns finished: %ld steps, %.8g s; stop=%s (steady state requires history analysis)\n",steps_,time_*p_.time_ref(),stop.c_str());
    }});
    if (!failure.empty()) throw std::runtime_error(failure);
}

void EarthSolver::write_vtk()
{
    prepare();
    const auto &cx=lm_.mesh.cx;
    std::vector<io::VtkField> fields={{"n_cm3",1,{}},{"p_nPa",1,{}},{"u_km_s",3,{}},{"B_nT",3,{}},{"b_nT",3,{}},{"plasma_beta",1,{}}};
    for (Id c=0;c<cx.ent[3].n_owned;++c)
    {
        const auto &w=w_[c]; const Vec3 B=B0cell_[c]+w.b;
        fields[0].values.push_back(w.rho*p_.n/1e6); fields[1].values.push_back(w.p*p_.pressure_ref()*1e9);
        for (auto [i,v]:{std::pair<int,Vec3>{2,w.u*(p_.V/1e3)},{3,B*(p_.field_ref()*1e9)},{4,w.b*(p_.field_ref()*1e9)}})
            fields[i].values.insert(fields[i].values.end(),{v.x,v.y,v.z});
        fields[5].values.push_back(2*w.p/std::max(dot(B,B),1e-300));
    }
    char base[64],piece[96];
    std::snprintf(base,sizeof base,"earth_%07ld",steps_);
    std::snprintf(piece,sizeof piece,"%s_r%05d.vtu",base,rank_);
    collective_io_([&]{io::write_vtu(p_.output_dir+"/"+piece,lm_.mesh,cx.ent[3].n_owned,fields);});
    collective_io_([&] {
    if (rank_==0)
    {
        std::vector<std::string> pieces;
        for (int r=0;r<lm_.nranks;++r) {std::snprintf(piece,sizeof piece,"%s_r%05d.vtu",base,r);pieces.push_back(piece);}
        io::write_pvtu(p_.output_dir+"/"+base+".pvtu",pieces,fields);
        if (pvd_.empty()||pvd_.back().first!=time_*p_.time_ref()) pvd_.emplace_back(time_*p_.time_ref(),std::string(base)+".pvtu");
        io::write_pvd(p_.output_dir+"/solution.pvd",pvd_);
    }
    });
}
void EarthSolver::write_cells_csv()
{
    prepare();
    if(p_.second_order)gradients_();
    collective_io_([&] {
    char name[80]; std::snprintf(name,sizeof name,"/cells_final_r%05d.csv",rank_);
    std::ofstream f(p_.output_dir+name);
    if (!f) throw std::runtime_error("cannot write Earth cell data");
    f<<"gid,x_Re,y_Re,z_Re,volume_Re3,n_cm3,p_nPa,ux_km_s,uy_km_s,uz_km_s,Bx_nT,By_nT,Bz_nT,plasma_beta,bx_nT,by_nT,bz_nT,thermal_theta\n"<<std::setprecision(17);
    const auto &cx=lm_.mesh.cx;
    for (Id c=0;c<cx.ent[3].n_owned;++c)
    {
        const auto &w=w_[c]; const Vec3 x=geo_.cell_center[c],B=B0cell_[c]+w.b;
        const Vec3 v=w.u*(p_.V/1e3), bn=B*(p_.field_ref()*1e9);
        f<<cx.ent[3].gid[c]<<','<<x.x<<','<<x.y<<','<<x.z<<','<<geo_.cell_volume[c]<<','<<w.rho*p_.n/1e6<<','<<w.p*p_.pressure_ref()*1e9<<','
         <<v.x<<','<<v.y<<','<<v.z<<','<<bn.x<<','<<bn.y<<','<<bn.z<<','<<2*w.p/std::max(dot(B,B),1e-300)<<','
         <<w.b.x*p_.field_ref()*1e9<<','<<w.b.y*p_.field_ref()*1e9<<','<<w.b.z*p_.field_ref()*1e9<<','<<thermal_theta_[c]<<'\n';
    }
    f.flush();
    if (!f) throw std::runtime_error("cannot complete Earth cell data write");
    });
}
} // namespace earth
