#include "driver/EarthSolver.h"
#include "io/Checkpoint.h"
#include "io/GlobalFields.h"
#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <stdexcept>
#ifdef _WIN32
#include <windows.h>
#endif

namespace earth
{
using namespace uns;
namespace
{
std::vector<double> model(const EarthParams &p)
{return {1,p.L,p.V,p.n,p.gamma,p.dipole_eq_nT,p.dipole_tilt_deg,p.rho_floor,p.p_floor};}
checkpoint::Signature global_signature(MPI_Comm comm,const Mesh &mesh)
{
    auto sig=checkpoint::signature(mesh);
    MPI_Allreduce(MPI_IN_PLACE,sig.data(),int(sig.size()),MPI_UNSIGNED_LONG_LONG,MPI_SUM,comm);
    return sig;
}
}

void EarthSolver::load_checkpoint_()
{
    const auto sig=global_signature(comm_,lm_.mesh);
    checkpoint::Fields fields;
    collective_io_([&]{
        fields=checkpoint::index(io::read_fields(p_.init_fields));
        checkpoint::validate(fields,sig);
        const auto expected=model(p_),&saved=fields.at("_earth_model").values;
        for(std::size_t i=1;i<=6;++i)
            if(std::abs(expected[i]-saved[i])>1e-12*std::max({1.0,std::abs(expected[i]),std::abs(saved[i])}))
                throw std::runtime_error("Earth restart units/gamma/dipole differ from checkpoint");
        if(fields.at("_time").values[0]*p_.time_ref()>p_.end_s+1e-9)
            throw std::runtime_error("earth_end_time_s precedes checkpoint time; it is an absolute physical end time");
        const auto &cx=lm_.mesh.cx;
        for(Id c=0;c<cx.n_cells();++c)
            for(int k=0;k<5;++k)U_[5*c+k]=fields.at("U_Earth").values.at(5*static_cast<std::size_t>(cx.ent[3].gid[c])+k);
        for(Id f=0;f<cx.n_faces();++f)phi_[f]=fields.at("B").values.at(static_cast<std::size_t>(cx.ent[2].gid[f]));
    });
    // Reconstruct the analytic background on this mesh, then validate pressure
    // against the loaded perturbation flux. Start new diagnostic ledgers only.
    finish_initialize_();
    time_=fields.at("_time").values[0];steps_=static_cast<long>(fields.at("_earth_step").values[0]);
    segment_start_time_=time_;segment_start_step_=steps_;
    for(Id c=0;c<lm_.mesh.cx.n_cells();++c)
        first_order_age_[c]=fields.at("earth_first_order_age").values.at(static_cast<std::size_t>(lm_.mesh.cx.ent[3].gid[c]));
    if(diagnostics().div_b>1e-9)throw std::runtime_error("Earth checkpoint magnetic flux is not divergence free");
    if(rank_==0)std::printf("[Earth restart] %s: t=%.17g s, step=%ld; diagnostic budgets begin a new segment\n",
                            p_.init_fields.c_str(),time_*p_.time_ref(),steps_);
}

void EarthSolver::write_checkpoint(const std::string &path)
{
    prepare();
    const auto &cx=lm_.mesh.cx;
    const auto sig=global_signature(comm_,lm_.mesh);
    std::vector<double> rho(cx.n_cells()),pressure(cx.n_cells()),total(3*cx.n_cells());
    auto current=current_();
    const double current_unit=p_.field_ref()*1e9/(1.25663706212e-6*p_.L);
    for(auto &v:current)v/=current_unit; // indicators require nondimensional curl B
    for(Id c=0;c<cx.n_cells();++c)
    {
        rho[c]=w_[c].rho;pressure[c]=w_[c].p;
        const Vec3 b=B0cell_[c]+w_[c].b;
        total[3*c]=b.x;total[3*c+1]=b.y;total[3*c+2]=b.z;
    }
    struct Item{const char *name;Dim dim;int ncomp;const double *values;};
    const Item items[]={{"U_Earth",Dim::Cell,5,U_.data()},{"B",Dim::Face,1,phi_.data()},
        {"earth_first_order_age",Dim::Cell,1,first_order_age_.data()},
        {"rho",Dim::Cell,1,rho.data()},{"p",Dim::Cell,1,pressure.data()},
        {"B_cell",Dim::Cell,3,total.data()},{"J_cell",Dim::Cell,3,current.data()}};
    std::vector<io::FieldRecord> out;
    for(const auto &item:items)
    {
        auto values=mhd::gather_entities(comm_,cx.ent[di(item.dim)],item.values,item.ncomp);
        if(rank_==0)out.push_back({item.name,item.dim,item.ncomp,std::move(values)});
    }
    collective_io_([&]{
        if(rank_!=0)return;
        out.push_back({"_earth_model",Dim::Node,1,model(p_)});
        out.push_back({"_earth_mesh",Dim::Node,1,checkpoint::pack(sig)});
        out.push_back({"_time",Dim::Node,1,{time_}});
        out.push_back({"_earth_step",Dim::Node,1,{double(steps_)}});
        checkpoint::validate(checkpoint::index(out),sig);
        const auto temp=std::filesystem::path(path+".tmp");
        io::write_fields(temp.string(),0,out);
        // Validate the completed temporary file before replacing an old restart.
        checkpoint::validate(checkpoint::index(io::read_fields(temp.string())),sig);
#ifdef _WIN32
        if(!MoveFileExW(temp.c_str(),std::filesystem::path(path).c_str(),MOVEFILE_REPLACE_EXISTING|MOVEFILE_WRITE_THROUGH))
            throw std::runtime_error("cannot replace Earth checkpoint: "+path);
#else
        std::filesystem::rename(temp,path);
#endif
        std::printf("[Earth checkpoint] %s (t=%.17g s, step=%ld)\n",path.c_str(),time_*p_.time_ref(),steps_);
    });
}
} // namespace earth
