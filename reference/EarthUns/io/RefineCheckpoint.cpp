#include "RefineCheckpoint.h"
#include "../physics/MHD.h"
#include "uns/geometry/Reconstruct.h"
#include <algorithm>
#include <cstdio>
#include <limits>

namespace uns
{
// Same least-squares derivative used by the refinement indicators/prolongation.
void detail_lsq_gradient(const CellComplex&,const Geometry&,const std::vector<double>&,int,int,
                         std::vector<Vec3>&,std::vector<double>*,std::vector<double>*);
}

namespace earth::checkpoint
{
using namespace uns;
namespace
{
std::vector<Vec3> background(const Mesh &m,const Geometry &g,const std::vector<double> &model)
{
    const double bref=std::sqrt(1.25663706212e-6*1.67262192369e-27*model[3]*model[2]*model[2]);
    const double tilt=model[6]*3.14159265358979323846/180;
    const Vec3 moment=(-model[5]*1e-9/bref)*Vec3(std::sin(tilt),0,std::cos(tilt));
    const double x[4]={-.8611363115940526,-.3399810435848563,.3399810435848563,.8611363115940526};
    const double w[4]={.3478548451374538,.6521451548625461,.6521451548625461,.3478548451374538};
    std::vector<double> a(m.cx.n_edges()),phi(m.cx.n_faces());
    if(model[5]!=0)
        for(Id e=0;e<m.cx.n_edges();++e)
            for(int q=0;q<4;++q)a[e]+=.5*w[q]*dot(dipole_potential(g.edge_mid[e]+.5*x[q]*g.edge_vec[e],moment),g.edge_vec[e]);
    for(Id f=0;f<m.cx.n_faces();++f)
        for(auto k=m.cx.f2e.begin(f);k<m.cx.f2e.end(f);++k)phi[f]+=m.cx.f2e.sgn[k]*a[m.cx.f2e.idx[k]];
    return reconstruct_cell_vector(m,g,phi);
}
}

std::vector<io::FieldRecord> refine(const Mesh &coarse,const Geometry &cg,const Fields &fields,
                                  const RefineResult &rr,const Geometry &fg,bool linear)
{
    validate(fields,signature(coarse));
    const auto &model=fields.at("_earth_model").values;
    const auto &u=fields.at("U_Earth").values,&phi=fields.at("B").values;
    const auto bc=reconstruct_cell_vector(coarse,cg,phi);
    for(Id c=0;c<coarse.cx.n_cells();++c)
    {
        const auto w=primitive(&u[5*c],bc[c],model[4]);
        if(!std::isfinite(w.p)||w.rho<model[7]||w.p<model[8])
            throw std::runtime_error("inadmissible Earth coarse checkpoint cell "+std::to_string(c));
    }
    TransferReport magnetic;
    auto phif=transfer_B(coarse,cg,phi,rr,fg,&magnetic);
    if(magnetic.max_rel_div>1e-9||magnetic.max_tile_defect>1e-10)
        throw std::runtime_error("Earth refined magnetic flux failed divergence/tile-sum validation");
    const auto bf=reconstruct_cell_vector(rr.fine,fg,phif);
    const Id nc=rr.fine.cx.n_cells();
    std::vector<double> uf(5*std::size_t(nc)),age(nc),minimum(nc);
    if(linear)uf=prolong_cells(coarse,cg,u,5,rr,fg,true);
    else for(Id c=0;c<nc;++c)std::copy_n(&u[5*rr.parent_cell[c]],5,&uf[5*c]);
    std::array<double,5> defect{};
    long redistributed=0,fallback=0;
    double minrho=1e300,minp=1e300,volume_change=0;
    for(Id a=0;a<nc;)
    {
        Id b=a+1;const Id parent=rr.parent_cell[a];
        while(b<nc&&rr.parent_cell[b]==parent)++b;
        double volume=0;for(Id c=a;c<b;++c)volume+=fg.cell_volume[c];
        const double ratio=cg.cell_volume[parent]/volume;
        volume_change=std::max(volume_change,std::abs(1/ratio-1));
        // Spherical snapping can change the aggregate child volume. Preserve
        // the parent's *integrals*, not just the mean on the new geometry.
        for(Id c=a;c<b;++c)for(int k=0;k<5;++k)uf[5*c+k]*=ratio;
        bool used_constant=!linear;
        bool adjusted=false;
        auto constant=[&]{
            for(Id c=a;c<b;++c)for(int k=0;k<5;++k)uf[5*c+k]=ratio*u[5*parent+k];
            if(!used_constant)++fallback;
            used_constant=true;
        };
        for(int attempt=0;attempt<2;++attempt)
        {
            bool bad=false,density_bad=false;
            double min_integral=0;
            for(Id c=a;c<b;++c)
            {
                const double rho=uf[5*c];
                if(!std::isfinite(rho)||rho<model[7]){density_bad=true;break;}
                const double kinetic=(uf[5*c+1]*uf[5*c+1]+uf[5*c+2]*uf[5*c+2]+uf[5*c+3]*uf[5*c+3])/(2*rho);
                const double mag=.5*dot(bf[c],bf[c]);
                const double margin=64*std::numeric_limits<double>::epsilon()*std::max({std::abs(uf[5*c+4]),kinetic+mag,1.0});
                minimum[c]=kinetic+mag+model[8]/(model[4]-1)+margin;
                const double pressure=(model[4]-1)*(uf[5*c+4]-kinetic-mag);
                bad=bad||!std::isfinite(pressure)||pressure<model[8];
                min_integral+=minimum[c]*fg.cell_volume[c];
            }
            const double available=u[5*parent+4]*cg.cell_volume[parent];
            if(density_bad||(bad&&(!std::isfinite(min_integral)||available<=min_integral)))
            {
                if(!used_constant){constant();continue;}
                throw std::runtime_error("Earth conservative refinement cannot retain positive density/pressure in parent "+
                    std::to_string(parent)+"; transferred CT magnetic/kinetic energy exceeds E1 budget. No net energy or mass was added.");
            }
            if(bad)
            {
                // Redistribute only the parent's available E1 among its children.
                // No mass/momentum alteration and no net energy injection.
                ++redistributed;adjusted=true;
                // Share the available thermal energy by volume. Keeping only
                // the positive original surplus would leave some children at
                // the rejection threshold and create artificial cold spots.
                for(Id c=a;c<b;++c)uf[5*c+4]=minimum[c]+(available-min_integral)/volume;
            }
            break;
        }
        for(int k=0;k<5;++k)
        {
            double sum=0;for(Id c=a;c<b;++c)sum+=uf[5*c+k]*fg.cell_volume[c];
            const double target=u[5*parent+k]*cg.cell_volume[parent];
            defect[k]=std::max(defect[k],std::abs(sum-target)/std::max(1.0,std::abs(target)));
        }
        for(Id c=a;c<b;++c)
        {
            const auto w=primitive(&uf[5*c],bf[c],model[4]);
            if(!std::isfinite(w.p)||w.p<model[8]||w.rho<model[7])throw std::runtime_error("Earth refinement positivity validation failed");
            minrho=std::min(minrho,w.rho);minp=std::min(minp,w.p);
            age[c]=std::max(fields.at("earth_first_order_age").values[parent],adjusted?8.0:0.0);
        }
        a=b;
    }
    if(*std::max_element(defect.begin(),defect.end())>1e-10)throw std::runtime_error("Earth refinement conservation validation failed");
    std::vector<io::FieldRecord> out={{"U_Earth",Dim::Cell,5,std::move(uf)},{"B",Dim::Face,1,std::move(phif)},
        {"earth_first_order_age",Dim::Cell,1,std::move(age)}};
    for(const char *key:{"_earth_model","_time","_earth_step"})out.push_back(fields.at(key));
    out.push_back({"_earth_mesh",Dim::Node,1,pack(signature(rr.fine))});
    // Recompute indicator data from the transferred state, never from stale
    // primitive interpolation. Curl only b, since the background is curl free.
    std::vector<double> rho(nc),pressure(nc),total(3*std::size_t(nc)),perturb(total.size()),current(total.size());
    const auto b0=background(rr.fine,fg,model);
    for(Id c=0;c<nc;++c)
    {
        const auto w=primitive(&out[0].values[5*c],bf[c],model[4]);rho[c]=w.rho;pressure[c]=w.p;
        const Vec3 bt=bf[c]+b0[c];
        total[3*c]=bt.x;total[3*c+1]=bt.y;total[3*c+2]=bt.z;
        perturb[3*c]=bf[c].x;perturb[3*c+1]=bf[c].y;perturb[3*c+2]=bf[c].z;
    }
    std::vector<Vec3> grad[3];
    for(int k=0;k<3;++k)detail_lsq_gradient(rr.fine.cx,fg,perturb,3,k,grad[k],nullptr,nullptr);
    for(Id c=0;c<nc;++c){current[3*c]=grad[2][c].y-grad[1][c].z;current[3*c+1]=grad[0][c].z-grad[2][c].x;current[3*c+2]=grad[1][c].x-grad[0][c].y;}
    out.push_back({"rho",Dim::Cell,1,std::move(rho)});out.push_back({"p",Dim::Cell,1,std::move(pressure)});
    out.push_back({"B_cell",Dim::Cell,3,std::move(total)});out.push_back({"J_cell",Dim::Cell,3,std::move(current)});
    std::vector<double> report{1};report.insert(report.end(),defect.begin(),defect.end());
    report.insert(report.end(),{volume_change,magnetic.max_rel_div,minrho,minp,double(redistributed),double(fallback)});
    out.push_back({"_earth_transfer",Dim::Node,1,std::move(report)});
    validate(index(out),signature(rr.fine));
    std::printf("[Earth transfer] integral error(rho,mx,my,mz,E1)=(%.3e,%.3e,%.3e,%.3e,%.3e), div b=%.3e, tile defect=%.3e\n",
        defect[0],defect[1],defect[2],defect[3],defect[4],magnetic.max_rel_div,magnetic.max_tile_defect);
    std::printf("[Earth transfer] min(rho,p)=(%.3e,%.3e), child-volume change=%.3e, energy redistribution=%ld parents, linear fallback=%ld parents\n",
        minrho,minp,volume_change,redistributed,fallback);
    return out;
}
} // namespace earth::checkpoint
