#pragma once
#include <mpi.h>
#include <functional>
#include <string>
#include <vector>
#include "physics/MHD.h"
#include "uns/comm/Exchanger.h"
#include "uns/core/Params.h"
#include "uns/geometry/Geometry.h"

namespace earth
{
struct EarthParams
{
    // SI reference units: length R_E, velocity 400 km/s, proton density 5 cm^-3.
    // Derived B_ref = sqrt(mu0*rho_ref)*U_ref, so all MHD equations have mu0=1.
    double L = 6.371e6, V = 4e5, n = 5e6;
    double gamma = 5.0/3.0, cfl = 0.35;
    double sw_n_cc = 5, sw_p_nPa = 0.007;
    Vec3 sw_u_kms{-400,0,0}, sw_B_nT{0,0,5};
    double dipole_eq_nT = 30000, dipole_tilt_deg = 0;
    double inner_n_cc = 100, inner_p_nPa = 0.007;
    double initial_density_power = 0, initial_density_radius = 3.5, initial_background_n_cc = 1;
    double thermal_slope_fraction = 0.5;
    double hlld_min_beta = 1;
    double transition_r = 8, transition_width = 2;
    double rho_floor = 1e-7, p_floor = 1e-9;
    double end_s = 60;
    double sample_interval_s = 0, wall_limit_s = 0;
    double uct = 0; // 0: arithmetic flux-CT; 0.5: transverse fast-wave LLF completion
    bool ct_energy_sync = false; // explicit opt-in; non-conservative correction is budgeted
    bool ct_energy_flux = false; // use reconstructed CT electric field in the Poynting flux
    bool second_order = false;
    bool solar_wind_boundary = false; // total B at inflow = IMF, with screened initial dipole
    double screen_radius = 12, screen_width = 4;
    int max_steps = 200, log_every = 20, output_every = 0, max_retries = 12;
    int probe_gid = -1; // optional local pressure-rate decomposition, no state changes
    bool write_vtk = true, write_csv = true, write_fields = true;
    int restart_every = 0;
    std::string init_fields;
    std::string initialization = "magnetosphere", bc_default = "farfield", output_dir = "output";
    std::string riemann="llf",ct_scheme="weighted";
    std::string inner_bc="reflect";
    static EarthParams from_params(const uns::Params &p);
    void validate() const;
    double density_ref() const { return n*1.67262192369e-27; }
    double pressure_ref() const { return density_ref()*V*V; }
    double field_ref() const { return std::sqrt(1.25663706212e-6*pressure_ref()); }
    double time_ref() const { return L/V; }
    Vec3 moment() const;
    Primitive solar_wind() const;
};

class EarthSolver
{
public:
    EarthSolver(MPI_Comm comm, const uns::LocalMesh &lm, const EarthParams &prm);
    void initialize();
    // Analytic initial data for verification. Potential is line-integrated using
    // Gaussian quadrature, then curled on the signed complex (div b = 0).
    void initialize_analytic(const std::function<Primitive(const Vec3&)> &fluid,
                             const std::function<Vec3(const Vec3&)> &potential);
    void prepare();
    double step(double dt_max); // nondimensional, global CFL + SSPRK2 + reject/retry
    void run();
    void write_vtk();
    void write_cells_csv();
    void write_checkpoint(const std::string &path); // collective, global IDs, atomic replacement
    struct Diagnostics
    {
        double time_s=0, dt_s=0, div_b=0, div_b_abs=0;
        double rho_min=0, p_min=0, mass=0, energy=0, max_speed=0;
        double mass_balance_error=0, energy_balance_error=0;
        double energy_budget_error=0, energy_sync=0, energy_sync_abs=0;
        double first_order_update_fraction=0;
        double inner_mass_exchange=0, inner_energy_exchange=0;
        double inner_region_mass=0, inner_region_advective_mass=0, inner_region_riemann_mass=0, inner_region_balance=0;
        double hybrid_hlld_area_fraction=0;
        long step=0, rejected=0;
    };
    Diagnostics diagnostics();
    const std::vector<double> &U() const { return U_; }
    const std::vector<double> &phi() const { return phi_; }
    const std::vector<double> &background_flux() const { return phi0_; }
    const std::vector<Primitive> &states() const { return w_; }
    const uns::Geometry &geometry() const { return geo_; }
    double time() const { return time_; }
private:
    enum class Boundary { Interior, Inner, Inflow, Outflow };
    void init_background_();
    void init_stencils_();
    std::vector<Vec3> reconstruct_(const std::vector<double>& flux) const;
    void gradients_();
    bool downgrade_();
    Primitive face_state_(uns::Id c,uns::Id f) const;
    Primitive ghost_(uns::Id f,const Primitive& inside) const;
    Primitive inner_state_(uns::Id f,const Primitive& inside) const;
    void curl_potential_(const std::function<Vec3(const Vec3&)> &potential, std::vector<double> &phi);
    void finish_initialize_();
    void load_checkpoint_();
    void rhs_(std::vector<double> &du, std::vector<double> &dphi, double &dt,
              double &mass_rate, double &energy_rate, std::vector<Vec3> &db_fv,
              std::array<double,4> &inner_rates);
    void sync_energy_(const std::vector<Vec3> &b_fv, double &change, double &absolute_change);
    void sample_();
    void probe_(const std::vector<double>& du,const std::vector<double>& dphi,const std::vector<Vec3>& db_fv);
    std::vector<double> current_();
    bool admissible_();
    void log_(const Diagnostics &d);
    void collective_io_(const std::function<void()> &action);
    MPI_Comm comm_;
    const uns::LocalMesh &lm_;
    EarthParams p_;
    uns::Geometry geo_;
    uns::comm::Exchanger ex_;
    int rank_=0;
    std::vector<Boundary> boundary_;
    std::vector<int> edge_bc_;
    std::vector<bool> nonconformal_edge_;
    std::vector<double> U_, phi_, phi0_;
    std::vector<Vec3> b_, B0face_, B0cell_, B0edge_, magnetic_weights_;
    std::vector<Vec3> gradient_weights_,electric_weights_,electric_normal_;
    std::vector<double> gradients_data_;
    std::vector<double> first_order_age_;
    std::vector<double> thermal_theta_;
    std::vector<bool> inner_region_;
    long first_order_updates_=0;
    std::vector<Primitive> w_;
    double time_=0, last_dt_=0, mass0_=0, energy0_=0, mass_exchange_=0, energy_exchange_=0;
    double energy_sync_=0, energy_sync_abs_=0, sample_time_=-1;
    double inner_mass_exchange_=0, inner_energy_exchange_=0;
    double inner_region_mass0_=0, inner_region_advective_mass_=0, inner_region_riemann_mass_=0;
    double hybrid_hlld_area_=0, face_area_sum_=0;
    std::vector<Primitive> sampled_;
    std::string failure_detail_;
    long steps_=0, rejected_=0;
    long segment_start_step_=0;
    double segment_start_time_=0;
    bool log_started_=false;
    long probe_step_=-1;
    bool initialized_=false;
    bool prepared_=false;
    std::vector<std::pair<double,std::string>> pvd_;
};
} // namespace earth
