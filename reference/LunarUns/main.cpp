// LunarUns [config.yml | setup files...] [name=value ...]     single-fluid Hall-MHD of the Moon with a resistive interior (starts MPI itself)
#include "app/App.h"
#include "driver/LunarSolver.h"

int main(int argc, char **argv)
{
    return mhd::run_app(argc, argv, "LunarUns", [](MPI_Comm comm, const uns::LocalMesh &lm, const uns::Params &p) {
        lunar::LunarSolver solver(comm, lm, lunar::LunarParams::from_params(p));
        solver.initialize();
        solver.run();
    });
}
