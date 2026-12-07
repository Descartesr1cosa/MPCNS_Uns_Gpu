#include "app/App.h"
#include "driver/EarthSolver.h"

int main(int argc, char **argv)
{
    return mhd::run_app(argc, argv, "EarthUns", [](MPI_Comm comm, const uns::LocalMesh &lm, const uns::Params &p) {
        earth::EarthSolver s(comm, lm, earth::EarthParams::from_params(p));
        s.initialize();
        s.run();
    });
}
