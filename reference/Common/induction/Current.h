#pragma once
// Cell current  J = curl B  by Gauss' theorem on the polyhedron:
//     V_c J_c = sum_f (s_cf A_f) x B_f.
// Interior face values average the two inverse-distance least-squares extrapolations
// to the actual face centroid. This includes the tangential correction at skew / 2:1
// interfaces. Physical boundary faces retain the one-sided cell value.
// Only the tangential part of B_f enters, so the face-normal flux is not needed.
#include <vector>

#include "uns/comm/Exchanger.h"
#include "uns/geometry/Geometry.h"
#include "uns/parallel/LocalMesh.h"

namespace mhd
{
class CellCurrent
{
public:
    // Cache only geometry; the un-limited reconstruction remains linear in B.
    CellCurrent(const uns::LocalMesh &lm, const uns::Geometry &geo);
    // Collective on ex's communicator. B must be valid on ALL local cells.
    // Gradients are computed by cell owners and forwarded, because the halo of a
    // ghost cell need not contain its complete gradient stencil.
    // J: 3 per local cell, valid on owned cells and zero elsewhere. B and J must not alias.
    void apply(uns::comm::Exchanger &ex, const double *B, double *J);

private:
    const uns::LocalMesh &lm_;
    const uns::Geometry &geo_;
    std::vector<std::int64_t> ptr_;
    std::vector<uns::Id> nb_;
    std::vector<uns::Vec3> coef_; // M^-1 w (x_nb - x_c) per neighbour
    std::vector<double> grad_;   // 3 components x 3 derivatives per local cell
};
} // namespace mhd
