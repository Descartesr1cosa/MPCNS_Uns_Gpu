#include "induction/Current.h"

#include <algorithm>
#include <cmath>

namespace mhd
{
using namespace uns;

CellCurrent::CellCurrent(const LocalMesh &lm, const Geometry &geo) : lm_(lm), geo_(geo)
{
    const CellComplex &cx = lm.mesh.cx;
    const Id no = cx.ent[3].n_owned;
    ptr_.assign(no + 1, 0);
    grad_.assign(9 * static_cast<std::size_t>(cx.n_cells()), 0.0);
    for (Id c = 0; c < no; ++c)
    {
        double M[3][3] = {{0}};
        for (auto k = cx.c2f.begin(c); k < cx.c2f.end(c); ++k)
        {
            const Id f = cx.c2f.idx[k];
            if (cx.f2c.count(f) != 2) continue;
            const auto q = cx.f2c.begin(f);
            const Id o = cx.f2c.idx[q] == c ? cx.f2c.idx[q + 1] : cx.f2c.idx[q];
            const Vec3 d = geo.cell_center[o] - geo.cell_center[c];
            const double d2 = dot(d, d);
            if (!(d2 > 0)) continue;
            const Vec3 wd = (1.0 / d2) * d;
            nb_.push_back(o);
            coef_.push_back(wd);
            const double dv[3] = {d.x, d.y, d.z}, wv[3] = {wd.x, wd.y, wd.z};
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) M[i][j] += wv[i] * dv[j];
        }
        ptr_[c + 1] = static_cast<std::int64_t>(nb_.size());
        const double det = M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) +
                           M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
        const double sc = std::max({M[0][0], M[1][1], M[2][2], 1e-300});
        if (std::abs(det) <= 1e-12 * sc * sc * sc)
        {
            // No reliable full 3-D gradient: preserve the constant reconstruction.
            for (auto q = ptr_[c]; q < ptr_[c + 1]; ++q) coef_[q] = Vec3();
            continue;
        }
        const double I[3][3] = {
            {(M[1][1]*M[2][2]-M[1][2]*M[2][1])/det, (M[0][2]*M[2][1]-M[0][1]*M[2][2])/det, (M[0][1]*M[1][2]-M[0][2]*M[1][1])/det},
            {(M[1][2]*M[2][0]-M[1][0]*M[2][2])/det, (M[0][0]*M[2][2]-M[0][2]*M[2][0])/det, (M[0][2]*M[1][0]-M[0][0]*M[1][2])/det},
            {(M[1][0]*M[2][1]-M[1][1]*M[2][0])/det, (M[0][1]*M[2][0]-M[0][0]*M[2][1])/det, (M[0][0]*M[1][1]-M[0][1]*M[1][0])/det}};
        for (auto q = ptr_[c]; q < ptr_[c + 1]; ++q)
        {
            const Vec3 v = coef_[q];
            coef_[q] = Vec3(I[0][0]*v.x + I[0][1]*v.y + I[0][2]*v.z,
                            I[1][0]*v.x + I[1][1]*v.y + I[1][2]*v.z,
                            I[2][0]*v.x + I[2][1]*v.y + I[2][2]*v.z);
        }
    }
}

void CellCurrent::apply(comm::Exchanger &ex, const double *B, double *J)
{
    const CellComplex &cx = lm_.mesh.cx;
    const Geometry &geo = geo_;
    std::fill(grad_.begin(), grad_.end(), 0.0);
    for (Id c = 0; c < cx.ent[3].n_owned; ++c)
        for (auto q = ptr_[c]; q < ptr_[c + 1]; ++q)
            for (int a = 0; a < 3; ++a)
            {
                const double db = B[3 * nb_[q] + a] - B[3 * c + a];
                double *g = &grad_[9 * static_cast<std::size_t>(c) + 3 * a];
                g[0] += coef_[q].x * db; g[1] += coef_[q].y * db; g[2] += coef_[q].z * db;
            }
    ex.forward(Dim::Cell, grad_.data(), 9);
    auto extrapolate = [&](Id c, Id f) {
        const Vec3 d = geo.face_center[f] - geo.cell_center[c];
        double b[3];
        for (int a = 0; a < 3; ++a)
        {
            const double *g = &grad_[9 * static_cast<std::size_t>(c) + 3 * a];
            b[a] = B[3 * c + a] + g[0]*d.x + g[1]*d.y + g[2]*d.z;
        }
        return Vec3(b[0], b[1], b[2]);
    };
    std::fill(J, J + 3 * static_cast<std::size_t>(cx.n_cells()), 0.0);
    for (Id c = 0; c < cx.ent[3].n_owned; ++c)
    {
        Vec3 sum;
        const Vec3 bc(B[3 * c], B[3 * c + 1], B[3 * c + 2]);
        for (auto k = cx.c2f.begin(c); k < cx.c2f.end(c); ++k)
        {
            const Id f = cx.c2f.idx[k];
            Vec3 bf = bc;
            if (cx.f2c.count(f) == 2)
            {
                const Id o = cx.f2c.idx[cx.f2c.begin(f)] == c ? cx.f2c.idx[cx.f2c.begin(f) + 1] : cx.f2c.idx[cx.f2c.begin(f)];
                bf = 0.5 * (extrapolate(c, f) + extrapolate(o, f));
            }
            sum += cross(static_cast<double>(cx.c2f.sgn[k]) * geo.face_area[f], bf);
        }
        const double invV = 1.0 / geo.cell_volume[c];
        J[3 * c] = sum.x * invV; J[3 * c + 1] = sum.y * invV; J[3 * c + 2] = sum.z * invV;
    }
}
} // namespace mhd
