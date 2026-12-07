#pragma once
#include "Checkpoint.h"
#include "uns/refine/Refine.h"

namespace earth::checkpoint
{
// Serial, MPI-independent. Fails instead of adding energy when a conservative
// positive-pressure remap is impossible for the transferred CT magnetic flux.
std::vector<uns::io::FieldRecord> refine(const uns::Mesh &coarse,const uns::Geometry &cg,
    const Fields &fields,const uns::RefineResult &rr,const uns::Geometry &fg,bool linear);
}
