#!/usr/bin/env python3
"""Regenerate gpu/mars_chemistry.cuh from the CPU reference chemistry (run after changing MarsChemistry.*)."""
from pathlib import Path

root = Path(__file__).resolve().parents[1]
header = (root/"reference/MarsUns/physics/MarsChemistry.h").read_text()
source = (root/"reference/MarsUns/physics/MarsChemistry.cpp").read_text()
decl = header[header.index("struct ChemistryInput"):header.index("ChemistryRates EvaluateChemistry")]
body = "\n" + source[source.index("ChemistryRates EvaluateChemistry"):source.rindex("}")]
for name in ("ChemistryRates EvaluateChemistry(", "double ChemistryResidual(", "bool SolveDenseSystem(",
             "PointImplicitChemistryResult SolvePointImplicitChemistry("):
    if "\n" + name not in body:
        raise SystemExit("Function not found: " + name)
    body = body.replace("\n" + name, "\n__device__ " + name)
old = "if(pivot!=column){std::swap(matrix[pivot],matrix[column]);std::swap(rhs[pivot],rhs[column]);}"
new = ("if(pivot!=column){for(std::size_t q=0;q<NumSpecies;++q){const double t=matrix[pivot][q];"
       "matrix[pivot][q]=matrix[column][q];matrix[column][q]=t;}const double t=rhs[pivot];rhs[pivot]=rhs[column];rhs[column]=t;}")
if old not in body or "std::swap" in body.replace(old, ""):
    raise SystemExit("Unexpected std::swap usage; update the generator")
body = body.replace(old, new)[1:]
(root/"gpu/mars_chemistry.cuh").write_text("""#pragma once
// GENERATED from reference/MarsUns/physics/MarsChemistry.{h,cpp} by tools/gen_mars_chemistry.py -- do not edit.
// Coupled backward-Euler photochemistry, identical formulas and rate constants, compiled for the device
// (nvcc --expt-relaxed-constexpr for std::array / std::max / std::clamp).
#include "physics/MarsSpecies.h"
#include <algorithm>
#include <array>
#include <cmath>
namespace MARS {
""" + decl + body.rstrip() + "\n}\n")
