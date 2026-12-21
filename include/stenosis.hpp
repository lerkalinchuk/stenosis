#pragma once
#include "types.hpp"

struct StenosisCoeffs {
    double Rv = 0.0;
    double B = 0.0;
    double Is = 0.0;
};

StenosisCoeffs compute_stenosis_coeffs(const Params& p);