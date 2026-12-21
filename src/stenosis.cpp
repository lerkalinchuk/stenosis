#include "stenosis.hpp"

StenosisCoeffs compute_stenosis_coeffs(const Params& p) {
    StenosisCoeffs c;
    double S0 = p.S0();
    double Ss = p.Ss();
    double Ds = p.Ds();

    if (p.stenosis_type == StenosisType::Poiseuille) {
        c.Rv = 8.0 * PI * p.mu * p.ls / (Ss * Ss);
        c.B = 0.0;
        c.Is = 0.0;
        return c;
    }

    // Модель Young-Tsai
    double La = 0.83 * p.ls + 1.64 * Ds;
    double Kv = (32.0 * La / p.D0) * (S0 / Ss) * (S0 / Ss);
    c.Rv = Kv * p.mu / (S0 * p.D0);
    c.B = (1.52 * p.rho / (2.0 * S0 * S0)) * std::pow(S0 / Ss - 1.0, 2);
    c.Is = (p.stenosis_type == StenosisType::YoungTsai) ? (1.2 * p.rho * p.ls / S0) : 0.0;
    return c;
}