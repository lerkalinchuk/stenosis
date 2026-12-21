#pragma once
#include "types.hpp"
#include <vector>

class WallModel {
public:
    explicit WallModel(const Params& p);

    double pressure(double S) const;
    double area_from_pressure(double p) const;
    double wave_speed(double S) const;
    double H(double S) const;               // интеграл Римана ∫ (c(s)/s) ds от S0 до S
    double area_from_H(double H_val) const; // обратная функция S(H)

private:
    double S0_, rho_, c0_, p_ref_;
    std::vector<double> S_tab_, H_tab_;
    void build_table();
};
