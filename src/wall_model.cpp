#include "wall_model.hpp"
#include <cmath>
#include <algorithm>
#include <stdexcept>

WallModel::WallModel(const Params& p)
    : S0_(p.S0()), rho_(p.rho), c0_(p.c0), p_ref_(p.p_ref) {
    build_table();
}

double WallModel::pressure(double S) const {
    return p_ref_ + rho_ * c0_ * c0_ * (std::exp(S / S0_ - 1.0) - 1.0);
}

double WallModel::area_from_pressure(double p) const {
    double val = 1.0 + (p - p_ref_) / (rho_ * c0_ * c0_);
    if (val <= 1e-6) {
        throw std::runtime_error("Negative/non-physical argument in area_from_pressure");
    }
    return S0_ * (1.0 + std::log(val));
}

double WallModel::wave_speed(double S) const {
    double ratio = S / S0_;
    return c0_ * std::sqrt(ratio * std::exp(ratio - 1.0));
}

void WallModel::build_table() {
    // Таблица для быстрого и точного вычисления H(S) и обратной S(H)
    const int N = 4000;
    const double s_min = 0.25 * S0_;
    const double s_max = 2.50 * S0_;
    S_tab_.resize(N + 1);
    H_tab_.resize(N + 1, 0.0);

    double ds = (s_max - s_min) / N;
    for (int i = 0; i <= N; ++i) {
        S_tab_[i] = s_min + i * ds;
    }

    auto integrand = [this](double s) { return wave_speed(s) / s; };

    // Находим ближайший индекс к S0 и интегрируем в обе стороны
    int idx0 = static_cast<int>(std::round((S0_ - s_min) / ds));
    H_tab_[idx0] = 0.0;

    for (int i = idx0 + 1; i <= N; ++i) {
        H_tab_[i] = H_tab_[i - 1] + 0.5 * (integrand(S_tab_[i - 1]) + integrand(S_tab_[i])) * ds;
    }
    for (int i = idx0 - 1; i >= 0; --i) {
        H_tab_[i] = H_tab_[i + 1] - 0.5 * (integrand(S_tab_[i]) + integrand(S_tab_[i + 1])) * ds;
    }
}

double WallModel::H(double S) const {
    if (S <= S_tab_.front()) return H_tab_.front();
    if (S >= S_tab_.back()) return H_tab_.back();
    auto it = std::lower_bound(S_tab_.begin(), S_tab_.end(), S);
    int idx = static_cast<int>(it - S_tab_.begin());
    double t = (S - S_tab_[idx - 1]) / (S_tab_[idx] - S_tab_[idx - 1]);
    return H_tab_[idx - 1] + t * (H_tab_[idx] - H_tab_[idx - 1]);
}

double WallModel::area_from_H(double H_val) const {
    if (H_val <= H_tab_.front()) return S_tab_.front();
    if (H_val >= H_tab_.back()) return S_tab_.back();
    auto it = std::lower_bound(H_tab_.begin(), H_tab_.end(), H_val);
    int idx = static_cast<int>(it - H_tab_.begin());
    double t = (H_val - H_tab_[idx - 1]) / (H_tab_[idx] - H_tab_[idx - 1]);
    return S_tab_[idx - 1] + t * (S_tab_[idx] - S_tab_[idx - 1]);
}