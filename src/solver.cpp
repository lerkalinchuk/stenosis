#include "solver.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <vector>

namespace {

double ramp(double t, double T) {
    if (t >= T) return 1.0;
    double s = std::sin(PI * t / (2.0 * T));
    return s * s;
}

double interp_linear(const std::vector<double>& f, double pos_idx) {
    int n = static_cast<int>(f.size());
    if (pos_idx <= 0.0) return f.front();
    if (pos_idx >= n - 1) return f.back();
    int i = static_cast<int>(std::floor(pos_idx));
    double alpha = pos_idx - i;
    return (1.0 - alpha) * f[i] + alpha * f[i + 1];
}

struct RunningStats {
    double min_v = std::numeric_limits<double>::max();
    double max_v = std::numeric_limits<double>::lowest();
    double sum_v = 0.0;
    int count = 0;

    void add(double v) {
        if (v < min_v) min_v = v;
        if (v > max_v) max_v = v;
        sum_v += v;
        ++count;
    }

    SeriesStats finish() const {
        if (count == 0) return {};
        return {min_v, max_v, sum_v / count};
    }
};

// Решаем нелинейную систему на стенозе методом Ньютона/секущих по расходу Qs
double solve_stenosis_flow(double wp_pre, double wm_post, double Qs_prev, double dt,
                           const WallModel& wall, const StenosisCoeffs& sc) {
    auto residual = [&](double Qs) {
        // Ищем S_pre и u_pre из wp_pre = u + H(S) и Qs = S * u
        auto state_from_w = [&](double w, double sign) {
            // w = Qs/S + sign * H(S), решаем методом деления пополам
            double lo = 0.25 * wall.area_from_H(0.0);
            double hi = 2.40 * wall.area_from_H(0.0);
            for (int k = 0; k < 28; ++k) {
                double mid = 0.5 * (lo + hi);
                double val = Qs / mid + sign * wall.H(mid) - w;
                if (sign > 0) {
                    if (val < 0) lo = mid; else hi = mid;
                } else {
                    if (val > 0) lo = mid; else hi = mid;
                }
            }
            return 0.5 * (lo + hi);
        };

        double S_pre = state_from_w(wp_pre, +1.0);
        double S_post = state_from_w(wm_post, -1.0);
        double dp_model = sc.Rv * Qs + sc.B * Qs * std::abs(Qs) + sc.Is * (Qs - Qs_prev) / dt;
        return (wall.pressure(S_pre) - wall.pressure(S_post)) - dp_model;
    };

    double q0 = Qs_prev;
    double q1 = (std::abs(Qs_prev) > 1e-10) ? Qs_prev * 1.01 : 1e-7;
    double f0 = residual(q0);
    double f1 = residual(q1);

    for (int iter = 0; iter < 30; ++iter) {
        if (std::abs(f1) < 1e-7) break;
        double denom = f1 - f0;
        if (std::abs(denom) < 1e-18) break;
        double q2 = q1 - f1 * (q1 - q0) / denom;
        q0 = q1; f0 = f1;
        q1 = q2; f1 = residual(q1);
    }
    return q1;
}

} // namespace

RunMetrics run_simulation(const Params& p,
                          const std::string& run_name,
                          const TimeSeriesConfig& cfg) {
    WallModel wall(p);
    StenosisCoeffs sc = compute_stenosis_coeffs(p);

    const int N = p.cells_per_seg + 1;
    const double dx = p.seg_len() / p.cells_per_seg;
    const double S0 = p.S0();
    const double Ss = p.Ss();

    std::vector<double> S1(N, S0), u1(N, 0.0); // Левый участок [0, x_-]
    std::vector<double> S2(N, S0), u2(N, 0.0); // Правый участок [x_+, L]
    double Qs = 0.0;

    std::vector<double> wp1(N), wm1(N), wp2(N), wm2(N);
    std::vector<double> src1(N), src2(N);
    std::vector<double> wp1_new(N), wm1_new(N), wp2_new(N), wm2_new(N);

    const double t_end = p.num_periods * p.T;
    const double t_last_start = (p.num_periods - 1) * p.T;
    const double t_prev_start = (p.num_periods - 2) * p.T;

    std::ofstream hist_file;
    if (cfg.save_history && !cfg.history_csv.empty()) {
        hist_file.open(cfg.history_csv);
        hist_file << "t,p_in_mmhg,p_pre_mmhg,p_post_mmhg,p_out_mmhg,dp_mmhg,"
                     "Q_in_mls,Q_pre_mls,Q_post_mls,Q_out_mls,u_in,u_pre,u_post,u_out,u_s\n";
    }

    std::ofstream anim_file;
    if (cfg.save_animation_frames && !cfg.anim_csv.empty()) {
        anim_file.open(cfg.anim_csv);
        anim_file << "t,x,p_mmhg,u,S\n";
    }

    RunMetrics metrics;
    metrics.name = run_name;

    RunningStats rs_pin, rs_ppre, rs_ppost, rs_pout, rs_qin, rs_qs, rs_dp, rs_us;
    RunningStats rs_p_prev_period;
    double vol_in = 0.0, vol_out = 0.0;
    double vol_init = 2.0 * p.seg_len() * S0;

    double t = 0.0;
    int step = 0;

    while (t < t_end - 1e-12) {
        // Максимальная скорость волн для условия Куранта
        double max_speed = 0.0;
        for (int i = 0; i < N; ++i) {
            double c1 = wall.wave_speed(S1[i]);
            double c2 = wall.wave_speed(S2[i]);
            max_speed = std::max(max_speed, std::abs(u1[i]) + c1);
            max_speed = std::max(max_speed, std::abs(u2[i]) + c2);
            metrics.max_mach = std::max(metrics.max_mach, std::abs(u1[i]) / c1);
            metrics.max_mach = std::max(metrics.max_mach, std::abs(u2[i]) / c2);
        }

        double dt = p.cfl * dx / max_speed;
        if (t + dt > t_end) dt = t_end - t;
        metrics.max_cfl = std::max(metrics.max_cfl, max_speed * dt / dx);

        // Инварианты и источник вязкого трения
        for (int i = 0; i < N; ++i) {
            double H1 = wall.H(S1[i]);
            double H2 = wall.H(S2[i]);
            wp1[i] = u1[i] + H1;
            wm1[i] = u1[i] - H1;
            wp2[i] = u2[i] + H2;
            wm2[i] = u2[i] - H2;
            src1[i] = -8.0 * PI * p.mu * u1[i] / (p.rho * S1[i]);
            src2[i] = -8.0 * PI * p.mu * u2[i] / (p.rho * S2[i]);
        }

        // Перенос вдоль характеристик с линейной интерполяцией
        for (int i = 0; i < N; ++i) {
            double c1 = wall.wave_speed(S1[i]);
            double pos_p1 = i - (u1[i] + c1) * dt / dx;
            double pos_m1 = i - (u1[i] - c1) * dt / dx;
            wp1_new[i] = interp_linear(wp1, pos_p1) + dt * interp_linear(src1, pos_p1);
            wm1_new[i] = interp_linear(wm1, pos_m1) + dt * interp_linear(src1, pos_m1);

            double c2 = wall.wave_speed(S2[i]);
            double pos_p2 = i - (u2[i] + c2) * dt / dx;
            double pos_m2 = i - (u2[i] - c2) * dt / dx;
            wp2_new[i] = interp_linear(wp2, pos_p2) + dt * interp_linear(src2, pos_p2);
            wm2_new[i] = interp_linear(wm2, pos_m2) + dt * interp_linear(src2, pos_m2);
        }

        // Внутренние узлы
        for (int i = 1; i < N - 1; ++i) {
            u1[i] = 0.5 * (wp1_new[i] + wm1_new[i]);
            S1[i] = wall.area_from_H(0.5 * (wp1_new[i] - wm1_new[i]));
            u2[i] = 0.5 * (wp2_new[i] + wm2_new[i]);
            S2[i] = wall.area_from_H(0.5 * (wp2_new[i] - wm2_new[i]));
        }

        double t_next = t + dt;

        // Левая граница (x = 0)
        double wm_in = wm1_new[0];
        if (p.inlet_type == InletType::Flow) {
            double Q_in = ramp(t_next, p.T) * p.Q_mean *
                          (1.0 + p.a_flow * std::sin(2.0 * PI * t_next / p.T));
            double lo = 0.25 * S0, hi = 2.40 * S0;
            for (int k = 0; k < 28; ++k) {
                double mid = 0.5 * (lo + hi);
                double val = Q_in / mid - wall.H(mid) - wm_in;
                if (val > 0) lo = mid; else hi = mid;
            }
            S1[0] = 0.5 * (lo + hi);
            u1[0] = Q_in / S1[0];
        } else {
            double p_in = p.p_ref + ramp(t_next, p.T) *
                          ((p.p_mean - p.p_ref) + p.p_amp * std::sin(2.0 * PI * t_next / p.T));
            S1[0] = wall.area_from_pressure(p_in);
            u1[0] = wm_in + wall.H(S1[0]);
        }

        // Правая граница (x = L): неотражающее условие w_- = 0
        double wp_out = wp2_new[N - 1];
        u2[N - 1] = 0.5 * wp_out;
        S2[N - 1] = wall.area_from_H(0.5 * wp_out);

        // Стеноз: связываем x_- (узел N-1 участка 1) и x_+ (узел 0 участка 2)
        double wp_pre = wp1_new[N - 1];
        double wm_post = wm2_new[0];
        Qs = solve_stenosis_flow(wp_pre, wm_post, Qs, dt, wall, sc);

        auto solve_S_from_wQ = [&](double w, double sign) {
            double lo = 0.25 * S0, hi = 2.40 * S0;
            for (int k = 0; k < 28; ++k) {
                double mid = 0.5 * (lo + hi);
                double val = Qs / mid + sign * wall.H(mid) - w;
                if (sign > 0) { if (val < 0) lo = mid; else hi = mid; }
                else { if (val > 0) lo = mid; else hi = mid; }
            }
            return 0.5 * (lo + hi);
        };

        S1[N - 1] = solve_S_from_wQ(wp_pre, +1.0);
        u1[N - 1] = Qs / S1[N - 1];
        S2[0] = solve_S_from_wQ(wm_post, -1.0);
        u2[0] = Qs / S2[0];

        // Баланс объёма
        vol_in += (S1[0] * u1[0]) * dt;
        vol_out += (S2[N - 1] * u2[N - 1]) * dt;

        t = t_next;
        ++step;

        // Сбор статистики
        double p_in = wall.pressure(S1[0]) / MMHG_TO_PA;
        double p_pre = wall.pressure(S1[N - 1]) / MMHG_TO_PA;
        double p_post = wall.pressure(S2[0]) / MMHG_TO_PA;
        double p_out = wall.pressure(S2[N - 1]) / MMHG_TO_PA;
        double dp = p_pre - p_post;
        double Q_in_mls = (S1[0] * u1[0]) / ML_TO_M3;
        double Q_pre_mls = (S1[N - 1] * u1[N - 1]) / ML_TO_M3;
        double Q_post_mls = (S2[0] * u2[0]) / ML_TO_M3;
        double Q_out_mls = (S2[N - 1] * u2[N - 1]) / ML_TO_M3;
        double u_s = Qs / Ss;

        metrics.max_flow_mismatch = std::max(metrics.max_flow_mismatch,
                                             std::abs(Q_pre_mls - Q_post_mls));

        if (t >= t_prev_start && t < t_last_start) {
            rs_p_prev_period.add(p_in);
        }

        if (t >= t_last_start) {
            rs_pin.add(p_in);
            rs_ppre.add(p_pre);
            rs_ppost.add(p_post);
            rs_pout.add(p_out);
            rs_qin.add(Q_in_mls);
            rs_qs.add(Qs / ML_TO_M3);
            rs_dp.add(dp);
            rs_us.add(u_s);

            if (hist_file.is_open()) {
                hist_file << std::fixed << std::setprecision(6)
                          << (t - t_last_start) << "," << p_in << "," << p_pre << ","
                          << p_post << "," << p_out << "," << dp << ","
                          << Q_in_mls << "," << Q_pre_mls << "," << Q_post_mls << ","
                          << Q_out_mls << "," << u1[0] << "," << u1[N - 1] << ","
                          << u2[0] << "," << u2[N - 1] << "," << u_s << "\n";
            }

            if (anim_file.is_open() && (step % cfg.anim_stride == 0)) {
                double t_rel = t - t_last_start;
                for (int i = 0; i < N; ++i) {
                    anim_file << t_rel << "," << (i * dx) << ","
                              << (wall.pressure(S1[i]) / MMHG_TO_PA) << ","
                              << u1[i] << "," << S1[i] << "\n";
                }
                double x_offset = p.seg_len() + p.ls;
                for (int i = 0; i < N; ++i) {
                    anim_file << t_rel << "," << (x_offset + i * dx) << ","
                              << (wall.pressure(S2[i]) / MMHG_TO_PA) << ","
                              << u2[i] << "," << S2[i] << "\n";
                }
            }
        }
    }

    // Ошибка баланса объёма в сосуде
    double vol_final = 0.0;
    for (int i = 0; i < N - 1; ++i) {
        vol_final += 0.5 * (S1[i] + S1[i + 1]) * dx;
        vol_final += 0.5 * (S2[i] + S2[i + 1]) * dx;
    }
    metrics.volume_balance_err = std::abs((vol_final - vol_init) - (vol_in - vol_out)) / vol_init;

    metrics.p_in = rs_pin.finish();
    metrics.p_pre = rs_ppre.finish();
    metrics.p_post = rs_ppost.finish();
    metrics.p_out = rs_pout.finish();
    metrics.Q_in = rs_qin.finish();
    metrics.Q_s = rs_qs.finish();
    metrics.dp_stenosis = rs_dp.finish();
    metrics.u_s = rs_us.finish();

    SeriesStats prev_p = rs_p_prev_period.finish();
    metrics.period_diff_p = std::abs(metrics.p_in.mean_val - prev_p.mean_val);

    return metrics;
}