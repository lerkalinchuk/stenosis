#pragma once
#include <cmath>
#include <string>

constexpr double PI = 3.14159265358979323846;
constexpr double MMHG_TO_PA = 133.3224;
constexpr double ML_TO_M3 = 1e-6;

enum class InletType {
    Flow,       // Задаётся расход Q(0, t)
    Pressure    // Задаётся давление p_in(t)
};

enum class StenosisType {
    YoungTsai,          // Полная модель (R_v, B, I_s)
    YoungTsaiNoInertia, // Без инерции (R_v, B, 0)
    Poiseuille          // Цилиндрический участок (R_P, 0, 0)
};

struct Params {
    // Геометрия
    double L = 0.30;          // м
    double ls = 0.01;         // м
    double D0 = 6e-3;         // м
    double beta = 0.35;       // S_s / S_0

    // Жидкость и стенка
    double rho = 1060.0;      // кг/м³
    double mu = 0.0035;       // Па·с
    double c0 = 6.0;          // м/с
    double p_ref = 80.0 * MMHG_TO_PA; // Па

    // Период и входной сигнал
    double T = 1.0;           // с
    int num_periods = 6;      // Количество периодов для выхода на периодичность
    int cells_per_seg = 60;   // Ячеек на один здоровый участок
    double cfl = 0.8;         // Число Куранта

    // Режим входа по расходу
    InletType inlet_type = InletType::Flow;
    double Q_mean = 5.0 * ML_TO_M3; // м³/с
    double a_flow = 0.6;

    // Режим входа по давлению
    double p_mean = 95.0 * MMHG_TO_PA; // Па
    double p_amp = 10.0 * MMHG_TO_PA;  // Па

    // Модель стеноза
    StenosisType stenosis_type = StenosisType::YoungTsai;

    // Производные величины
    double S0() const { return PI * D0 * D0 / 4.0; }
    double Ss() const { return beta * S0(); }
    double Ds() const { return 2.0 * std::sqrt(Ss() / PI); }
    double seg_len() const { return 0.5 * (L - ls); }
};

struct NodeState {
    double S = 0.0;
    double u = 0.0;
    double p = 0.0;
    double Q = 0.0;
};

struct SeriesStats {
    double min_val = 0.0;
    double max_val = 0.0;
    double mean_val = 0.0;
};

struct RunMetrics {
    std::string name;
    SeriesStats p_in, p_pre, p_post, p_out;
    SeriesStats Q_in, Q_s;
    SeriesStats dp_stenosis, u_s;
    double max_cfl = 0.0;
    double max_mach = 0.0;         // max(|u| / c)
    double max_flow_mismatch = 0.0;// max |Q(x-) - Q(x+)|
    double volume_balance_err = 0.0;
    double period_diff_p = 0.0;    // Отличие последних двух периодов
};