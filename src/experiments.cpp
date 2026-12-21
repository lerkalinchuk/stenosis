#include "experiments.hpp"
#include "solver.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

namespace fs = std::filesystem;

void run_all_experiments(const std::string& out_dir) {
    fs::create_directories(out_dir);
    std::vector<RunMetrics> results;

    // 1. Базовый расчёт (с историей и кадрами для анимации)
    {
        Params p;
        TimeSeriesConfig cfg;
        cfg.save_history = true;
        cfg.history_csv = out_dir + "/baseline_history.csv";
        cfg.save_animation_frames = true;
        cfg.anim_csv = out_dir + "/baseline_anim.csv";
        cfg.anim_stride = 15;
        std::cout << "Running baseline...\n";
        results.push_back(run_simulation(p, "baseline_60", cfg));
    }

    // Проверка сетки (120 ячеек)
    {
        Params p;
        p.cells_per_seg = 120;
        std::cout << "Running grid check (120 cells)...\n";
        results.push_back(run_simulation(p, "baseline_120"));
    }

    // 2. Давление на входе
    {
        Params p;
        p.inlet_type = InletType::Pressure;
        TimeSeriesConfig cfg{true, out_dir + "/inlet_pressure_history.csv", false, "", 1};
        std::cout << "Running inlet pressure...\n";
        results.push_back(run_simulation(p, "inlet_pressure_pa10", cfg));

        for (double pa : {5.0, 15.0}) {
            p.p_amp = pa * MMHG_TO_PA;
            results.push_back(run_simulation(p, "inlet_pressure_pa" + std::to_string(int(pa))));
        }
    }

    // 3. Другие модели стеноза и вклад инерции
    {
        Params p;
        p.stenosis_type = StenosisType::Poiseuille;
        TimeSeriesConfig cfg{true, out_dir + "/poiseuille_history.csv", false, "", 1};
        std::cout << "Running Poiseuille & no-inertia models...\n";
        results.push_back(run_simulation(p, "poiseuille", cfg));

        p.stenosis_type = StenosisType::YoungTsaiNoInertia;
        TimeSeriesConfig cfg2{true, out_dir + "/no_inertia_history.csv", false, "", 1};
        results.push_back(run_simulation(p, "young_tsai_no_inertia", cfg2));
    }

    // 4. Параметрические серии
    std::cout << "Running parametric sweeps...\n";
    for (double d_mm : {5.0, 7.0}) {
        Params p;
        p.D0 = d_mm * 1e-3;
        results.push_back(run_simulation(p, "D0_" + std::to_string(int(d_mm)) + "mm"));
    }
    for (double c0 : {4.0, 8.0}) {
        Params p;
        p.c0 = c0;
        results.push_back(run_simulation(p, "c0_" + std::to_string(int(c0))));
    }
    for (double a : {0.3, 0.9}) {
        Params p;
        p.a_flow = a;
        results.push_back(run_simulation(p, "a_" + std::to_string(int(a * 10))));
    }
    for (double beta : {0.25, 0.50}) {
        Params p;
        p.beta = beta;
        results.push_back(run_simulation(p, "beta_" + std::to_string(int(beta * 100))));
    }

    // Сводная таблица summary.csv
    std::ofstream out(out_dir + "/summary.csv");
    out << "name,p_in_mean,p_in_min,p_in_max,dp_mean,dp_min,dp_max,"
           "Q_in_mean,Q_s_mean,u_s_max,max_cfl,max_mach,vol_err,period_diff_p\n";
    for (const auto& r : results) {
        out << std::fixed << std::setprecision(5)
            << r.name << ","
            << r.p_in.mean_val << "," << r.p_in.min_val << "," << r.p_in.max_val << ","
            << r.dp_stenosis.mean_val << "," << r.dp_stenosis.min_val << "," << r.dp_stenosis.max_val << ","
            << r.Q_in.mean_val << "," << r.Q_s.mean_val << "," << r.u_s.max_val << ","
            << r.max_cfl << "," << r.max_mach << "," << r.volume_balance_err << ","
            << r.period_diff_p << "\n";
    }
    std::cout << "Done! All files saved to: " << out_dir << "\n";
}