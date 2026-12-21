#pragma once
#include "types.hpp"
#include "wall_model.hpp"
#include "stenosis.hpp"
#include <string>

struct TimeSeriesConfig {
    bool save_history = false;
    std::string history_csv;
    bool save_animation_frames = false;
    std::string anim_csv;
    int anim_stride = 10; // Сохранять каждый N-й шаг на последнем периоде
};

RunMetrics run_simulation(const Params& p,
                          const std::string& run_name,
                          const TimeSeriesConfig& cfg = {});