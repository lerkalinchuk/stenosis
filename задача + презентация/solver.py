"""1D–0D кровоток. Сеточно-характеристическая схема первого порядка.

Все  величины заданы в СИ. Рассматривается гладкое докритическое (дозвуковое)
течение. Нелинейные условия сопряжения решаются совместно с характеристическими 
условиями на новом временном слое.
"""

from __future__ import annotations

import argparse
import csv
import json
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Callable

import numpy as np
from scipy.special import erfi

MMHG = 133.322387415


@dataclass
class Config:
    length: float = 0.30
    stenosis_length: float = 0.01
    diameter: float = 0.006
    c0: float = 6.0
    rho: float = 1060.0
    mu: float = 0.0035
    p_ref: float = 80.0 * MMHG
    area_ratio: float = 0.35
    flow_mean: float = 5.0e-6
    flow_amplitude: float = 0.6
    pressure_mean: float = 95.0 * MMHG
    pressure_amplitude: float = 10.0 * MMHG
    period: float = 1.0
    cycles: float = 6.0
    ramp_cycles: float = 1.0
    cells_per_segment: int = 60
    cfl: float = 0.8
    samples_per_cycle: int = 401
    inlet: str = "flow"
    stenosis: str = "young_tsai"

    @property
    def S0(self):
        return np.pi * self.diameter**2 / 4.0

    @property
    def Ss(self):
        return self.area_ratio * self.S0

    def validate(self):
        positive = (self.length, self.diameter, self.c0, self.rho,
                    self.period, self.cycles)
        if not all(np.isfinite(v) and v > 0 for v in positive):
            raise ValueError("Геометрия, rho, c0, period и cycles должны быть положительными.")
        if not 0 <= self.stenosis_length < self.length:
            raise ValueError("Требуется 0 <= stenosis_length < length.")
        if self.mu < 0 or not np.isfinite(self.mu):
            raise ValueError("Вязкость должна быть неотрицательной.")
        if not all(np.isfinite(v) for v in (self.p_ref, self.flow_mean, self.flow_amplitude,
                                           self.pressure_mean, self.pressure_amplitude)):
            raise ValueError("Параметры входных условий должны быть конечными.")
        if not 0 < self.area_ratio <= 1:
            raise ValueError("area_ratio = Ss/S0 должна принадлежать (0,1].")
        if not 0 < self.cfl <= 1 or self.cells_per_segment < 2:
            raise ValueError("Требуется 0 < cfl <= 1, cells_per_segment >= 2.")
        if self.samples_per_cycle < 3 or self.ramp_cycles < 0:
            raise ValueError("Требуется samples_per_cycle >= 3, ramp_cycles >= 0.")
        if self.inlet not in ("flow", "pressure"):
            raise ValueError("Неизвестный тип входного условия.")


class Wall:
    
    def __init__(self, cfg: Config):
        self.S0, self.c0, self.rho, self.p_ref = cfg.S0, cfg.c0, cfg.rho, cfg.p_ref
        self._factor = np.sqrt(2.0 * np.pi / np.e)
        self._offset = erfi(1.0 / np.sqrt(2.0))
        self.minimum_h = -self._factor * self._offset

    def pressure(self, S):
        return self.p_ref + self.rho * self.c0**2 * np.expm1(np.asarray(S) / self.S0 - 1.0)

    def pressure_derivative(self, S):
        return self.rho * self.c0**2 / self.S0 * np.exp(np.asarray(S) / self.S0 - 1.0)

    def area_from_pressure(self, p):
        z = (np.asarray(p) - self.p_ref) / (self.rho * self.c0**2)
        if np.any(z <= np.expm1(-1.0)):
            raise ValueError("Заданное давление не соответствует положительной площади.")
        return self.S0 * (1.0 + np.log1p(z))

    def speed(self, S):
        eta = np.asarray(S) / self.S0
        if np.any(eta <= 0):
            raise ValueError("Площадь сечения должна быть положительной.")
        return self.c0 * np.sqrt(eta * np.exp(eta - 1.0))

    def h(self, eta):
        """Безразмерная функция H(S)/c0, eta=S/S0."""
        return self._factor * (erfi(np.sqrt(np.asarray(eta) / 2.0)) - self._offset)

    def H(self, S):
        return self.c0 * self.h(np.asarray(S) / self.S0)

    def area_from_H(self, H, guess=None):
        """Обращение H методом Ньютона. guess — начальная площадь сечения."""
        target = np.asarray(H) / self.c0
        if np.any(target <= self.minimum_h):
            raise ValueError("Характеристики не дают положительной площади сечения.")
        eta = np.ones_like(target) if guess is None else np.asarray(guess) / self.S0
        eta = np.broadcast_to(eta, target.shape).copy()
        for _ in range(25):
            residual = self.h(eta) - target
            if np.max(np.abs(residual)) < 3e-14:
                return self.S0 * eta
            derivative = np.sqrt(np.exp(eta - 1.0) / eta)
            trial = eta - residual / derivative
            # Уменьшение шага метода Ньютона, а не исправление готового решения.
            eta = np.where(trial > 0, trial, 0.5 * eta)
        raise RuntimeError("Метод Ньютона для H(S) не сошёлся.")


def ramp(t: float, cfg: Config):
    duration = cfg.ramp_cycles * cfg.period
    return 1.0 if duration == 0 or t >= duration else np.sin(np.pi * t / (2 * duration))**2


def prescribed_flow(t: float, cfg: Config):
    return ramp(t, cfg) * cfg.flow_mean * (1.0 + cfg.flow_amplitude * np.sin(2 * np.pi * t / cfg.period))


def stenosis_coefficients(cfg: Config, hook=None):
    """Возвращает R [Па с/м³], B [Па с²/м⁶], I [Па с²/м³]."""
    if cfg.stenosis == "none":
        return 0.0, 0.0, 0.0
    if cfg.stenosis == "student":
        if hook is None:
            from student_tasks import simple_stenosis
            hook = simple_stenosis
        coefficients = tuple(float(v) for v in hook(cfg))
    elif cfg.stenosis in ("young_tsai", "quasisteady"):
        Ds = cfg.diameter * np.sqrt(cfg.area_ratio)
        La = 0.83 * cfg.stenosis_length + 1.64 * Ds
        Kv = 32.0 * La / cfg.diameter / cfg.area_ratio**2
        R = Kv * cfg.mu / (cfg.S0 * cfg.diameter)
        B = 1.52 * cfg.rho / (2.0 * cfg.S0**2) * (1.0 / cfg.area_ratio - 1.0)**2
        I = 1.2 * cfg.rho * cfg.stenosis_length / cfg.S0
        coefficients = (R, B, I if cfg.stenosis == "young_tsai" else 0.0)
    else:
        raise ValueError("Неизвестная модель стеноза.")
    if len(coefficients) != 3 or not all(np.isfinite(v) and v >= 0 for v in coefficients):
        raise ValueError("Модель стеноза должна вернуть три неотрицательных коэффициента.")
    return coefficients


def flow_boundary(Q, incoming_minus, wall: Wall, previous_area):
    """Вход: задан Q, характеристика w− приходит из расчётной области."""
    eta = float(previous_area / wall.S0)
    b = incoming_minus / wall.c0
    q = Q / (wall.S0 * wall.c0)
    for _ in range(30):
        velocity = b + wall.h(eta)
        speed = np.sqrt(eta * np.exp(eta - 1.0))
        residual = eta * velocity - q
        if abs(residual) < 3e-13:
            if abs(velocity) >= speed:
                raise RuntimeError("Входное условие привело к критическому течению.")
            return wall.S0 * eta, Q / (wall.S0 * eta)
        step = residual / (velocity + speed)
        damping = 1.0
        for _ in range(25):
            trial = eta - damping * step
            if trial > 0:
                vt = b + wall.h(trial)
                ct = np.sqrt(trial * np.exp(trial - 1.0))
                if abs(vt) < ct and abs(trial * vt - q) < abs(residual):
                    eta = trial
                    break
            damping *= 0.5
        else:
            raise RuntimeError("Не удалось решить характеристическое условие на входе.")
    raise RuntimeError("Метод Ньютона для входного условия не сошёлся.")


def interface(a, b, q_old, dt, previous_areas, wall: Wall, coefficients):
    """Инварианты a=w+ слева и b=w− справа известны."""
    R, B, I = coefficients
    qscale = wall.S0 * wall.c0
    pscale = wall.rho * wall.c0**2
    r, beta, inertia = R * qscale / pscale, B * qscale**2 / pscale, I * qscale / (dt * pscale)
    a, b = a / wall.c0, b / wall.c0
    q_previous = q_old / qscale
    z = np.array([previous_areas[0] / wall.S0, previous_areas[1] / wall.S0, q_previous])

    def evaluate(z):
        eta_l, eta_r, q = z
        el, er = np.exp(eta_l - 1.0), np.exp(eta_r - 1.0)
        vl, vr = a - wall.h(eta_l), b + wall.h(eta_r)
        cl, cr = np.sqrt(eta_l * el), np.sqrt(eta_r * er)
        F = np.array([eta_l * vl - q, eta_r * vr - q,
                      el - er - r * q - beta * q * abs(q) - inertia * (q - q_previous)])
        J = np.array([[vl - cl, 0, -1], [0, vr + cr, -1],
                      [el, -er, -r - 2 * beta * abs(q) - inertia]])
        return F, J, abs(vl) < cl and abs(vr) < cr

    for _ in range(25):
        F, J, subcritical = evaluate(z)
        residual = float(np.max(np.abs(F)))
        if residual < 5e-12:
            if not subcritical:
                raise RuntimeError("Критическое течение в сопряжении со стенозом.")
            Sl, Sr = z[:2] * wall.S0
            Q = z[2] * qscale
            return Sl, Q / Sl, Sr, Q / Sr, Q, residual
        step = np.linalg.solve(J, F)
        damping = 1.0
        for _ in range(25):
            trial = z - damping * step
            if min(trial[:2]) > 0:
                Ft, _, valid = evaluate(trial)
                if valid and np.max(np.abs(Ft)) < residual:
                    z = trial
                    break
            damping *= 0.5
        else:
            raise RuntimeError("Метод Ньютона для стеноза не нашёл допустимого шага.")
    raise RuntimeError("Метод Ньютона для стеноза не сошёлся.")


@dataclass
class Result:
    config: Config
    times: np.ndarray
    area: np.ndarray
    velocity: np.ndarray
    flow: np.ndarray
    pressure: np.ndarray
    stenosis_flow: np.ndarray
    volume: np.ndarray
    integrated_net_flow: np.ndarray
    x_left: np.ndarray
    x_right: np.ndarray
    area_left: np.ndarray
    area_right: np.ndarray
    velocity_left: np.ndarray
    velocity_right: np.ndarray
    diagnostics: dict

    @property
    def mass_residual(self):
        return self.volume - self.volume[0] - self.integrated_net_flow


def simulate(cfg=None, inlet_hook=None, stenosis_hook=None, initial=None, flow_hook=None):
    """initial(x,wall)->(S,u). Hooks нужны для заданий и верификации.

    В Result столбцы соответствуют входу, сечению перед стенозом,
    сечению после стеноза и выходу. Площадь и скорость внутри 0D
    элемента не восстанавливаются как пространственные поля.
    """
    cfg = Config() if cfg is None else cfg
    cfg.validate()
    wall = Wall(cfg)
    coefficients = stenosis_coefficients(cfg, stenosis_hook)
    if cfg.inlet == "pressure" and inlet_hook is None:
        from student_tasks import inlet_pressure
        inlet_hook = inlet_pressure
    flow_hook = prescribed_flow if flow_hook is None else flow_hook
    n = cfg.cells_per_segment
    segment_length = (cfg.length - cfg.stenosis_length) / 2
    dx = segment_length / n
    x = np.array([np.linspace(0, segment_length, n + 1),
                  np.linspace(cfg.length - segment_length, cfg.length, n + 1)])
    if initial is None:
        S, u = np.full_like(x, cfg.S0), np.zeros_like(x)
    else:
        S, u = initial(x.copy(), wall)
        S = np.broadcast_to(np.asarray(S, dtype=float), x.shape).copy()
        u = np.broadcast_to(np.asarray(u, dtype=float), x.shape).copy()
    if not np.all(np.isfinite(S)) or not np.all(np.isfinite(u)) or np.any(S <= 0):
        raise ValueError("Недопустимые начальные данные.")
    q_left, q_right = S[0, -1] * u[0, -1], S[1, 0] * u[1, 0]
    if abs(q_left - q_right) > 1e-10 * max(cfg.S0 * cfg.c0, abs(q_left), abs(q_right)):
        raise ValueError("Начальные расходы по обе стороны стеноза должны совпадать.")
    q_stenosis = float(q_left)
    t, net_integral, steps, max_newton, max_mach = 0.0, 0.0, 0, 0.0, 0.0
    records = []

    def record():
        s4 = S[[0, 0, 1, 1], [0, -1, 0, -1]]
        u4 = u[[0, 0, 1, 1], [0, -1, 0, -1]]
        volume = dx * (np.sum(S) - 0.5 * np.sum(S[:, [0, -1]]))
        records.append((t, s4.copy(), u4.copy(), q_stenosis, volume, net_integral))

    record()
    output_dt = cfg.period / (cfg.samples_per_cycle - 1)
    next_output_index = 1
    end_time = cfg.cycles * cfg.period
    while t < end_time - 1e-13:
        c = wall.speed(S)
        mach = float(np.max(np.abs(u) / c))
        max_mach = max(max_mach, mach)
        if mach >= 1:
            raise RuntimeError(f"Докритический режим нарушен при t={t:.9g} с.")
        friction_rate = 8.0 * np.pi * cfg.mu / (cfg.rho * S)
        dt = cfg.cfl * dx / np.max(np.abs(u) + c)
        if cfg.mu > 0:
            dt = min(dt, 0.5 / np.max(friction_rate))
        next_output = min(next_output_index * output_dt, end_time)
        dt = min(dt, next_output - t, end_time - t)
        if dt <= 0:
            raise RuntimeError("Неположительный шаг времени.")
        H = wall.H(S)
        wp, wm = u + H, u - H
        source = -friction_rate * u
        # CFL <= 1: каждое основание находится в соседнем интервале сетки.
        wp_new, wm_new = wp.copy(), wm.copy()
        alpha_p = (u[:, 1:] + c[:, 1:]) * dt / dx
        alpha_m = -(u[:, :-1] - c[:, :-1]) * dt / dx
        wp_new[:, 1:] = (1 - alpha_p) * wp[:, 1:] + alpha_p * wp[:, :-1]
        wp_new[:, 1:] += dt * ((1 - alpha_p) * source[:, 1:] + alpha_p * source[:, :-1])
        wm_new[:, :-1] = (1 - alpha_m) * wm[:, :-1] + alpha_m * wm[:, 1:]
        wm_new[:, :-1] += dt * ((1 - alpha_m) * source[:, :-1] + alpha_m * source[:, 1:])
        S_new, u_new = S.copy(), u.copy()
        S_new[:, 1:-1] = wall.area_from_H(0.5 * (wp_new[:, 1:-1] - wm_new[:, 1:-1]), S[:, 1:-1])
        u_new[:, 1:-1] = 0.5 * (wp_new[:, 1:-1] + wm_new[:, 1:-1])
        t_new = t + dt
        # Вход: задаётся только одно физическое условие.
        if cfg.inlet == "flow":
            S_new[0, 0], u_new[0, 0] = flow_boundary(flow_hook(t_new, cfg), wm_new[0, 0], wall, S[0, 0])
        else:
            S_new[0, 0], u_new[0, 0] = inlet_hook(t_new, wm_new[0, 0], wall, cfg)
            mismatch = abs(u_new[0, 0] - wall.H(S_new[0, 0]) - wm_new[0, 0]) / cfg.c0
            if mismatch > 1e-9:
                raise RuntimeError("Вход по давлению нарушает исходящее характеристическое условие.")
        # Выход: w−=0, то есть нет входящей волны из идеальной внешней линии.
        S_new[1, -1] = wall.area_from_H(0.5 * wp_new[1, -1], S[1, -1])
        u_new[1, -1] = 0.5 * wp_new[1, -1]
        values = interface(wp_new[0, -1], wm_new[1, 0], q_stenosis, dt,
                           (S[0, -1], S[1, 0]), wall, coefficients)
        S_new[0, -1], u_new[0, -1], S_new[1, 0], u_new[1, 0], q_stenosis, residual = values
        max_newton = max(max_newton, residual)
        if not np.all(np.isfinite(S_new)) or not np.all(np.isfinite(u_new)) or np.any(S_new <= 0):
            raise RuntimeError("Получено недопустимое численное решение.")
        new_mach = float(np.max(np.abs(u_new) / wall.speed(S_new)))
        max_mach = max(max_mach, new_mach)
        if new_mach >= 1:
            raise RuntimeError(f"Докритический режим нарушен при t={t_new:.9g} с.")
        net_old = S[0, 0] * u[0, 0] - S[1, -1] * u[1, -1]
        net_new = S_new[0, 0] * u_new[0, 0] - S_new[1, -1] * u_new[1, -1]
        net_integral += 0.5 * dt * (net_old + net_new)
        S, u, t = S_new, u_new, t_new
        steps += 1
        if abs(t - next_output) < 1e-12:
            t = next_output
            record()
            next_output_index += 1
    times = np.array([row[0] for row in records])
    areas = np.array([row[1] for row in records])
    velocities = np.array([row[2] for row in records])
    volumes = np.array([row[4] for row in records])
    integrals = np.array([row[5] for row in records])
    diagnostics = {
        "steps": steps, "max_mach": max_mach,
        "max_interface_dimensionless_residual": max_newton,
        "mass_residual_m3": float(volumes[-1] - volumes[0] - integrals[-1]),
        "max_mass_residual_m3": float(np.max(np.abs(volumes - volumes[0] - integrals))),
        "R_Pa_s_m3": coefficients[0], "B_Pa_s2_m6": coefficients[1], "I_Pa_s2_m3": coefficients[2],
    }
    return Result(cfg, times, areas, velocities, areas * velocities, wall.pressure(areas),
                  np.array([row[3] for row in records]), volumes, integrals,
                  x[0], x[1], S[0], S[1], u[0], u[1], diagnostics)


def save_result(result: Result, directory):
    """CSV последнего периода, конечные поля, параметры и диагностические числа."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    labels = ("inlet", "before", "after", "outlet")
    columns = ["time_s"]
    for label in labels:
        columns += [f"S_{label}_mm2", f"u_{label}_m_s", f"Q_{label}_ml_s", f"p_{label}_mmHg"]
    columns += ["Q_stenosis_ml_s", "volume_ml", "mass_residual_ml"]
    selected = result.times >= result.times[-1] - result.config.period - 1e-12
    with (directory / "last_cycle.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(columns)
        for k in np.flatnonzero(selected):
            row = [result.times[k]]
            for j in range(4):
                row.extend([result.area[k, j] * 1e6, result.velocity[k, j],
                            result.flow[k, j] * 1e6, result.pressure[k, j] / MMHG])
            row.extend([result.stenosis_flow[k] * 1e6, result.volume[k] * 1e6,
                        result.mass_residual[k] * 1e6])
            writer.writerow(row)
    with (directory / "final_profiles.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(["segment", "x_m", "S_mm2", "u_m_s", "Q_ml_s", "p_mmHg"])
        wall = Wall(result.config)
        for name, x, S, u in (("left", result.x_left, result.area_left, result.velocity_left),
                               ("right", result.x_right, result.area_right, result.velocity_right)):
            for values in zip(x, S * 1e6, u, S * u * 1e6, wall.pressure(S) / MMHG):
                writer.writerow([name, *values])
    data = {"config": asdict(result.config), "diagnostics": result.diagnostics}
    (directory / "parameters_and_diagnostics.json").write_text(json.dumps(data, indent=2, ensure_ascii=False), encoding="utf-8")
    (directory / "summary_metrics.json").write_text(json.dumps(summary_metrics(result), indent=2, ensure_ascii=False), encoding="utf-8")


def summary_metrics(result: Result):
    """Показатели последнего периода. Средние вычисляются методом трапеций."""
    start = max(result.times[0], result.times[-1] - result.config.period)
    selected = result.times > start + 1e-12
    times = np.r_[start, result.times[selected]]

    def window(values):
        if np.ndim(values) == 1:
            return np.r_[np.interp(start, result.times, values), values[selected]]
        return np.vstack(([np.interp(start, result.times, values[:, j]) for j in range(values.shape[1])], values[selected]))

    def mean(values):
        return float(np.sum(0.5 * (values[1:] + values[:-1]) * np.diff(times)) / (times[-1] - times[0]))

    def stats(values):
        return {"mean": mean(values), "min": float(values.min()), "max": float(values.max()),
                "pulse": float(values.max() - values.min())}

    pressure, flow, velocity = window(result.pressure / MMHG), window(result.flow * 1e6), window(result.velocity)
    output = {"time_window_s": [float(times[0]), float(times[-1])], "sections": {}}
    for j, name in enumerate(("inlet", "before_stenosis", "after_stenosis", "outlet")):
        output["sections"][name] = {"p_mmHg": stats(pressure[:, j]),
                                     "Q_ml_s": stats(flow[:, j]), "u_m_s": stats(velocity[:, j])}
    delta_p = pressure[:, 1] - pressure[:, 2]
    stenosis_velocity = window(result.stenosis_flow) / result.config.Ss
    output["stenosis"] = {"delta_p_mmHg": stats(delta_p),
                           "max_u_m_s": float(stenosis_velocity.max()),
                           "max_abs_u_m_s": float(np.max(np.abs(stenosis_velocity)))}
    if start >= result.times[0] + result.config.period:
        previous = np.column_stack([np.interp(times - result.config.period, result.times,
                                              result.pressure[:, j] / MMHG) for j in range(4)])
        output["last_two_cycles_pressure_max_difference_mmHg"] = float(np.max(np.abs(pressure - previous)))
    return output


def plot_result(result: Result, directory):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 12})
    selected = result.times >= result.times[-1] - result.config.period - 1e-12
    t = result.times[selected] - (result.times[-1] - result.config.period)
    fig, axes = plt.subplots(3, 1, figsize=(8.0, 8.5), sharex=True, constrained_layout=True)
    labels = ("Вход", "Перед стенозом", "После стеноза", "Выход")
    styles = ("-", "--", "-.", ":")
    for values, axis, ylabel in zip((result.pressure / MMHG, result.flow * 1e6, result.velocity),
                                    axes, ("p, мм рт. ст.", "Q, мл/с", "u, м/с")):
        for j, (label, style) in enumerate(zip(labels, styles)):
            axis.plot(t, values[selected, j], style, color="black", linewidth=1.5, label=label)
        axis.set_ylabel(ylabel)
        axis.grid(alpha=0.2)
    axes[0].legend(ncol=2, fontsize=11)
    axes[-1].set_xlabel("Время от начала последнего периода, с")
    fig.savefig(Path(directory) / "last_cycle.pdf")
    fig.savefig(Path(directory) / "last_cycle.png", dpi=200)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="1D–0D модель кровотока со стенозом")
    parser.add_argument("--inlet", choices=("flow", "pressure"), default="flow")
    parser.add_argument("--stenosis", choices=("young_tsai", "quasisteady", "student"), default="young_tsai")
    parser.add_argument("--diameter-mm", type=float, default=6.0)
    parser.add_argument("--c0", type=float, default=6.0)
    parser.add_argument("--area-ratio", type=float, default=0.35)
    parser.add_argument("--flow-mean-ml-s", type=float, default=5.0)
    parser.add_argument("--flow-amplitude", type=float, default=0.6)
    parser.add_argument("--pressure-mean-mmhg", type=float, default=95.0)
    parser.add_argument("--pressure-amplitude-mmhg", type=float, default=10.0)
    parser.add_argument("--period", type=float, default=1.0)
    parser.add_argument("--cells", type=int, default=60)
    parser.add_argument("--cycles", type=float, default=6.0)
    parser.add_argument("--output", default="results")
    args = parser.parse_args()
    cfg = Config(inlet=args.inlet, stenosis=args.stenosis, diameter=args.diameter_mm * 1e-3,
                 c0=args.c0, area_ratio=args.area_ratio, cells_per_segment=args.cells, cycles=args.cycles,
                 flow_mean=args.flow_mean_ml_s * 1e-6, flow_amplitude=args.flow_amplitude,
                 pressure_mean=args.pressure_mean_mmhg * MMHG,
                 pressure_amplitude=args.pressure_amplitude_mmhg * MMHG, period=args.period)
    result = simulate(cfg)
    save_result(result, args.output)
    plot_result(result, args.output)
    print(json.dumps(result.diagnostics, indent=2, ensure_ascii=False))
    print(f"Результаты сохранены: {Path(args.output).resolve()}")


if __name__ == "__main__":
    main()
