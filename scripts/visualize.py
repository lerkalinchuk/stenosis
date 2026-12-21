import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

# 1. Графики базового расчёта
df = pd.read_csv("results/baseline_history.csv")

fig, axes = plt.subplots(3, 1, figsize=(9, 8), sharex=True)
axes[0].plot(df["t"], df["p_in_mmhg"], label="Вход")
axes[0].plot(df["t"], df["p_pre_mmhg"], label="До стеноза")
axes[0].plot(df["t"], df["p_post_mmhg"], label="После стеноза")
axes[0].plot(df["t"], df["p_out_mmhg"], label="Выход")
axes[0].set_ylabel("p, мм рт. ст.")
axes[0].legend(ncol=4, fontsize=8)
axes[0].grid(True, alpha=0.3)

axes[1].plot(df["t"], df["dp_mmhg"], color="crimson")
axes[1].set_ylabel("Δp на стенозе, мм рт. ст.")
axes[1].grid(True, alpha=0.3)

axes[2].plot(df["t"], df["Q_in_mls"], label="Q на входе")
axes[2].plot(df["t"], df["Q_pre_mls"], "--", label="Q в стенозе")
axes[2].set_ylabel("Q, мл/с")
axes[2].set_xlabel("t, с (последний период)")
axes[2].legend()
axes[2].grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig("results/baseline_plots.png", dpi=150)
plt.close()

# 2. Анимация течения вдоль сосуда
anim_df = pd.read_csv("results/baseline_anim.csv")
times = anim_df["t"].unique()

fig, (ax_p, ax_v) = plt.subplots(2, 1, figsize=(9, 5), sharex=True)
line_p, = ax_p.plot([], [], color="royalblue", lw=2)
line_u, = ax_v.plot([], [], color="darkorange", lw=2)

ax_p.axvspan(0.145, 0.155, color="crimson", alpha=0.2, label="Стеноз")
ax_v.axvspan(0.145, 0.155, color="crimson", alpha=0.2)

ax_p.set_xlim(0, 0.30)
ax_p.set_ylim(anim_df["p_mmhg"].min() - 2, anim_df["p_mmhg"].max() + 2)
ax_v.set_ylim(anim_df["u"].min() - 0.1, anim_df["u"].max() + 0.1)

ax_p.set_ylabel("Давление p, мм рт. ст.")
ax_v.set_ylabel("Скорость u, м/с")
ax_v.set_xlabel("Координата x, м")
ax_p.legend(loc="upper right")
title = ax_p.set_title("")

def update(frame_idx):
    t_val = times[frame_idx]
    sub = anim_df[anim_df["t"] == t_val]
    line_p.set_data(sub["x"], sub["p_mmhg"])
    line_u.set_data(sub["x"], sub["u"])
    title.set_text(f"Пульсирующий кровоток, t = {t_val:.3f} с")
    return line_p, line_u, title

ani = FuncAnimation(fig, update, frames=len(times), interval=50, blit=False)
ani.save("results/bloodflow.gif", writer="pillow", fps=20)
print("Saved results/baseline_plots.png and results/bloodflow.gif")