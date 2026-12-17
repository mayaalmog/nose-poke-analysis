"""
Comparative Nose-Poke Analysis: With Odor vs. Without Odor (Inner Sensor Only)
==============================================================================
Reads the extracted inner-sensor poke CSVs for both overnight dual-sensor runs
and produces two standalone comparison figures:
  1. Linear cumulative nose-pokes curve (With Odor vs. Without Odor) aligned by
     real clock time with Day/Night phase shading, top bar, and bottom brackets.
  2. Bar chart comparing total cumulative nose pokes (With Odor vs. Without Odor).
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np


BASE_DIR = Path(r"C:\Users\mayaa\.gemini\antigravity\scratch\nose_poke_analysis")
WITH_ODOR_CSV = (
    BASE_DIR
    / "two_mice_over_night_with_odor"
    / "two_mice_over_night_with_odor_inner_pokes.csv"
)
WITHOUT_ODOR_CSV = (
    BASE_DIR
    / "two_mice_over_night_without_odor"
    / "two_mice_over_night_without_odor_inner_pokes.csv"
)
OUT_DIR = BASE_DIR / "comparison_with_and_without_odor"

# Exact recording metadata from the two .DAT headers
WITH_ODOR_START_H = 17.0 + 7.0 / 60.0 + 14.0 / 3600.0      # 17:07:14
WITH_ODOR_DUR_H = 88132.1 / 3600.0                          # 24.4811 h

WITHOUT_ODOR_START_H = 17.0 + 39.0 / 60.0 + 10.0 / 3600.0  # 17:39:10
WITHOUT_ODOR_DUR_H = 88594.7 / 3600.0                       # 24.6096 h

# Artificial reverse Light/Dark cycle: Light = 22:00-10:00, Dark = 10:00-22:00
LIGHT_ON_H = 22.0
LIGHT_OFF_H = 10.0


def load_poke_hours(csv_path: Path) -> np.ndarray:
    with open(csv_path, "r", encoding="utf-8") as f:
        return np.array([float(r["start_hour"]) for r in csv.DictReader(f)], dtype=np.float64)


def format_clock(abs_hour: float) -> str:
    total_mins = int(round((abs_hour % 24.0) * 60)) % (24 * 60)
    return f"{total_mins // 60:02d}:{total_mins % 60:02d}"


def plot_cumulative_comparison(
    with_h: np.ndarray, without_h: np.ndarray, output_path: Path
) -> None:
    """
    Graph 1: Linear cumulative pokes comparison (With Odor vs. Without Odor),
    Inner Sensor only, aligned on a shared clock-time axis so 22:00 (Light ON)
    and 10:00 (Light OFF) match both recordings simultaneously.
    """
    # Anchor x = 0 at 17:00 on Day 1 so clock hour = 17.0 + x
    anchor_h = 17.0
    x_with_start = WITH_ODOR_START_H - anchor_h
    x_with_end = x_with_start + WITH_ODOR_DUR_H
    x_without_start = WITHOUT_ODOR_START_H - anchor_h
    x_without_end = x_without_start + WITHOUT_ODOR_DUR_H

    x_max = max(x_with_end, x_without_end)  # ~25.26 h (18:16 next day)

    # Phase boundaries relative to anchor_h = 17:00:
    # 17:00..22:00 -> [0.0, 5.0] Dark
    # 22:00..10:00 -> [5.0, 17.0] Light
    # 10:00..end   -> [17.0, x_max] Dark
    t_light_on = LIGHT_ON_H - anchor_h               # 5.0 (22:00)
    t_light_off = (LIGHT_OFF_H + 24.0) - anchor_h    # 17.0 (10:00)
    segments = [
        (0.0, t_light_on, "dark", "17:00–22:00"),
        (t_light_on, t_light_off, "light", "22:00–10:00"),
        (t_light_off, x_max, "dark", f"10:00–{format_clock(anchor_h + x_max)}"),
    ]

    plt.rcParams.update({"font.size": 11})
    fig, ax = plt.subplots(figsize=(11.2, 6.9), dpi=150)

    # Background shading for Dark phase
    for a, b, phase, _ in segments:
        if phase == "dark":
            ax.axvspan(a, b, color="#94a3b8", alpha=0.22, zorder=0)
    ax.axvline(t_light_on, color="#475569", linestyle=":", linewidth=1.1, alpha=0.75, zorder=2)
    ax.axvline(t_light_off, color="#475569", linestyle=":", linewidth=1.1, alpha=0.75, zorder=2)

    # Plot cumulative curves
    xw = np.concatenate(([x_with_start], x_with_start + with_h, [x_with_end]))
    yw = np.concatenate(([0], np.arange(1, len(with_h) + 1), [len(with_h)]))

    xwo = np.concatenate(([x_without_start], x_without_start + without_h, [x_without_end]))
    ywo = np.concatenate(([0], np.arange(1, len(without_h) + 1), [len(without_h)]))

    ax.step(
        xw,
        yw,
        where="post",
        color="#1f5a99",
        linewidth=2.5,
        label=f"With Odor ({len(with_h):,} pokes | start 17:07)",
        zorder=4,
    )
    ax.step(
        xwo,
        ywo,
        where="post",
        color="#d95f02",
        linewidth=2.5,
        label=f"Without Odor ({len(without_h):,} pokes | start 17:39)",
        zorder=5,
    )

    ymax = max(len(with_h), len(without_h)) * 1.24
    ax.set_xlim(0.0, x_max)
    ax.set_ylim(0, ymax)

    # Clean 2-hour clock ticks starting at 17:00
    tick_positions = np.arange(0.0, np.floor(x_max) + 0.1, 2.0)
    tick_labels = [format_clock(anchor_h + tp) for tp in tick_positions]
    ax.set_xticks(tick_positions)
    ax.set_xticklabels(tick_labels, fontsize=10)
    ax.set_xlabel("Clock Time (aligned to Light/Dark cycle)", fontsize=12, fontweight="bold", labelpad=60)
    ax.set_ylabel("Cumulative Number of Pokes (Inner Sensor)", fontsize=12, fontweight="bold")
    ax.set_title(
        "Cumulative Nose Pokes (Inner Sensor): With Odor vs. Without Odor",
        fontsize=13.2,
        fontweight="bold",
        pad=32,
    )

    # Top Light/Dark indicator bar
    bar_ax = ax.inset_axes([0.0, 1.015, 1.0, 0.065], transform=ax.transAxes)
    bar_ax.set_xlim(ax.get_xlim())
    bar_ax.set_ylim(0, 1)
    bar_ax.set_xticks([])
    bar_ax.set_yticks([])
    for sp in bar_ax.spines.values():
        sp.set_edgecolor("#334155")
        sp.set_linewidth(0.9)

    for a, b, phase, rng in segments:
        width = b - a
        if phase == "dark":
            bar_ax.axvspan(a, b, color="#2d3748", zorder=1)
            txt_color = "white"
            lbl = "Dark (10:00–22:00)" if width >= 7.0 else "Dark"
        else:
            bar_ax.axvspan(a, b, color="#fef9c3", zorder=1)
            txt_color = "#1e293b"
            lbl = "Light (22:00–10:00)"
        bar_ax.text(
            0.5 * (a + b),
            0.5,
            lbl,
            ha="center",
            va="center",
            fontsize=8.5,
            fontweight="bold",
            color=txt_color,
            zorder=2,
        )

    # Transition badges at top of plot
    for t_pos, tag in [(t_light_on, " 22:00 (Day / Light ON)"), (t_light_off, " 10:00 (Night / Light OFF)")]:
        ax.text(
            t_pos,
            0.985,
            tag,
            transform=ax.get_xaxis_transform(),
            ha="left",
            va="top",
            fontsize=8.0,
            fontweight="bold",
            color="#334155",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#cbd5e1", alpha=0.88),
            zorder=6,
        )

    # Bottom Night time / Day time brackets underneath the X-axis ticks
    trans = ax.get_xaxis_transform()
    y_top = -0.105
    y_bot = y_top - 0.032
    y_txt = y_bot - 0.018
    pad = 0.14
    for a, b, phase, rng in segments:
        xa, xb = a + pad, b - pad
        xm = 0.5 * (xa + xb)
        b_color = "#1e293b" if phase == "dark" else "#b45309"
        txt = f"Night time\n({rng})" if phase == "dark" else f"Day time\n({rng})"
        ax.plot(
            [xa, xa, xb, xb],
            [y_top, y_bot, y_bot, y_top],
            color=b_color,
            linewidth=2.0,
            solid_capstyle="round",
            solid_joinstyle="round",
            transform=trans,
            clip_on=False,
            zorder=6,
        )
        ax.plot(
            [xm, xm],
            [y_bot, y_bot - 0.012],
            color=b_color,
            linewidth=2.0,
            solid_capstyle="round",
            transform=trans,
            clip_on=False,
            zorder=6,
        )
        ax.text(
            xm,
            y_txt,
            txt,
            transform=trans,
            ha="center",
            va="top",
            fontsize=9.5,
            fontweight="bold",
            color=b_color,
            clip_on=False,
            zorder=6,
        )

    ax.grid(True, linestyle="--", alpha=0.45, zorder=1)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    handles, _ = ax.get_legend_handles_labels()
    handles.append(
        mpatches.Patch(facecolor="#94a3b8", alpha=0.35, edgecolor="#475569", label="Night time / Dark phase (shaded)")
    )
    ax.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(0.0, 0.90),
        frameon=True,
        facecolor="white",
        framealpha=0.93,
    )

    # End-of-curve summary box
    summary_text = (
        f"With Odor    : {len(with_h):,} pokes ({len(with_h)/WITH_ODOR_DUR_H:.1f} / h)\n"
        f"Without Odor : {len(without_h):,} pokes ({len(without_h)/WITHOUT_ODOR_DUR_H:.1f} / h)"
    )
    ax.text(
        0.98,
        0.05,
        summary_text,
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=9.5,
        family="monospace",
        bbox=dict(boxstyle="round,pad=0.45", facecolor="white", edgecolor="#b8c4d4", alpha=0.93),
        zorder=6,
    )

    fig.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight", pad_inches=0.2)
    plt.close(fig)


def plot_total_bar_comparison(
    with_h: np.ndarray, without_h: np.ndarray, output_path: Path
) -> None:
    """
    Graph 2: Standalone bar chart comparing total cumulative inner-sensor pokes
    between With Odor and Without Odor.
    """
    n_with = len(with_h)
    n_without = len(without_h)
    r_with = n_with / WITH_ODOR_DUR_H
    r_without = n_without / WITHOUT_ODOR_DUR_H
    diff = n_without - n_with
    pct_diff = 100.0 * diff / n_with if n_with > 0 else 0.0

    plt.rcParams.update({"font.size": 11})
    fig, ax = plt.subplots(figsize=(8.8, 5.8), dpi=150)

    x_pos = np.arange(2)
    counts = [n_with, n_without]
    x_labels = [
        f"With Odor\n(24.48 h recorded)",
        f"Without Odor\n(24.61 h recorded)",
    ]

    bars = ax.bar(
        x_pos,
        counts,
        width=0.46,
        color=["#1f5a99", "#d95f02"],
        edgecolor=["#12355b", "#8c3b00"],
        linewidth=1.4,
        zorder=3,
    )

    ymax = max(counts) * 1.26
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(0, ymax)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(x_labels, fontsize=11, fontweight="bold")
    ax.set_ylabel("Total Cumulative Number of Pokes (Inner Sensor)", fontsize=11.5, fontweight="bold")
    ax.set_title(
        "Total Cumulative Nose Pokes (Inner Sensor): With Odor vs. Without Odor",
        fontsize=12.6,
        fontweight="bold",
        pad=14,
    )

    for bar, cnt, rate, col in zip(bars, counts, [r_with, r_without], ["#12355b", "#8c3b00"]):
        ax.text(
            bar.get_x() + bar.get_width() / 2.0,
            cnt + ymax * 0.025,
            f"{cnt:,} pokes\n({rate:.1f} pokes / hour)",
            ha="center",
            va="bottom",
            fontsize=10.5,
            fontweight="bold",
            color=col,
        )

    ax.text(
        0.5,
        0.95,
        f"Difference: {diff:+,} pokes ({pct_diff:+.1f}% Without Odor vs. With Odor)",
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=9.5,
        fontweight="bold",
        color="#334155",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8fafc", edgecolor="#cbd5e1"),
    )

    ax.grid(True, axis="y", linestyle="--", alpha=0.45, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight", pad_inches=0.2)
    plt.close(fig)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with_h = load_poke_hours(WITH_ODOR_CSV)
    without_h = load_poke_hours(WITHOUT_ODOR_CSV)

    g1 = OUT_DIR / "comparison_graph1_cumulative_with_vs_without_odor.png"
    g2 = OUT_DIR / "comparison_graph2_total_pokes_bar_with_vs_without_odor.png"

    plot_cumulative_comparison(with_h, without_h, g1)
    plot_total_bar_comparison(with_h, without_h, g2)

    print(f"With Odor    : {len(with_h):,} pokes ({len(with_h)/WITH_ODOR_DUR_H:.2f} pokes/h)")
    print(f"Without Odor : {len(without_h):,} pokes ({len(without_h)/WITHOUT_ODOR_DUR_H:.2f} pokes/h)")
    print(f"Saved Graph 1: {g1}")
    print(f"Saved Graph 2: {g2}")


if __name__ == "__main__":
    main()
