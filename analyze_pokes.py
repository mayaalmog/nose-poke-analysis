"""
Mouse Nose-Poke Analysis for LabVIEW / NI-DAQ .DAT Recordings
=============================================================
Extracts analog sensor data from a .DAT (or .zip containing a .DAT) file,
detects nose-poke events, exports them to CSV, and generates six plots:
  1. Cumulative nose pokes over the entire recording (X: time in hours, Y: cumulative pokes).
  2. Average poke rate across three 100-second windows: Start, Middle, and End.
  3. Average poke rate across three 1-hour windows: First Hour, Middle Hour, and Last Hour.
  4. Average poke rate across three 2-hour windows: First 2 Hours, Middle 2 Hours, and Last 2 Hours.
  5. Nose pokes per individual hour bin (0-1, 1-2, ..., N-1 to N).
  6. Comparison across recording thirds (First Third, Middle Third, Last Third).

Binary .DAT format (decoded from lab recordings):
  - Header (12 bytes): 3 big-endian float32 values (>3f):
      [0] sampling_rate_hz  (e.g., 1000.0 Hz)
      [1] chunk_size        (e.g., 100.0 samples)
      [2] channel_or_param  (e.g., 6.0)
  - Payload: big-endian float64 (>f8) analog voltage samples (1 channel).
"""

from __future__ import annotations

import argparse
import csv
import struct
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

import matplotlib.pyplot as plt
import numpy as np


HEADER_BYTES = 12
HEADER_FMT = ">3f"
SAMPLE_DTYPE = np.dtype(">f8")


@dataclass
class RecordingMeta:
    source_name: str
    sampling_rate_hz: float
    chunk_size: float
    channel_param: float
    total_samples: int
    duration_sec: float
    baseline_v: float
    noise_sigma_v: float
    threshold_v: float


@dataclass
class PokeEvent:
    index: int
    start_sample: int
    end_sample: int
    start_sec: float
    end_sec: float
    duration_ms: float
    peak_v: float


def _iter_chunks(
    input_path: Path, samples_per_chunk: int = 1_000_000
) -> tuple[str, tuple[float, float, float], int, Iterator[np.ndarray]]:
    """
    Open a .DAT file or a .zip archive containing a .DAT file and yield
    contiguous 1-D numpy float64 chunks without loading the full file into RAM.
    """
    suffix = input_path.suffix.lower()

    if suffix == ".zip":
        zf = zipfile.ZipFile(input_path, "r")
        dat_entries = [i for i in zf.infolist() if i.filename.lower().endswith(".dat")]
        if not dat_entries:
            zf.close()
            raise ValueError(f"No .DAT file found inside {input_path}")
        entry = dat_entries[0]
        total_samples = (entry.file_size - HEADER_BYTES) // SAMPLE_DTYPE.itemsize
        stream = zf.open(entry, "r")
        header = struct.unpack(HEADER_FMT, stream.read(HEADER_BYTES))

        def gen() -> Iterator[np.ndarray]:
            try:
                chunk_bytes = samples_per_chunk * SAMPLE_DTYPE.itemsize
                while True:
                    raw = stream.read(chunk_bytes)
                    if not raw:
                        break
                    n = len(raw) // SAMPLE_DTYPE.itemsize
                    if n == 0:
                        break
                    yield np.frombuffer(
                        raw[: n * SAMPLE_DTYPE.itemsize], dtype=SAMPLE_DTYPE
                    ).astype(np.float64, copy=False)
            finally:
                stream.close()
                zf.close()

        return entry.filename, header, total_samples, gen()

    # Raw .DAT file: use memory-mapping for fast, low-RAM sequential access
    file_size = input_path.stat().st_size
    if file_size < HEADER_BYTES:
        raise ValueError(f"File too small to contain header: {input_path}")
    with open(input_path, "rb") as f:
        header = struct.unpack(HEADER_FMT, f.read(HEADER_BYTES))
    total_samples = (file_size - HEADER_BYTES) // SAMPLE_DTYPE.itemsize

    def gen_dat() -> Iterator[np.ndarray]:
        mm = np.memmap(
            input_path,
            dtype=SAMPLE_DTYPE,
            mode="r",
            offset=HEADER_BYTES,
            shape=(total_samples,),
        )
        try:
            for start in range(0, total_samples, samples_per_chunk):
                end = min(start + samples_per_chunk, total_samples)
                yield np.asarray(mm[start:end], dtype=np.float64)
        finally:
            del mm

    return input_path.name, header, total_samples, gen_dat()


def estimate_baseline(input_path: Path) -> tuple[float, float]:
    """
    Estimate baseline voltage (median) and robust noise std (MAD * 1.4826)
    by striding across the recording.
    """
    _, _, _, chunks = _iter_chunks(input_path, samples_per_chunk=2_000_000)
    samples = []
    for chunk in chunks:
        samples.append(chunk[::500])
    sub = np.concatenate(samples)
    baseline = float(np.median(sub))
    mad = float(np.median(np.abs(sub - baseline)))
    sigma = max(1.4826 * mad, 1e-4)
    return baseline, sigma


def extract_pokes(
    input_path: Path,
    threshold_offset_v: float = 0.15,
    absolute_threshold_v: float | None = None,
    min_duration_ms: float = 5.0,
    min_inter_poke_ms: float = 0.0,
) -> tuple[RecordingMeta, list[PokeEvent]]:
    """
    Parse the .DAT (or .zip) recording and detect all nose-poke events.

    Parameters
    ----------
    input_path : Path
        Path to .DAT or .zip file.
    threshold_offset_v : float
        Voltage rise above baseline required to count as a beam break (default 0.15 V).
    absolute_threshold_v : float | None
        Optional explicit voltage threshold; overrides baseline + threshold_offset_v.
    min_duration_ms : float
        Minimum pulse duration in milliseconds to reject single-sample ADC glitches.
    min_inter_poke_ms : float
        Optional debounce: pulses separated by less than this gap (ms) are merged
        into a single poke event (0.0 disables merging).
    """
    baseline_v, noise_sigma_v = estimate_baseline(input_path)
    threshold_v = (
        absolute_threshold_v
        if absolute_threshold_v is not None
        else baseline_v + threshold_offset_v
    )

    source_name, header, total_samples, chunks = _iter_chunks(input_path)
    fs, chunk_size, channel_param = header
    duration_sec = total_samples / fs
    min_duration_samples = max(1, int(round(min_duration_ms * fs / 1000.0)))

    raw_events: list[tuple[int, int, float]] = []
    in_event = False
    event_start = 0
    event_peak = -np.inf
    offset = 0

    for chunk in chunks:
        above = chunk > threshold_v
        # Fast path: chunk has no threshold crossings and we are not mid-event
        if not in_event and not np.any(above):
            offset += len(chunk)
            continue

        # Find rising and falling transitions inside this chunk
        padded = np.empty(len(above) + 1, dtype=np.int8)
        padded[0] = 1 if in_event else 0
        padded[1:] = above.view(np.int8)

        diffs = np.diff(padded)
        rises = np.flatnonzero(diffs == 1)
        falls = np.flatnonzero(diffs == -1)

        r_idx = 0
        f_idx = 0
        if in_event:
            if f_idx < len(falls):
                end_local = int(falls[f_idx])
                if end_local > 0:
                    event_peak = max(event_peak, float(np.max(chunk[:end_local])))
                raw_events.append((event_start, offset + end_local - 1, event_peak))
                in_event = False
                f_idx += 1
            else:
                event_peak = max(event_peak, float(np.max(chunk)))
                offset += len(chunk)
                continue

        while r_idx < len(rises):
            s_local = int(rises[r_idx])
            r_idx += 1
            if f_idx < len(falls):
                e_local = int(falls[f_idx])
                f_idx += 1
                peak = float(np.max(chunk[s_local:e_local]))
                raw_events.append((offset + s_local, offset + e_local - 1, peak))
            else:
                in_event = True
                event_start = offset + s_local
                event_peak = float(np.max(chunk[s_local:]))
                break

        offset += len(chunk)

    if in_event:
        raw_events.append((event_start, offset - 1, event_peak))

    # Filter short glitches
    filtered = [
        (s, e, pk)
        for (s, e, pk) in raw_events
        if (e - s + 1) >= min_duration_samples
    ]

    # Optional inter-poke debounce merging
    if min_inter_poke_ms > 0 and filtered:
        min_gap_samples = int(round(min_inter_poke_ms * fs / 1000.0))
        merged: list[tuple[int, int, float]] = [filtered[0]]
        for s, e, pk in filtered[1:]:
            prev_s, prev_e, prev_pk = merged[-1]
            if (s - prev_e) < min_gap_samples:
                merged[-1] = (prev_s, e, max(prev_pk, pk))
            else:
                merged.append((s, e, pk))
        filtered = merged

    pokes = [
        PokeEvent(
            index=i + 1,
            start_sample=s,
            end_sample=e,
            start_sec=s / fs,
            end_sec=e / fs,
            duration_ms=(e - s + 1) * 1000.0 / fs,
            peak_v=pk,
        )
        for i, (s, e, pk) in enumerate(filtered)
    ]

    meta = RecordingMeta(
        source_name=source_name,
        sampling_rate_hz=fs,
        chunk_size=chunk_size,
        channel_param=channel_param,
        total_samples=total_samples,
        duration_sec=duration_sec,
        baseline_v=baseline_v,
        noise_sigma_v=noise_sigma_v,
        threshold_v=threshold_v,
    )
    return meta, pokes


def save_pokes_csv(pokes: list[PokeEvent], csv_path: Path) -> None:
    """Export detected nose-poke events to a CSV file."""
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "poke_index",
                "start_sample",
                "end_sample",
                "start_sec",
                "start_min",
                "start_hour",
                "end_sec",
                "duration_ms",
                "peak_voltage_v",
            ]
        )
        for p in pokes:
            writer.writerow(
                [
                    p.index,
                    p.start_sample,
                    p.end_sample,
                    f"{p.start_sec:.4f}",
                    f"{p.start_sec / 60.0:.4f}",
                    f"{p.start_sec / 3600.0:.6f}",
                    f"{p.end_sec:.4f}",
                    f"{p.duration_ms:.2f}",
                    f"{p.peak_v:.4f}",
                ]
            )


def plot_cumulative_pokes(
    meta: RecordingMeta, pokes: list[PokeEvent], output_path: Path
) -> None:
    """
    Graph 1: Cumulative number of nose pokes over the full recording.
    X-axis: Time (hours)
    Y-axis: Cumulative number of pokes
    """
    total_hours = meta.duration_sec / 3600.0
    poke_hours = [p.start_sec / 3600.0 for p in pokes]

    # Build exact step curve starting at t=0 and extending to total_hours
    x_vals = [0.0] + poke_hours + [total_hours]
    y_vals = [0] + list(range(1, len(pokes) + 1)) + [len(pokes)]

    plt.rcParams.update({"font.size": 11})
    fig, ax = plt.subplots(figsize=(10, 5.5), dpi=150)

    ax.step(x_vals, y_vals, where="post", color="#1f5a99", linewidth=2.2, label="Cumulative pokes")
    if poke_hours:
        ax.scatter(
            poke_hours,
            list(range(1, len(pokes) + 1)),
            color="#d95f02",
            s=18,
            zorder=4,
            alpha=0.85,
            label="Detected poke",
        )

    ax.set_xlim(0, total_hours)
    ax.set_ylim(0, max(len(pokes) * 1.25, 5))
    ax.set_xlabel("Time (hours)", fontsize=12, fontweight="bold")
    ax.set_ylabel("Cumulative Number of Pokes", fontsize=12, fontweight="bold")
    ax.set_title(
        f"Cumulative Nose Pokes Over Time — {meta.source_name}",
        fontsize=13,
        fontweight="bold",
        pad=12,
    )

    ax.grid(True, linestyle="--", alpha=0.45)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    summary_text = (
        f"Total duration: {total_hours:.2f} h ({meta.duration_sec:,.1f} s)\n"
        f"Total pokes: {len(pokes)}\n"
        f"Threshold: {meta.threshold_v:.3f} V (baseline {meta.baseline_v:.3f} V)"
    )
    ax.text(
        0.98,
        0.06,
        summary_text,
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=9.5,
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#f4f6f9", edgecolor="#b8c4d4"),
    )

    ax.legend(loc="upper right", frameon=True)
    fig.tight_layout()
    fig.savefig(output_path, dpi=150)
    plt.close(fig)


def compute_window_stats(
    meta: RecordingMeta,
    pokes: list[PokeEvent],
    window_sec: float = 100.0,
    unit_mode: str = "sec",
) -> list[dict]:
    """
    Compute poke counts and average frequency in three windows of length `window_sec`:
      - Start:  [0, window_sec]
      - Middle: [T/2 - window_sec/2, T/2 + window_sec/2]
      - End:    [T - window_sec, T]
    """
    T = meta.duration_sec
    if T < window_sec:
        raise ValueError(
            f"Recording duration ({T:.1f}s) is shorter than window ({window_sec:.1f}s)."
        )

    mid_start = (T - window_sec) / 2.0
    if unit_mode == "hour":
        win_hr = window_sec / 3600.0
        hr_str = "Hour" if abs(win_hr - 1.0) < 1e-9 else f"{win_hr:g} Hours"
        windows = [
            (f"First {hr_str}", 0.0, window_sec),
            (f"Middle {hr_str}", mid_start, mid_start + window_sec),
            (f"Last {hr_str}", T - window_sec, T),
        ]
    else:
        windows = [
            (f"Start\n(First {window_sec:g} s)", 0.0, window_sec),
            (f"Middle\n(Middle {window_sec:g} s)", mid_start, mid_start + window_sec),
            (f"End\n(Last {window_sec:g} s)", T - window_sec, T),
        ]

    poke_times = np.array([p.start_sec for p in pokes], dtype=np.float64)
    results = []
    for label, w_start, w_end in windows:
        if len(poke_times) == 0:
            count = 0
        else:
            # Include right endpoint on the final window
            if w_end == T:
                count = int(np.sum((poke_times >= w_start) & (poke_times <= w_end)))
            else:
                count = int(np.sum((poke_times >= w_start) & (poke_times < w_end)))
        results.append(
            {
                "label": label,
                "start_sec": w_start,
                "end_sec": w_end,
                "start_hour": w_start / 3600.0,
                "end_hour": w_end / 3600.0,
                "center_hour": ((w_start + w_end) / 2.0) / 3600.0,
                "pokes_per_window": count,
                "pokes_per_sec": count / window_sec,
                "pokes_per_min": count / (window_sec / 60.0),
                "pokes_per_hour": count / (window_sec / 3600.0),
            }
        )
    return results


def plot_window_poke_rate(
    meta: RecordingMeta,
    window_stats: list[dict],
    window_sec: float,
    output_path: Path,
    unit_mode: str = "sec",
) -> None:
    """
    Plot average poke rate across Start, Middle, and End windows.
    Supports both second-scale windows (e.g. 100 s) and hour-scale windows (e.g. 1 h).
    """
    x_positions = np.arange(len(window_stats))

    if unit_mode == "hour":
        win_hr = window_sec / 3600.0
        values = [w["pokes_per_hour"] for w in window_stats]
        x_labels = [
            f"{w['label']}\n({w['start_hour']:.2f}–{w['end_hour']:.2f} h)"
            for w in window_stats
        ]
        y_label = "Average Poke Rate (pokes / hour)"
        title = (
            f"Average Nose-Poke Rate: First, Middle & Last Hour — {meta.source_name}"
            if abs(win_hr - 1.0) < 1e-9
            else f"Average Nose-Poke Rate: First, Middle & Last {win_hr:g} Hours — {meta.source_name}"
        )
        colors = ["#3b6fb6", "#6baed6", "#9ecae1"]
    else:
        values = [w["pokes_per_window"] for w in window_stats]
        x_labels = [
            f"{w['label']}\n({w['center_hour']:.2f} h | {w['start_sec']:,.0f}–{w['end_sec']:,.0f} s)"
            for w in window_stats
        ]
        y_label = f"Average Poke Rate (pokes / {window_sec:.0f} s)"
        title = f"Average Nose-Poke Rate in {window_sec:.0f}-Second Windows — {meta.source_name}"
        colors = ["#2b8cbe", "#7bccc4", "#a8ddb5"]

    plt.rcParams.update({"font.size": 11})
    fig, ax = plt.subplots(figsize=(9, 5.5), dpi=150)

    bars = ax.bar(
        x_positions,
        values,
        width=0.52,
        color=colors,
        edgecolor="#1b4965",
        linewidth=1.3,
        zorder=3,
    )

    # Trend line connecting the three time windows
    ax.plot(
        x_positions,
        values,
        color="#d95f02",
        marker="o",
        linewidth=1.8,
        markersize=7,
        zorder=4,
        label="Mean rate trend",
    )

    ymax = max(max(values) * 1.35, 2.0)
    ax.set_ylim(0, ymax)
    ax.set_xticks(x_positions)
    ax.set_xticklabels(x_labels, fontsize=10)
    ax.set_xlabel("Time Period (Elapsed Recording Time)", fontsize=12, fontweight="bold", labelpad=8)
    ax.set_ylabel(y_label, fontsize=12, fontweight="bold")
    ax.set_title(title, fontsize=13, fontweight="bold", pad=12)

    for bar, w in zip(bars, window_stats):
        h = bar.get_height()
        unit = "poke" if w["pokes_per_window"] == 1 else "pokes"
        if unit_mode == "hour":
            win_hr = window_sec / 3600.0
            if abs(win_hr - 1.0) < 1e-9:
                label_text = (
                    f"{w['pokes_per_window']} {unit} / hour\n"
                    f"({w['pokes_per_min']:.3f} / min)"
                )
            else:
                label_text = (
                    f"{w['pokes_per_hour']:.1f} pokes / hour\n"
                    f"({w['pokes_per_window']} {unit} in {win_hr:g} h)"
                )
        else:
            label_text = (
                f"{w['pokes_per_window']} {unit} / {window_sec:.0f} s\n"
                f"({w['pokes_per_sec']:.3f} Hz)"
            )
        ax.text(
            bar.get_x() + bar.get_width() / 2.0,
            h + ymax * 0.04,
            label_text,
            ha="center",
            va="bottom",
            fontsize=10,
            fontweight="bold",
            color="#1b263b",
            zorder=5,
            bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="none", alpha=0.85),
        )

    ax.grid(True, axis="y", linestyle="--", alpha=0.45, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper right", frameon=True)

    fig.tight_layout()
    fig.savefig(output_path, dpi=150)
    plt.close(fig)


def plot_hourly_bins(
    meta: RecordingMeta, pokes: list[PokeEvent], output_path: Path
) -> list[tuple[int, int, int]]:
    """
    Graph 5: Number of nose pokes in each individual 1-hour bin (0-1, 1-2, ..., N-1 to N).
    Returns list of (start_hour, end_hour, poke_count).
    """
    total_hours = meta.duration_sec / 3600.0
    n_bins = max(1, int(np.ceil(total_hours)))
    poke_hours = np.array([p.start_sec / 3600.0 for p in pokes], dtype=np.float64)

    counts = []
    for h in range(n_bins):
        if len(poke_hours) == 0:
            c = 0
        elif h == n_bins - 1:
            c = int(np.sum((poke_hours >= h) & (poke_hours <= total_hours)))
        else:
            c = int(np.sum((poke_hours >= h) & (poke_hours < h + 1)))
        counts.append((h, h + 1, c))

    x_pos = np.arange(n_bins)
    y_vals = [c for (_, _, c) in counts]
    x_labels = [f"{h}–{h+1}" for (h, _, _) in counts]
    last_bin_mins = (total_hours - (n_bins - 1)) * 60.0
    partial_last = abs(last_bin_mins - 60.0) > 0.5
    if partial_last:
        x_labels[-1] = f"{n_bins-1}–{n_bins}*"

    plt.rcParams.update({"font.size": 10.5})
    fig, ax = plt.subplots(figsize=(max(10.5, n_bins * 0.52), 5.5), dpi=150)

    bar_colors = ["#1f5a99" if v > 0 else "#d0dce8" for v in y_vals]
    bars = ax.bar(
        x_pos,
        y_vals,
        width=0.72,
        color=bar_colors,
        edgecolor="#1b3a5c",
        linewidth=1.0,
        zorder=3,
    )

    ymax = max(max(y_vals) * 1.22, 5)
    ax.set_ylim(0, ymax)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(x_labels, rotation=45, ha="right", fontsize=9.5)
    ax.set_xlabel("Hour Bin (hours from recording start)", fontsize=12, fontweight="bold", labelpad=6)
    ax.set_ylabel("Number of Pokes", fontsize=12, fontweight="bold")
    ax.set_title(
        f"Nose Pokes Per Individual Hour — {meta.source_name}",
        fontsize=13,
        fontweight="bold",
        pad=12,
    )

    for bar, v in zip(bars, y_vals):
        if v > 0:
            ax.text(
                bar.get_x() + bar.get_width() / 2.0,
                v + ymax * 0.02,
                str(v),
                ha="center",
                va="bottom",
                fontsize=9.5,
                fontweight="bold",
                color="#1b263b",
            )

    if partial_last:
        ax.text(
            0.99,
            0.95,
            f"* Final bin ({n_bins-1}–{n_bins} h) covers {last_bin_mins:.1f} min (total {total_hours:.2f} h)",
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=9,
            color="#4a5568",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#f4f6f9", edgecolor="#cbd5e0"),
        )

    ax.grid(True, axis="y", linestyle="--", alpha=0.45, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()
    fig.savefig(output_path, dpi=150)
    plt.close(fig)
    return counts


def compute_thirds_stats(meta: RecordingMeta, pokes: list[PokeEvent]) -> list[dict]:
    """
    Split the recording into three equal thirds (First, Middle, Last Third)
    and compute total pokes, percentage of total, and average pokes/hour.
    """
    T = meta.duration_sec
    third_sec = T / 3.0
    third_hr = third_sec / 3600.0
    poke_times = np.array([p.start_sec for p in pokes], dtype=np.float64)
    total_pokes = len(pokes)

    bounds = [
        ("First Third", 0.0, third_sec),
        ("Middle Third", third_sec, 2.0 * third_sec),
        ("Last Third", 2.0 * third_sec, T),
    ]
    results = []
    for idx, (label, s, e) in enumerate(bounds):
        if len(poke_times) == 0:
            c = 0
        elif idx == 2:
            c = int(np.sum((poke_times >= s) & (poke_times <= e)))
        else:
            c = int(np.sum((poke_times >= s) & (poke_times < e)))
        results.append(
            {
                "label": label,
                "start_hour": s / 3600.0,
                "end_hour": e / 3600.0,
                "duration_hour": third_hr,
                "total_pokes": c,
                "pokes_per_hour": c / third_hr if third_hr > 0 else 0.0,
                "pct_of_total": (100.0 * c / total_pokes) if total_pokes > 0 else 0.0,
            }
        )
    return results


def plot_thirds_comparison(
    meta: RecordingMeta, thirds_stats: list[dict], output_path: Path
) -> None:
    """
    Graph 6: Comparison across the three equal thirds of the recording.
    Y-axis: Average poke rate (pokes / hour), with total pokes and % annotated.
    """
    x_positions = np.arange(len(thirds_stats))
    rates = [t["pokes_per_hour"] for t in thirds_stats]
    x_labels = [
        f"{t['label']}\n({t['start_hour']:.2f}–{t['end_hour']:.2f} h)"
        for t in thirds_stats
    ]

    plt.rcParams.update({"font.size": 11})
    fig, ax = plt.subplots(figsize=(9, 5.5), dpi=150)

    colors = ["#2c7fb8", "#7fcdbb", "#edf8b1"]
    bars = ax.bar(
        x_positions,
        rates,
        width=0.52,
        color=colors,
        edgecolor="#1b4965",
        linewidth=1.3,
        zorder=3,
    )

    ax.plot(
        x_positions,
        rates,
        color="#d95f02",
        marker="o",
        linewidth=1.8,
        markersize=7,
        zorder=4,
        label="Mean rate trend",
    )

    ymax = max(max(rates) * 1.35, 2.0)
    ax.set_ylim(0, ymax)
    ax.set_xticks(x_positions)
    ax.set_xticklabels(x_labels, fontsize=10)
    ax.set_xlabel(
        f"Recording Third ({thirds_stats[0]['duration_hour']:.2f} h per third)",
        fontsize=12,
        fontweight="bold",
        labelpad=8,
    )
    ax.set_ylabel("Average Poke Rate (pokes / hour)", fontsize=12, fontweight="bold")
    ax.set_title(
        f"Nose-Poke Comparison by Recording Thirds — {meta.source_name}",
        fontsize=13,
        fontweight="bold",
        pad=12,
    )

    for bar, t in zip(bars, thirds_stats):
        h = bar.get_height()
        unit = "poke" if t["total_pokes"] == 1 else "pokes"
        ax.text(
            bar.get_x() + bar.get_width() / 2.0,
            h + ymax * 0.04,
            f"{t['pokes_per_hour']:.2f} pokes / hour\n({t['total_pokes']} {unit} | {t['pct_of_total']:.1f}%)",
            ha="center",
            va="bottom",
            fontsize=10,
            fontweight="bold",
            color="#1b263b",
            zorder=5,
            bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="none", alpha=0.85),
        )

    ax.grid(True, axis="y", linestyle="--", alpha=0.45, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper right", frameon=True)

    fig.tight_layout()
    fig.savefig(output_path, dpi=150)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Extract nose-poke events from a lab .DAT (or .zip) file and plot results."
    )
    parser.add_argument(
        "input_file",
        type=Path,
        help="Path to the .DAT file or .zip archive containing the .DAT file.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Output directory for CSV and plots (defaults to the input file's directory).",
    )
    parser.add_argument(
        "--threshold-offset",
        type=float,
        default=0.15,
        help="Voltage rise above baseline (in Volts) to detect a poke (default: 0.15 V).",
    )
    parser.add_argument(
        "--min-duration-ms",
        type=float,
        default=5.0,
        help="Minimum pulse duration in ms to ignore single-sample noise (default: 5.0 ms).",
    )
    parser.add_argument(
        "--min-inter-poke-ms",
        type=float,
        default=0.0,
        help="Optional debounce: merge pulses closer than this gap in ms (default: 0.0 ms).",
    )
    parser.add_argument(
        "--window-sec",
        type=float,
        default=100.0,
        help="Window length in seconds for Graph 2 (default: 100.0 s).",
    )
    parser.add_argument(
        "--label",
        type=str,
        default=None,
        help="Optional custom label for output filenames and plot titles (defaults to input filename).",
    )
    args = parser.parse_args()

    out_dir = args.out_dir or args.input_file.parent
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"Reading: {args.input_file}")
    meta, pokes = extract_pokes(
        input_path=args.input_file,
        threshold_offset_v=args.threshold_offset,
        min_duration_ms=args.min_duration_ms,
        min_inter_poke_ms=args.min_inter_poke_ms,
    )
    if args.label:
        meta.source_name = args.label

    print("\n=== Recording Summary ===")
    print(f"Source file      : {meta.source_name}")
    print(f"Sampling rate    : {meta.sampling_rate_hz:.1f} Hz")
    print(f"Header params    : chunk_size={meta.chunk_size:.1f}, channel/param={meta.channel_param:.1f}")
    print(f"Total samples    : {meta.total_samples:,}")
    print(f"Total duration   : {meta.duration_sec:,.1f} s ({meta.duration_sec / 3600.0:.2f} hours)")
    print(f"Baseline voltage : {meta.baseline_v:.4f} V (robust noise sigma: {meta.noise_sigma_v:.5f} V)")
    print(f"Detection thresh : {meta.threshold_v:.4f} V")
    print(f"Detected pokes   : {len(pokes)}")

    if pokes:
        print(
            f"First poke at    : {pokes[0].start_sec:.2f} s ({pokes[0].start_sec / 3600.0:.4f} h), "
            f"duration = {pokes[0].duration_ms:.1f} ms"
        )
        print(
            f"Last poke at     : {pokes[-1].start_sec:.2f} s ({pokes[-1].start_sec / 3600.0:.4f} h), "
            f"duration = {pokes[-1].duration_ms:.1f} ms"
        )

    stem = Path(meta.source_name).stem
    csv_path = out_dir / f"{stem}_pokes.csv"
    graph1_path = out_dir / f"{stem}_graph1_cumulative_pokes.png"
    graph2_path = out_dir / f"{stem}_graph2_window_poke_rate.png"
    graph3_path = out_dir / f"{stem}_graph3_hourly_window_poke_rate.png"
    graph4_path = out_dir / f"{stem}_graph4_two_hour_window_poke_rate.png"
    graph5_path = out_dir / f"{stem}_graph5_hourly_bins.png"
    graph6_path = out_dir / f"{stem}_graph6_thirds_comparison.png"

    save_pokes_csv(pokes, csv_path)
    plot_cumulative_pokes(meta, pokes, graph1_path)
    window_stats = compute_window_stats(meta, pokes, window_sec=args.window_sec, unit_mode="sec")
    plot_window_poke_rate(meta, window_stats, args.window_sec, graph2_path, unit_mode="sec")

    print(f"\n=== {args.window_sec:.0f}-Second Window Rates ===")
    for w in window_stats:
        clean_label = w["label"].replace("\n", " ")
        print(
            f"  {clean_label:24s} [{w['start_sec']:8.1f}s - {w['end_sec']:8.1f}s]: "
            f"{w['pokes_per_window']:3d} pokes / {args.window_sec:.0f}s "
            f"({w['pokes_per_sec']:.4f} pokes/s)"
        )

    hourly_saved = False
    if meta.duration_sec >= 3600.0:
        hourly_stats = compute_window_stats(meta, pokes, window_sec=3600.0, unit_mode="hour")
        plot_window_poke_rate(meta, hourly_stats, 3600.0, graph3_path, unit_mode="hour")
        hourly_saved = True
        print("\n=== 1-Hour Window Rates (First, Middle, Last Hour) ===")
        for w in hourly_stats:
            clean_label = w["label"].replace("\n", " ")
            print(
                f"  {clean_label:24s} [{w['start_hour']:5.2f}h - {w['end_hour']:5.2f}h]: "
                f"{w['pokes_per_window']:3d} pokes / hour "
                f"({w['pokes_per_min']:.4f} pokes/min)"
            )
    else:
        print("\nSkipping 1-hour window plot (recording is shorter than 1 hour).")

    two_hour_saved = False
    if meta.duration_sec >= 7200.0:
        two_hour_stats = compute_window_stats(meta, pokes, window_sec=7200.0, unit_mode="hour")
        plot_window_poke_rate(meta, two_hour_stats, 7200.0, graph4_path, unit_mode="hour")
        two_hour_saved = True
        print("\n=== 2-Hour Window Rates (First, Middle, Last 2 Hours) ===")
        for w in two_hour_stats:
            clean_label = w["label"].replace("\n", " ")
            print(
                f"  {clean_label:24s} [{w['start_hour']:5.2f}h - {w['end_hour']:5.2f}h]: "
                f"{w['pokes_per_hour']:5.2f} pokes / hour ({w['pokes_per_window']} pokes in 2h)"
            )
    else:
        print("\nSkipping 2-hour window plot (recording is shorter than 2 hours).")

    bin_counts = plot_hourly_bins(meta, pokes, graph5_path)
    non_zero_bins = [(h0, h1, c) for (h0, h1, c) in bin_counts if c > 0]
    print(f"\n=== Individual Hourly Bins (total {len(bin_counts)} bins) ===")
    if non_zero_bins:
        for h0, h1, c in non_zero_bins:
            print(f"  Hour {h0:2d}-{h1:2d}: {c} pokes")
        print(f"  (All other {len(bin_counts) - len(non_zero_bins)} hour bins: 0 pokes)")
    else:
        print("  All hour bins: 0 pokes")

    thirds_stats = compute_thirds_stats(meta, pokes)
    plot_thirds_comparison(meta, thirds_stats, graph6_path)
    print("\n=== Recording Thirds Comparison ===")
    for t in thirds_stats:
        print(
            f"  {t['label']:14s} [{t['start_hour']:5.2f}h - {t['end_hour']:5.2f}h]: "
            f"{t['pokes_per_hour']:5.2f} pokes / hour "
            f"({t['total_pokes']:3d} pokes | {t['pct_of_total']:5.1f}%)"
        )

    print("\nSaved outputs:")
    print(f"  CSV    : {csv_path}")
    print(f"  Graph 1: {graph1_path}")
    print(f"  Graph 2: {graph2_path}")
    if hourly_saved:
        print(f"  Graph 3: {graph3_path}")
    if two_hour_saved:
        print(f"  Graph 4: {graph4_path}")
    print(f"  Graph 5: {graph5_path}")
    print(f"  Graph 6: {graph6_path}")


if __name__ == "__main__":
    main()
