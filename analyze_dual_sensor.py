"""
Dual-Sensor Mouse Nose-Poke Analysis for 2-Channel LabVIEW / NI-DAQ .DAT Files
==============================================================================
Extracts 2-channel sample-interleaved analog sensor data from a .DAT file
(or .zip containing a .DAT file):
  - Channel 0: Inner sensor (white trace in LabVIEW UI)
  - Channel 1: Outer sensor (red trace in LabVIEW UI)

Features:
  - Vectorized Schmitt-trigger (hysteresis) detection to suppress edge chatter
    and moderate baseline drift/bedding shifts.
  - Automatic filtering of "crazy" outer-sensor artifacts (long outer-high
    excursions occurring while the inner sensor stays at baseline).
  - Counts confirmed dual-sensor pokes as inner pokes during which the outer
    sensor is also validly triggered (avoiding over-counting rapid red-trace
    jitter within a single poke).
  - Exports CSV tables and generates two cumulative nose-poke plots (X in hours):
      1. Inner sensor cumulative pokes.
      2. Confirmed both-sensors (Inner AND Outer) cumulative pokes.

Binary .DAT format:
  - Header (12 bytes): 3 big-endian float32 values (>3f):
      [0] sampling_rate_hz  (e.g., 1000.0 Hz)
      [1] chunk_size        (e.g., 100.0 samples)
      [2] num_channels      (e.g., 2.0)
  - Payload: sample-interleaved big-endian float64 (>f8) shaped (n_frames, num_channels).
"""

from __future__ import annotations

import argparse
import csv
import re
import struct
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np


HEADER_BYTES = 12
HEADER_FMT = ">3f"
SAMPLE_DTYPE = np.dtype(">f8")


@dataclass
class DualRecordingMeta:
    source_name: str
    sampling_rate_hz: float
    chunk_size: float
    num_channels: int
    total_frames: int
    duration_sec: float
    inner_baseline_v: float
    inner_lo_v: float
    inner_hi_v: float
    outer_baseline_v: float
    outer_lo_v: float
    outer_hi_v: float
    raw_outer_events: int
    rejected_crazy_outer_events: int


@dataclass
class DualPokeEvent:
    index: int
    start_sample: int
    end_sample: int
    start_sec: float
    end_sec: float
    duration_ms: float
    inner_peak_v: float
    both_sensors: bool
    outer_overlap_ms: float
    outer_subpulses: int
    outer_peak_v: float | None


def _iter_dual_chunks(
    input_path: Path, frames_per_chunk: int = 1_000_000
) -> tuple[str, tuple[float, float, float], int, Iterator[np.ndarray]]:
    """
    Yield 2-D float64 chunks of shape (n_frames, num_channels) from a .DAT or .zip file.
    """
    suffix = input_path.suffix.lower()

    if suffix == ".zip":
        zf = zipfile.ZipFile(input_path, "r")
        dat_entries = [i for i in zf.infolist() if i.filename.lower().endswith(".dat")]
        if not dat_entries:
            zf.close()
            raise ValueError(f"No .DAT file found inside {input_path}")
        entry = dat_entries[0]
        stream = zf.open(entry, "r")
        header = struct.unpack(HEADER_FMT, stream.read(HEADER_BYTES))
        nch = int(round(header[2]))
        if nch < 2:
            stream.close()
            zf.close()
            raise ValueError(f"Expected >= 2 channels, got header num_channels={header[2]}")
        frame_bytes = nch * SAMPLE_DTYPE.itemsize
        total_frames = (entry.file_size - HEADER_BYTES) // frame_bytes

        def gen_zip() -> Iterator[np.ndarray]:
            try:
                chunk_bytes = frames_per_chunk * frame_bytes
                while True:
                    raw = stream.read(chunk_bytes)
                    if not raw:
                        break
                    n_frames = len(raw) // frame_bytes
                    if n_frames == 0:
                        break
                    arr = np.frombuffer(
                        raw[: n_frames * frame_bytes], dtype=SAMPLE_DTYPE
                    ).reshape(n_frames, nch)
                    yield np.asarray(arr, dtype=np.float64)
            finally:
                stream.close()
                zf.close()

        return entry.filename, header, total_frames, gen_zip()

    file_size = input_path.stat().st_size
    if file_size < HEADER_BYTES:
        raise ValueError(f"File too small to contain header: {input_path}")
    with open(input_path, "rb") as f:
        header = struct.unpack(HEADER_FMT, f.read(HEADER_BYTES))
    nch = int(round(header[2]))
    if nch < 2:
        raise ValueError(f"Expected >= 2 channels, got header num_channels={header[2]}")
    frame_bytes = nch * SAMPLE_DTYPE.itemsize
    total_frames = (file_size - HEADER_BYTES) // frame_bytes

    def gen_dat() -> Iterator[np.ndarray]:
        mm = np.memmap(
            input_path,
            dtype=SAMPLE_DTYPE,
            mode="r",
            offset=HEADER_BYTES,
            shape=(total_frames, nch),
        )
        try:
            for start in range(0, total_frames, frames_per_chunk):
                end = min(start + frames_per_chunk, total_frames)
                yield np.asarray(mm[start:end], dtype=np.float64)
        finally:
            del mm

    return input_path.name, header, total_frames, gen_dat()


def estimate_dual_baselines(
    input_path: Path, inner_ch: int = 0, outer_ch: int = 1
) -> tuple[float, float]:
    """Estimate robust median baselines for both channels by striding across the file."""
    _, _, _, chunks = _iter_dual_chunks(input_path, frames_per_chunk=2_000_000)
    s_in, s_out = [], []
    for chunk in chunks:
        s_in.append(chunk[::500, inner_ch])
        s_out.append(chunk[::500, outer_ch])
    base_in = float(np.median(np.concatenate(s_in)))
    base_out = float(np.median(np.concatenate(s_out)))
    return base_in, base_out


def _update_schmitt(
    sig: np.ndarray,
    offset: int,
    hi: float,
    lo: float,
    state: int,
    ev_start: int,
    ev_peak: float,
    events: list[tuple[int, int, float]],
) -> tuple[int, int, float]:
    """
    Fast vectorized Schmitt-trigger state update on a chunk.
    Records (start_sample, end_sample, peak_v) for every high excursion.
    """
    hi_m = sig >= hi
    lo_m = sig <= lo

    if state == 0 and not np.any(hi_m):
        return state, ev_start, ev_peak
    if state == 1 and not np.any(lo_m):
        ev_peak = max(ev_peak, float(np.max(sig)))
        return state, ev_start, ev_peak

    hr = np.flatnonzero(hi_m & np.concatenate(([True], ~hi_m[:-1])))
    lr = np.flatnonzero(lo_m & np.concatenate(([True], ~lo_m[:-1])))

    i = j = 0
    nh, nl = len(hr), len(lr)
    while i < nh or j < nl:
        if state == 0:
            if i >= nh:
                break
            pos = int(hr[i])
            i += 1
            state = 1
            ev_start = offset + pos
            ev_peak = float(sig[pos])
            while j < nl and lr[j] <= pos:
                j += 1
            if j >= nl:
                # Stays high through end of chunk
                ev_peak = max(ev_peak, float(np.max(sig[pos:])))
                break
        else:
            if j >= nl:
                ev_peak = max(ev_peak, float(np.max(sig)))
                break
            pos = int(lr[j])
            j += 1
            local_start = max(0, ev_start - offset)
            if pos > local_start:
                ev_peak = max(ev_peak, float(np.max(sig[local_start:pos])))
            events.append((ev_start, offset + pos - 1, ev_peak))
            state = 0
            ev_peak = -np.inf
            while i < nh and hr[i] <= pos:
                i += 1

    return state, ev_start, ev_peak


def _merge_close_events(
    events: list[tuple[int, int, float]], min_gap_samples: int
) -> list[tuple[int, int, float]]:
    if min_gap_samples <= 0 or not events:
        return events
    merged = [events[0]]
    for s, e, pk in events[1:]:
        ps, pe, ppk = merged[-1]
        if (s - pe) < min_gap_samples:
            merged[-1] = (ps, e, max(ppk, pk))
        else:
            merged.append((s, e, pk))
    return merged


def extract_dual_pokes(
    input_path: Path,
    inner_ch: int = 0,
    outer_ch: int = 1,
    hi_offset_v: float = 0.25,
    lo_offset_v: float = 0.15,
    min_duration_ms: float = 10.0,
    min_inter_poke_ms: float = 0.0,
    min_outer_overlap_frac: float = 0.50,
    min_both_overlap_ms: float = 10.0,
) -> tuple[DualRecordingMeta, list[DualPokeEvent], list[DualPokeEvent]]:
    """
    Extract both inner-sensor pokes and confirmed dual-sensor (Inner + Outer) pokes.
    """
    base_in, base_out = estimate_dual_baselines(input_path, inner_ch=inner_ch, outer_ch=outer_ch)
    in_hi, in_lo = base_in + hi_offset_v, base_in + lo_offset_v
    out_hi, out_lo = base_out + hi_offset_v, base_out + lo_offset_v

    source_name, header, total_frames, chunks = _iter_dual_chunks(input_path)
    fs, chunk_size, nch_f = header
    nch = int(round(nch_f))
    duration_sec = total_frames / fs
    min_dur_samples = max(1, int(round(min_duration_ms * fs / 1000.0)))
    min_gap_samples = int(round(min_inter_poke_ms * fs / 1000.0))
    min_both_ov_samples = max(1, int(round(min_both_overlap_ms * fs / 1000.0)))

    in_events_raw: list[tuple[int, int, float]] = []
    out_events_raw: list[tuple[int, int, float]] = []
    in_state, in_start, in_peak = 0, 0, -np.inf
    out_state, out_start, out_peak = 0, 0, -np.inf

    offset = 0
    for chunk in chunks:
        in_state, in_start, in_peak = _update_schmitt(
            chunk[:, inner_ch], offset, in_hi, in_lo, in_state, in_start, in_peak, in_events_raw
        )
        out_state, out_start, out_peak = _update_schmitt(
            chunk[:, outer_ch], offset, out_hi, out_lo, out_state, out_start, out_peak, out_events_raw
        )
        offset += len(chunk)

    if in_state == 1:
        in_events_raw.append((in_start, offset - 1, in_peak))
    if out_state == 1:
        out_events_raw.append((out_start, offset - 1, out_peak))

    # Filter short glitches and apply optional debounce to inner events
    in_events = [ev for ev in in_events_raw if (ev[1] - ev[0] + 1) >= min_dur_samples]
    in_events = _merge_close_events(in_events, min_gap_samples)
    out_events = [ev for ev in out_events_raw if (ev[1] - ev[0] + 1) >= min_dur_samples]

    # Filter out "crazy" outer-sensor episodes:
    # An outer-high run is considered a valid poke response only if at least
    # `min_outer_overlap_frac` of its duration overlaps with inner-sensor high.
    # (When outer goes crazy for tens of seconds while inner stays at baseline,
    # its overlap fraction is ~0 and it is rejected.)
    valid_out_events: list[tuple[int, int, float]] = []
    rejected_crazy = 0
    j = 0
    for os_, oe_, opk in out_events:
        while j < len(in_events) and in_events[j][1] < os_:
            j += 1
        ov = 0
        k = j
        while k < len(in_events) and in_events[k][0] <= oe_:
            ov += max(0, min(oe_, in_events[k][1]) - max(os_, in_events[k][0]) + 1)
            k += 1
        frac = ov / (oe_ - os_ + 1)
        if frac >= min_outer_overlap_frac:
            valid_out_events.append((os_, oe_, opk))
        else:
            rejected_crazy += 1

    # Match each inner poke with valid simultaneous outer activations
    inner_pokes: list[DualPokeEvent] = []
    both_pokes: list[DualPokeEvent] = []
    j = 0
    for idx, (s0, e0, pk0) in enumerate(in_events, start=1):
        while j < len(valid_out_events) and valid_out_events[j][1] < s0:
            j += 1
        k = j
        total_ov = 0
        subpulses = 0
        out_pk: float | None = None
        while k < len(valid_out_events) and valid_out_events[k][0] <= e0:
            os_, oe_, opk = valid_out_events[k]
            ov = max(0, min(e0, oe_) - max(s0, os_) + 1)
            if ov > 0:
                total_ov += ov
                subpulses += 1
                out_pk = opk if out_pk is None else max(out_pk, opk)
            k += 1

        is_both = total_ov >= min_both_ov_samples
        ev_obj = DualPokeEvent(
            index=idx,
            start_sample=s0,
            end_sample=e0,
            start_sec=s0 / fs,
            end_sec=e0 / fs,
            duration_ms=(e0 - s0 + 1) * 1000.0 / fs,
            inner_peak_v=pk0,
            both_sensors=is_both,
            outer_overlap_ms=total_ov * 1000.0 / fs,
            outer_subpulses=subpulses,
            outer_peak_v=out_pk,
        )
        inner_pokes.append(ev_obj)
        if is_both:
            both_pokes.append(
                DualPokeEvent(
                    index=len(both_pokes) + 1,
                    start_sample=s0,
                    end_sample=e0,
                    start_sec=s0 / fs,
                    end_sec=e0 / fs,
                    duration_ms=(e0 - s0 + 1) * 1000.0 / fs,
                    inner_peak_v=pk0,
                    both_sensors=True,
                    outer_overlap_ms=total_ov * 1000.0 / fs,
                    outer_subpulses=subpulses,
                    outer_peak_v=out_pk,
                )
            )

    meta = DualRecordingMeta(
        source_name=source_name,
        sampling_rate_hz=fs,
        chunk_size=chunk_size,
        num_channels=nch,
        total_frames=total_frames,
        duration_sec=duration_sec,
        inner_baseline_v=base_in,
        inner_lo_v=in_lo,
        inner_hi_v=in_hi,
        outer_baseline_v=base_out,
        outer_lo_v=out_lo,
        outer_hi_v=out_hi,
        raw_outer_events=len(out_events),
        rejected_crazy_outer_events=rejected_crazy,
    )
    return meta, inner_pokes, both_pokes


def save_dual_csv(pokes: list[DualPokeEvent], csv_path: Path) -> None:
    """Export detected dual-sensor nose-poke events to CSV."""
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
                "inner_peak_v",
                "both_sensors",
                "outer_overlap_ms",
                "outer_subpulses",
                "outer_peak_v",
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
                    f"{p.inner_peak_v:.4f}",
                    int(p.both_sensors),
                    f"{p.outer_overlap_ms:.2f}",
                    p.outer_subpulses,
                    f"{p.outer_peak_v:.4f}" if p.outer_peak_v is not None else "",
                ]
            )


def parse_hhmm(hhmm: str) -> float:
    """Parse 'HH:MM' or 'HH:MM:SS' into fractional hours [0, 24)."""
    parts = [float(p) for p in hhmm.strip().split(":")]
    if len(parts) == 2:
        return (parts[0] + parts[1] / 60.0) % 24.0
    if len(parts) == 3:
        return (parts[0] + parts[1] / 60.0 + parts[2] / 3600.0) % 24.0
    raise ValueError(f"Invalid time format '{hhmm}', expected HH:MM or HH:MM:SS")


def infer_start_hour_from_filename(filename: str) -> float | None:
    """Infer HH:MM:SS start time from a trailing 12-digit DDMMYYHHMMSS timestamp."""
    m = re.search(r"(\d{6})(\d{2})(\d{2})(\d{2})(?:\D|$)", filename)
    if not m:
        return None
    hh, mm, ss = int(m.group(2)), int(m.group(3)), int(m.group(4))
    if 0 <= hh < 24 and 0 <= mm < 60 and 0 <= ss < 60:
        return hh + mm / 60.0 + ss / 3600.0
    return None


def format_clock(hour_of_day: float) -> str:
    total_mins = int(round((hour_of_day % 24.0) * 60)) % (24 * 60)
    return f"{total_mins // 60:02d}:{total_mins % 60:02d}"


def is_light_phase(clock_hour: float, light_on_h: float, light_off_h: float) -> bool:
    """Return True if clock_hour [0,24) falls in the Light phase [light_on_h, light_off_h)."""
    h = clock_hour % 24.0
    if light_on_h < light_off_h:
        return light_on_h <= h < light_off_h
    # Wraps past midnight (e.g. 22:00 to 10:00)
    return h >= light_on_h or h < light_off_h


def compute_light_dark_segments(
    total_hours: float, start_hour: float, light_on_h: float, light_off_h: float
) -> list[tuple[float, float, str]]:
    """
    Partition [0, total_hours] into contiguous ('light' or 'dark') segments
    given recording start clock hour and light_on / light_off hours.
    """
    transitions = {0.0, total_hours}
    # Check transition boundaries over enough days to span total_hours
    n_days = int(np.ceil(total_hours / 24.0)) + 2
    for day in range(-1, n_days):
        for boundary in (light_on_h, light_off_h):
            t_elapsed = day * 24.0 + boundary - start_hour
            if 0.0 < t_elapsed < total_hours:
                transitions.add(t_elapsed)

    pts = sorted(transitions)
    segments: list[tuple[float, float, str]] = []
    for a, b in zip(pts[:-1], pts[1:]):
        if b - a <= 1e-6:
            continue
        mid_clock = (start_hour + 0.5 * (a + b)) % 24.0
        phase = "light" if is_light_phase(mid_clock, light_on_h, light_off_h) else "dark"
        if segments and segments[-1][2] == phase:
            segments[-1] = (segments[-1][0], b, phase)
        else:
            segments.append((a, b, phase))
    return segments


def add_light_dark_overlay(
    ax: plt.Axes,
    total_hours: float,
    start_hour: float,
    light_on_h: float,
    light_off_h: float,
    x_offset: float = 0.0,
    actual_end_hour: float | None = None,
) -> list[tuple[float, float, str]]:
    """
    Add standard neuroscience Light/Dark background shading and a clean
    top horizontal indicator bar (Dark = charcoal, Light = pale warm cream).
    `x_offset` shifts elapsed hours into axis coordinates (0.0 for continuous hours,
    -0.5 for integer-centered hourly bar bins).
    """
    segments = compute_light_dark_segments(total_hours, start_hour, light_on_h, light_off_h)

    # 1. Background shading (Dark phase shaded light slate; Light phase stays white)
    for a, b, phase in segments:
        xa, xb = a + x_offset, b + x_offset
        if phase == "dark":
            ax.axvspan(xa, xb, color="#94a3b8", alpha=0.22, zorder=0)

    # Subtle vertical dashed lines at phase transitions
    for a, b, phase in segments[1:]:
        xa = a + x_offset
        ax.axvline(xa, color="#475569", linestyle=":", linewidth=1.1, alpha=0.75, zorder=2)

    # 2. Classic top Light/Dark bar right above the plot frame
    bar_ax = ax.inset_axes([0.0, 1.015, 1.0, 0.065], transform=ax.transAxes)
    bar_ax.set_xlim(ax.get_xlim())
    bar_ax.set_ylim(0, 1)
    bar_ax.set_xticks([])
    bar_ax.set_yticks([])
    for sp in bar_ax.spines.values():
        sp.set_edgecolor("#334155")
        sp.set_linewidth(0.9)

    light_str = f"{format_clock(light_on_h)}–{format_clock(light_off_h)}"
    dark_str = f"{format_clock(light_off_h)}–{format_clock(light_on_h)}"

    for a, b, phase in segments:
        xa, xb = a + x_offset, b + x_offset
        width = xb - xa
        if phase == "dark":
            bar_ax.axvspan(xa, xb, color="#2d3748", zorder=1)
            txt_color = "white"
            lbl = f"Dark ({dark_str})" if width >= 7.0 else "Dark"
        else:
            bar_ax.axvspan(xa, xb, color="#fef9c3", zorder=1)
            txt_color = "#1e293b"
            lbl = f"Light ({light_str})" if width >= 7.0 else "Light"
        if width >= 2.2:
            bar_ax.text(
                0.5 * (xa + xb),
                0.5,
                lbl,
                ha="center",
                va="center",
                fontsize=8.5,
                fontweight="bold",
                color=txt_color,
                zorder=2,
            )

    # Annotate exact transition clock times along the top of the plot
    for idx in range(1, len(segments)):
        t_trans = segments[idx][0]
        next_phase = segments[idx][2]
        clock_lbl = format_clock(start_hour + t_trans)
        tag = f"{clock_lbl} (Day / Light ON)" if next_phase == "light" else f"{clock_lbl} (Night / Light OFF)"
        ax.text(
            t_trans + x_offset,
            0.985,
            f" {tag}",
            transform=ax.get_xaxis_transform(),
            ha="left",
            va="top",
            fontsize=8.0,
            fontweight="bold",
            color="#334155",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#cbd5e1", alpha=0.88),
            zorder=6,
        )

    # 3. Clean brackets underneath the X-axis ticks labeling "Night time" / "Day time"
    #    (uses blended xaxis transform: x in data coords, y in axes fraction below 0)
    trans = ax.get_xaxis_transform()
    is_rotated = x_offset != 0.0
    y_top = -0.145 if is_rotated else -0.105
    y_bot = y_top - 0.032
    y_txt = y_bot - 0.018
    pad = 0.12

    for seg_i, (a, b, phase) in enumerate(segments):
        xa = a + x_offset + pad
        xb = b + x_offset - pad
        if xb <= xa:
            continue
        xm = 0.5 * (xa + xb)
        t_start_lbl = format_clock(start_hour + a)
        end_h_for_lbl = actual_end_hour if (seg_i == len(segments) - 1 and actual_end_hour is not None) else b
        t_end_lbl = format_clock(start_hour + end_h_for_lbl)
        if phase == "dark":
            b_color = "#1e293b"
            txt = f"Night time\n({t_start_lbl}–{t_end_lbl})"
        else:
            b_color = "#b45309"
            txt = f"Day time\n({t_start_lbl}–{t_end_lbl})"

        # Draw crisp U-shaped bracket pointing up toward the X-axis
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
        # Small downward center tick (curly-brace cue)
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

    return segments


def plot_cumulative_dual(
    meta: DualRecordingMeta,
    pokes: list[DualPokeEvent],
    title: str,
    line_label: str,
    summary_lines: list[str],
    output_path: Path,
    line_color: str = "#1f5a99",
    marker_color: str = "#d95f02",
    show_markers: bool = True,
    light_dark_cfg: tuple[float, float, float] | None = None,
) -> None:
    """
    Plot cumulative nose pokes over time (X-axis in hours, Y-axis cumulative count),
    optionally overlaid with Light/Dark phase shading and top indicator bar.
    """
    total_hours = meta.duration_sec / 3600.0
    poke_hours = [p.start_sec / 3600.0 for p in pokes]

    x_vals = [0.0] + poke_hours + [total_hours]
    y_vals = [0] + list(range(1, len(pokes) + 1)) + [len(pokes)]

    plt.rcParams.update({"font.size": 11})
    fig, ax = plt.subplots(figsize=(10.8, 6.8), dpi=150)

    ax.step(x_vals, y_vals, where="post", color=line_color, linewidth=2.3, label=line_label, zorder=4)
    if show_markers and poke_hours and len(poke_hours) <= 300:
        ax.scatter(
            poke_hours,
            list(range(1, len(pokes) + 1)),
            color=marker_color,
            s=16,
            zorder=5,
            alpha=0.85,
            label="Detected poke",
        )

    ax.set_xlim(0, total_hours)
    ax.set_ylim(0, max(len(pokes) * 1.24, 5))
    ax.set_xticks(np.arange(0, int(np.ceil(total_hours)) + 1, 2))
    ax.set_xlabel(
        "Time from Recording Start (hours)",
        fontsize=12,
        fontweight="bold",
        labelpad=58 if light_dark_cfg is not None else 8,
    )
    ax.set_ylabel("Cumulative Number of Pokes", fontsize=12, fontweight="bold")

    if light_dark_cfg is not None:
        start_h, lon_h, loff_h = light_dark_cfg
        add_light_dark_overlay(ax, total_hours, start_h, lon_h, loff_h, x_offset=0.0)
        ax.set_title(title, fontsize=13, fontweight="bold", pad=32)
    else:
        ax.set_title(title, fontsize=13, fontweight="bold", pad=12)

    ax.grid(True, linestyle="--", alpha=0.45, zorder=1)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.text(
        0.98,
        0.05,
        "\n".join(summary_lines),
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=9.2,
        bbox=dict(boxstyle="round,pad=0.45", facecolor="white", edgecolor="#b8c4d4", alpha=0.92),
        zorder=6,
    )

    handles, labels = ax.get_legend_handles_labels()
    if light_dark_cfg is not None:
        handles.append(mpatches.Patch(facecolor="#94a3b8", alpha=0.35, edgecolor="#475569", label="Night time / Dark phase (shaded)"))
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 0.90), frameon=True, facecolor="white", framealpha=0.92)
    fig.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight", pad_inches=0.2)
    plt.close(fig)


def plot_inner_hourly_bins(
    meta: DualRecordingMeta,
    pokes: list[DualPokeEvent],
    output_path: Path,
    light_dark_cfg: tuple[float, float, float] | None = None,
) -> list[tuple[int, int, int]]:
    """
    Plot number of inner-sensor nose pokes in each individual 1-hour bin (0-1, 1-2, ..., N-1 to N),
    optionally overlaid with Light/Dark phase shading and top indicator bar.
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
    fig, ax = plt.subplots(figsize=(max(11.8, n_bins * 0.50), 6.8), dpi=150)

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

    ymax = max(max(y_vals) * 1.28, 5)
    ax.set_xlim(-0.5, n_bins - 0.5)
    ax.set_ylim(0, ymax)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(x_labels, rotation=45, ha="right", fontsize=9.5)
    ax.set_xlabel(
        "Hour Bin (hours from recording start)",
        fontsize=12,
        fontweight="bold",
        labelpad=62 if light_dark_cfg is not None else 6,
    )
    ax.set_ylabel("Number of Pokes (Inner Sensor)", fontsize=12, fontweight="bold")

    if light_dark_cfg is not None:
        start_h, lon_h, loff_h = light_dark_cfg
        add_light_dark_overlay(ax, float(n_bins), start_h, lon_h, loff_h, x_offset=-0.5, actual_end_hour=total_hours)
        ax.set_title(
            f"Inner Sensor Nose Pokes Per Individual Hour — {meta.source_name}",
            fontsize=13,
            fontweight="bold",
            pad=32,
        )
    else:
        ax.set_title(
            f"Inner Sensor Nose Pokes Per Individual Hour — {meta.source_name}",
            fontsize=13,
            fontweight="bold",
            pad=12,
        )

    for bar, v in zip(bars, y_vals):
        if v > 0:
            ax.text(
                bar.get_x() + bar.get_width() / 2.0,
                v + ymax * 0.015,
                str(v),
                ha="center",
                va="bottom",
                fontsize=8.5,
                fontweight="bold",
                color="#1b263b",
                zorder=5,
            )

    if partial_last:
        ax.text(
            0.99,
            0.89 if light_dark_cfg is not None else 0.95,
            f"* Final bin ({n_bins-1}–{n_bins} h) covers {last_bin_mins:.1f} min (total {total_hours:.2f} h)",
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=8.8,
            color="#334155",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#cbd5e0", alpha=0.9),
            zorder=6,
        )

    ax.grid(True, axis="y", linestyle="--", alpha=0.45, zorder=1)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight", pad_inches=0.2)
    plt.close(fig)
    return counts


def compute_light_dark_stats(
    meta: DualRecordingMeta,
    pokes: list[DualPokeEvent],
    start_hour: float,
    light_on_h: float,
    light_off_h: float,
) -> list[dict]:
    """Compute poke totals and normalized hourly rates in Dark vs. Light phases."""
    total_hours = meta.duration_sec / 3600.0
    segments = compute_light_dark_segments(total_hours, start_hour, light_on_h, light_off_h)
    dark_dur = sum(b - a for a, b, ph in segments if ph == "dark")
    light_dur = sum(b - a for a, b, ph in segments if ph == "light")

    dark_count = 0
    light_count = 0
    for p in pokes:
        clock_h = (start_hour + p.start_sec / 3600.0) % 24.0
        if is_light_phase(clock_h, light_on_h, light_off_h):
            light_count += 1
        else:
            dark_count += 1

    total = len(pokes)
    light_str = f"{format_clock(light_on_h)}–{format_clock(light_off_h)}"
    dark_str = f"{format_clock(light_off_h)}–{format_clock(light_on_h)}"
    return [
        {
            "phase": "Dark",
            "label": f"Dark Phase\n({dark_str})",
            "duration_h": dark_dur,
            "total_pokes": dark_count,
            "pokes_per_hour": dark_count / dark_dur if dark_dur > 0 else 0.0,
            "pokes_per_min": dark_count / (dark_dur * 60.0) if dark_dur > 0 else 0.0,
            "pct": 100.0 * dark_count / total if total > 0 else 0.0,
        },
        {
            "phase": "Light",
            "label": f"Light Phase\n({light_str})",
            "duration_h": light_dur,
            "total_pokes": light_count,
            "pokes_per_hour": light_count / light_dur if light_dur > 0 else 0.0,
            "pokes_per_min": light_count / (light_dur * 60.0) if light_dur > 0 else 0.0,
            "pct": 100.0 * light_count / total if total > 0 else 0.0,
        },
    ]


def plot_inner_light_vs_dark(
    meta: DualRecordingMeta,
    ld_stats: list[dict],
    output_path: Path,
) -> None:
    """Plot Inner Sensor average hourly poke rate in Dark vs. Light phases."""
    x_pos = np.arange(len(ld_stats))
    rates = [s["pokes_per_hour"] for s in ld_stats]
    x_labels = [f"{s['label']}\n({s['duration_h']:.2f} h recorded)" for s in ld_stats]

    plt.rcParams.update({"font.size": 11})
    fig, ax = plt.subplots(figsize=(9.4, 5.6), dpi=150)

    colors = ["#334155", "#facc15"]
    edge_colors = ["#0f172a", "#a16207"]
    bars = ax.bar(
        x_pos,
        rates,
        width=0.48,
        color=colors,
        edgecolor=edge_colors,
        linewidth=1.4,
        zorder=3,
    )

    ymax = max(max(rates) * 1.32, 5.0)
    ax.set_ylim(0, ymax)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(x_labels, fontsize=10.5)
    ax.set_xlabel("Lighting Phase", fontsize=12, fontweight="bold", labelpad=8)
    ax.set_ylabel("Average Poke Frequency (pokes / hour)", fontsize=12, fontweight="bold")
    ax.set_title(
        f"Inner Sensor Poke Rate: Dark vs. Light Phase — {meta.source_name}",
        fontsize=13,
        fontweight="bold",
        pad=12,
    )

    for bar, s in zip(bars, ld_stats):
        h = bar.get_height()
        ax.text(
            bar.get_x() + bar.get_width() / 2.0,
            h + ymax * 0.03,
            f"{s['pokes_per_hour']:.1f} pokes / hour\n({s['total_pokes']:,} pokes | {s['pct']:.1f}%)",
            ha="center",
            va="bottom",
            fontsize=10.5,
            fontweight="bold",
            color="#1b263b",
            zorder=5,
        )

    ax.grid(True, axis="y", linestyle="--", alpha=0.45, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()
    fig.savefig(output_path, dpi=150)
    plt.close(fig)


def compute_dual_thirds(meta: DualRecordingMeta, pokes: list[DualPokeEvent]) -> list[dict]:
    """
    Split the recording into three equal thirds and compute total pokes,
    percentage of total, average pokes/hour, and average pokes/min.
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
                "pokes_per_min": c / (third_sec / 60.0) if third_sec > 0 else 0.0,
                "pct_of_total": (100.0 * c / total_pokes) if total_pokes > 0 else 0.0,
            }
        )
    return results


def _format_third_phase_note(
    t_start: float, t_end: float, light_dark_cfg: tuple[float, float, float] | None
) -> str:
    if light_dark_cfg is None:
        return ""
    start_h, lon_h, loff_h = light_dark_cfg
    c0 = format_clock(start_h + t_start)
    c1 = format_clock(start_h + t_end)
    # Sample 100 points inside [t_start, t_end] to summarize Night vs Day share
    pts = np.linspace(t_start, t_end, 100, endpoint=False)
    day_frac = float(np.mean([is_light_phase(start_h + p, lon_h, loff_h) for p in pts]))
    if day_frac >= 0.95:
        ph = "Day time"
    elif day_frac <= 0.05:
        ph = "Night time"
    elif day_frac > 0.5:
        ph = f"Mostly Day ({day_frac*100:.0f}%)"
    else:
        ph = f"Mostly Night ({(1-day_frac)*100:.0f}%)"
    return f"\n[{c0}–{c1} | {ph}]"


def plot_inner_thirds_total(
    meta: DualRecordingMeta,
    thirds_stats: list[dict],
    output_path: Path,
    light_dark_cfg: tuple[float, float, float] | None = None,
) -> None:
    """
    Plot total number of inner-sensor pokes in each recording third (First, Middle, Last).
    """
    x_positions = np.arange(len(thirds_stats))
    totals = [t["total_pokes"] for t in thirds_stats]
    x_labels = [
        f"{t['label']}\n({t['start_hour']:.2f}–{t['end_hour']:.2f} h)"
        f"{_format_third_phase_note(t['start_hour'], t['end_hour'], light_dark_cfg)}"
        for t in thirds_stats
    ]

    plt.rcParams.update({"font.size": 11})
    fig, ax = plt.subplots(figsize=(9, 5.5), dpi=150)

    colors = ["#1f5a99", "#4f8bc9", "#8fbce6"]
    bars = ax.bar(
        x_positions,
        totals,
        width=0.52,
        color=colors,
        edgecolor="#1b3a5c",
        linewidth=1.3,
        zorder=3,
    )

    ax.plot(
        x_positions,
        totals,
        color="#d95f02",
        marker="o",
        linewidth=1.8,
        markersize=7,
        zorder=4,
        label="Trend across thirds",
    )

    ymax = max(max(totals) * 1.30, 5)
    ax.set_ylim(0, ymax)
    ax.set_xticks(x_positions)
    ax.set_xticklabels(x_labels, fontsize=10)
    ax.set_xlabel(
        f"Recording Third ({thirds_stats[0]['duration_hour']:.2f} h per third)",
        fontsize=12,
        fontweight="bold",
        labelpad=8,
    )
    ax.set_ylabel("Total Number of Pokes (Inner Sensor)", fontsize=12, fontweight="bold")
    ax.set_title(
        f"Inner Sensor Total Nose Pokes by Thirds — {meta.source_name}",
        fontsize=13,
        fontweight="bold",
        pad=12,
    )

    for bar, t in zip(bars, thirds_stats):
        h = bar.get_height()
        unit = "poke" if t["total_pokes"] == 1 else "pokes"
        ax.text(
            bar.get_x() + bar.get_width() / 2.0,
            h + ymax * 0.035,
            f"{t['total_pokes']:,} {unit}\n({t['pct_of_total']:.1f}% of total)",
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
    fig.savefig(output_path, dpi=150, bbox_inches="tight", pad_inches=0.2)
    plt.close(fig)


def plot_inner_thirds_hourly_rate(
    meta: DualRecordingMeta,
    thirds_stats: list[dict],
    output_path: Path,
    light_dark_cfg: tuple[float, float, float] | None = None,
) -> None:
    """
    Plot average inner-sensor poke frequency (pokes / hour) in each recording third.
    """
    x_positions = np.arange(len(thirds_stats))
    rates = [t["pokes_per_hour"] for t in thirds_stats]
    x_labels = [
        f"{t['label']}\n({t['start_hour']:.2f}–{t['end_hour']:.2f} h)"
        f"{_format_third_phase_note(t['start_hour'], t['end_hour'], light_dark_cfg)}"
        for t in thirds_stats
    ]

    plt.rcParams.update({"font.size": 11})
    fig, ax = plt.subplots(figsize=(9.6, 5.6), dpi=150)

    colors = ["#2c7fb8", "#7fcdbb", "#c7e9b4"]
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

    ymax = max(max(rates) * 1.30, 5.0)
    ax.set_ylim(0, ymax)
    ax.set_xticks(x_positions)
    ax.set_xticklabels(x_labels, fontsize=10)
    ax.set_xlabel(
        f"Recording Third ({thirds_stats[0]['duration_hour']:.2f} h per third)",
        fontsize=12,
        fontweight="bold",
        labelpad=8,
    )
    ax.set_ylabel("Average Poke Frequency (pokes / hour)", fontsize=12, fontweight="bold")
    ax.set_title(
        f"Inner Sensor Average Hourly Poke Rate by Thirds — {meta.source_name}",
        fontsize=13,
        fontweight="bold",
        pad=12,
    )

    for bar, t in zip(bars, thirds_stats):
        h = bar.get_height()
        ax.text(
            bar.get_x() + bar.get_width() / 2.0,
            h + ymax * 0.035,
            f"{t['pokes_per_hour']:.1f} pokes / hour\n({t['pokes_per_min']:.2f} pokes / min)",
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
    fig.savefig(output_path, dpi=150, bbox_inches="tight", pad_inches=0.2)
    plt.close(fig)


def plot_total_inner_vs_both(
    meta: DualRecordingMeta,
    inner_pokes: list[DualPokeEvent],
    both_pokes: list[DualPokeEvent],
    output_path: Path,
) -> None:
    """
    Graph 7: Standalone bar chart comparing total Inner Sensor pokes vs.
    confirmed Inner + Outer Sensor pokes.
    """
    n_inner = len(inner_pokes)
    n_both = len(both_pokes)
    n_inner_only = n_inner - n_both
    pct_both = (100.0 * n_both / n_inner) if n_inner > 0 else 0.0
    pct_inner_only = (100.0 * n_inner_only / n_inner) if n_inner > 0 else 0.0

    plt.rcParams.update({"font.size": 11})
    fig, ax = plt.subplots(figsize=(8.8, 5.8), dpi=150)

    x_pos = np.arange(2)
    counts = [n_inner, n_both]
    x_labels = ["Inner Sensor\n(All Inner Pokes)", "Inner + Outer\n(Both Sensors)"]

    bars = ax.bar(
        x_pos,
        counts,
        width=0.48,
        color=["#1f5a99", "#b2182b"],
        edgecolor=["#12355b", "#67001f"],
        linewidth=1.4,
        zorder=3,
    )
    if n_both > 0:
        ax.bar(
            [0],
            [n_both],
            width=0.48,
            color="#b2182b",
            alpha=0.35,
            edgecolor="none",
            zorder=3.5,
        )

    ymax = max(n_inner * 1.26, 10)
    ax.set_xlim(-0.62, 1.62)
    ax.set_ylim(0, ymax)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(x_labels, fontsize=11, fontweight="bold")
    ax.set_ylabel("Total Number of Pokes", fontsize=12, fontweight="bold")
    ax.set_title(
        f"Total Pokes: Inner Sensor vs. Inner + Outer — {meta.source_name}",
        fontsize=12.8,
        fontweight="bold",
        pad=12,
    )

    ax.text(
        bars[0].get_x() + bars[0].get_width() / 2.0,
        n_inner + ymax * 0.025,
        f"{n_inner:,} pokes\n({n_inner_only:,} inner-only [{pct_inner_only:.1f}%] + {n_both:,} both [{pct_both:.1f}%])",
        ha="center",
        va="bottom",
        fontsize=9.5,
        fontweight="bold",
        color="#1b263b",
    )
    ax.text(
        bars[1].get_x() + bars[1].get_width() / 2.0,
        n_both + ymax * 0.025,
        f"{n_both:,} pokes\n({pct_both:.1f}% of inner)",
        ha="center",
        va="bottom",
        fontsize=10.5,
        fontweight="bold",
        color="#67001f",
    )

    ax.grid(True, axis="y", linestyle="--", alpha=0.45, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight", pad_inches=0.2)
    plt.close(fig)


def plot_cumulative_inner_vs_both(
    meta: DualRecordingMeta,
    inner_pokes: list[DualPokeEvent],
    both_pokes: list[DualPokeEvent],
    output_path: Path,
    light_dark_cfg: tuple[float, float, float] | None = None,
) -> None:
    """
    Graph 8: Standalone cumulative comparison plot with both Inner Sensor and
    Inner + Outer Sensor curves on the same time axis (hours) and Night/Day cycle.
    """
    total_hours = meta.duration_sec / 3600.0
    n_inner = len(inner_pokes)
    n_both = len(both_pokes)

    plt.rcParams.update({"font.size": 11})
    fig, ax = plt.subplots(figsize=(10.8, 6.8), dpi=150)

    in_h = [p.start_sec / 3600.0 for p in inner_pokes]
    bo_h = [p.start_sec / 3600.0 for p in both_pokes]
    ax.step(
        [0.0] + in_h + [total_hours],
        [0] + list(range(1, n_inner + 1)) + [n_inner],
        where="post",
        color="#1f5a99",
        linewidth=2.3,
        label=f"Inner Sensor ({n_inner:,} pokes)",
        zorder=4,
    )
    ax.step(
        [0.0] + bo_h + [total_hours],
        [0] + list(range(1, n_both + 1)) + [n_both],
        where="post",
        color="#b2182b",
        linewidth=2.3,
        label=f"Inner + Outer Sensors ({n_both:,} pokes)",
        zorder=5,
    )

    ax.set_xlim(0, total_hours)
    ax.set_ylim(0, max(n_inner * 1.24, 10))
    ax.set_xticks(np.arange(0, int(np.ceil(total_hours)) + 1, 2))
    ax.set_xlabel(
        "Time from Recording Start (hours)",
        fontsize=12,
        fontweight="bold",
        labelpad=58 if light_dark_cfg is not None else 8,
    )
    ax.set_ylabel("Cumulative Number of Pokes", fontsize=12, fontweight="bold")

    title = f"Cumulative Pokes: Inner vs. Inner + Outer — {meta.source_name}"
    if light_dark_cfg is not None:
        start_h, lon_h, loff_h = light_dark_cfg
        add_light_dark_overlay(ax, total_hours, start_h, lon_h, loff_h, x_offset=0.0)
        ax.set_title(title, fontsize=13, fontweight="bold", pad=32)
    else:
        ax.set_title(title, fontsize=13, fontweight="bold", pad=12)

    ax.grid(True, linestyle="--", alpha=0.45, zorder=1)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    handles, _ = ax.get_legend_handles_labels()
    if light_dark_cfg is not None:
        handles.append(
            mpatches.Patch(facecolor="#94a3b8", alpha=0.35, edgecolor="#475569", label="Night time / Dark phase (shaded)")
        )
    ax.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(0.0, 0.90),
        frameon=True,
        facecolor="white",
        framealpha=0.92,
    )

    fig.tight_layout()
    fig.savefig(output_path, dpi=150, bbox_inches="tight", pad_inches=0.2)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Extract dual-sensor (Inner & Outer) nose pokes from a 2-channel .DAT or .zip file."
    )
    parser.add_argument(
        "input_file",
        type=Path,
        help="Path to the 2-channel .DAT or .zip file.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Output directory for CSVs and plots (defaults to input file's directory).",
    )
    parser.add_argument(
        "--label",
        type=str,
        default=None,
        help="Optional custom label for output filenames and plot titles.",
    )
    parser.add_argument(
        "--inner-ch",
        type=int,
        default=0,
        help="0-based channel index for the inner sensor (default: 0).",
    )
    parser.add_argument(
        "--outer-ch",
        type=int,
        default=1,
        help="0-based channel index for the outer sensor (default: 1).",
    )
    parser.add_argument(
        "--hi-offset",
        type=float,
        default=0.25,
        help="Rising hysteresis offset above baseline in Volts (default: 0.25 V).",
    )
    parser.add_argument(
        "--lo-offset",
        type=float,
        default=0.15,
        help="Falling hysteresis offset above baseline in Volts (default: 0.15 V).",
    )
    parser.add_argument(
        "--min-duration-ms",
        type=float,
        default=10.0,
        help="Minimum pulse duration in ms (default: 10.0 ms).",
    )
    parser.add_argument(
        "--min-inter-poke-ms",
        type=float,
        default=0.0,
        help="Optional debounce gap in ms to merge closely spaced inner pokes (default: 0.0).",
    )
    parser.add_argument(
        "--min-outer-overlap-frac",
        type=float,
        default=0.50,
        help="Minimum fraction of an outer-high run that must overlap with inner-high to exclude sensor artifacts (default: 0.50).",
    )
    parser.add_argument(
        "--min-both-overlap-ms",
        type=float,
        default=10.0,
        help="Minimum simultaneous Inner+Outer overlap in ms to count as a dual-sensor poke (default: 10.0 ms).",
    )
    parser.add_argument(
        "--start-time",
        type=str,
        default=None,
        help="Recording start clock time HH:MM[:SS] (auto-inferred from filename timestamp if omitted).",
    )
    parser.add_argument(
        "--light-on",
        type=str,
        default="22:00",
        help="Clock time when room lights turn ON, HH:MM (default: 22:00).",
    )
    parser.add_argument(
        "--light-off",
        type=str,
        default="10:00",
        help="Clock time when room lights turn OFF, HH:MM (default: 10:00).",
    )
    parser.add_argument(
        "--no-light-dark",
        action="store_true",
        help="Disable Light/Dark phase overlay and Light vs. Dark comparison chart.",
    )
    args = parser.parse_args()

    out_dir = args.out_dir or args.input_file.parent
    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"Reading: {args.input_file}")
    meta, inner_pokes, both_pokes = extract_dual_pokes(
        input_path=args.input_file,
        inner_ch=args.inner_ch,
        outer_ch=args.outer_ch,
        hi_offset_v=args.hi_offset,
        lo_offset_v=args.lo_offset,
        min_duration_ms=args.min_duration_ms,
        min_inter_poke_ms=args.min_inter_poke_ms,
        min_outer_overlap_frac=args.min_outer_overlap_frac,
        min_both_overlap_ms=args.min_both_overlap_ms,
    )
    raw_source_name = meta.source_name
    if args.label:
        meta.source_name = args.label

    light_dark_cfg: tuple[float, float, float] | None = None
    if not args.no_light_dark:
        start_h = (
            parse_hhmm(args.start_time)
            if args.start_time
            else infer_start_hour_from_filename(raw_source_name)
        )
        if start_h is not None:
            light_dark_cfg = (start_h, parse_hhmm(args.light_on), parse_hhmm(args.light_off))

    total_hours = meta.duration_sec / 3600.0
    print("\n=== Dual-Sensor Recording Summary ===")
    print(f"Source           : {meta.source_name}")
    print(f"Sampling rate    : {meta.sampling_rate_hz:.1f} Hz (channels={meta.num_channels}, chunk={meta.chunk_size:.0f})")
    print(f"Total duration   : {meta.duration_sec:,.1f} s ({total_hours:.2f} hours | {meta.total_frames:,} frames/ch)")
    if light_dark_cfg is not None:
        print(
            f"Light/Dark cycle : start={format_clock(light_dark_cfg[0])}, "
            f"Light={format_clock(light_dark_cfg[1])}–{format_clock(light_dark_cfg[2])}, "
            f"Dark={format_clock(light_dark_cfg[2])}–{format_clock(light_dark_cfg[1])}"
        )
    print(f"Inner (Ch {args.inner_ch})     : baseline={meta.inner_baseline_v:.4f} V | hysteresis=[{meta.inner_lo_v:.4f}, {meta.inner_hi_v:.4f}] V")
    print(f"Outer (Ch {args.outer_ch})     : baseline={meta.outer_baseline_v:.4f} V | hysteresis=[{meta.outer_lo_v:.4f}, {meta.outer_hi_v:.4f}] V")
    print(f"Outer artifacts  : {meta.rejected_crazy_outer_events} rejected out of {meta.raw_outer_events} outer runs")
    print(f"Inner pokes      : {len(inner_pokes):,}")
    print(f"Both-sensor pokes: {len(both_pokes):,} ({100.0 * len(both_pokes) / max(1, len(inner_pokes)):.1f}% of inner pokes)")

    stem = Path(meta.source_name).stem if "." in meta.source_name else meta.source_name
    file_stem = "_".join(stem.strip().split())
    inner_csv = out_dir / f"{file_stem}_inner_pokes.csv"
    both_csv = out_dir / f"{file_stem}_both_sensors_pokes.csv"
    graph_inner = out_dir / f"{file_stem}_graph1_cumulative_inner.png"
    graph_both = out_dir / f"{file_stem}_graph2_cumulative_both_sensors.png"
    graph_inner_hourly = out_dir / f"{file_stem}_graph3_inner_hourly_bins.png"
    graph_inner_thirds_total = out_dir / f"{file_stem}_graph4_inner_thirds_total.png"
    graph_inner_thirds_rate = out_dir / f"{file_stem}_graph5_inner_thirds_hourly_rate.png"
    graph_inner_ld = out_dir / f"{file_stem}_graph6_inner_light_vs_dark.png"
    graph_total_comp = out_dir / f"{file_stem}_graph7_total_inner_vs_both.png"
    graph_cum_comp = out_dir / f"{file_stem}_graph8_cumulative_inner_vs_both.png"

    save_dual_csv(inner_pokes, inner_csv)
    save_dual_csv(both_pokes, both_csv)

    plot_cumulative_dual(
        meta=meta,
        pokes=inner_pokes,
        title=f"Cumulative Nose Pokes (Inner Sensor) — {meta.source_name}",
        line_label="Inner sensor cumulative pokes",
        summary_lines=[
            f"Total duration: {total_hours:.2f} h ({meta.duration_sec:,.1f} s)",
            f"Total inner pokes: {len(inner_pokes):,}",
            f"Inner baseline: {meta.inner_baseline_v:.3f} V | thresh: [{meta.inner_lo_v:.3f}, {meta.inner_hi_v:.3f}] V",
        ],
        output_path=graph_inner,
        line_color="#1f5a99",
        show_markers=False,
        light_dark_cfg=light_dark_cfg,
    )

    plot_cumulative_dual(
        meta=meta,
        pokes=both_pokes,
        title=f"Cumulative Nose Pokes (Inner + Outer Sensors) — {meta.source_name}",
        line_label="Both sensors (Inner & Outer) cumulative pokes",
        summary_lines=[
            f"Total duration: {total_hours:.2f} h ({meta.duration_sec:,.1f} s)",
            f"Total confirmed pokes (Both): {len(both_pokes):,}",
            f"Inner thresh: [{meta.inner_lo_v:.3f}, {meta.inner_hi_v:.3f}] V | Outer thresh: [{meta.outer_lo_v:.3f}, {meta.outer_hi_v:.3f}] V",
            f"Rejected outer-only artifacts: {meta.rejected_crazy_outer_events}",
        ],
        output_path=graph_both,
        line_color="#b2182b",
        marker_color="#ef8a62",
        show_markers=True,
        light_dark_cfg=light_dark_cfg,
    )

    plot_inner_hourly_bins(meta, inner_pokes, graph_inner_hourly, light_dark_cfg=light_dark_cfg)
    thirds_stats = compute_dual_thirds(meta, inner_pokes)
    plot_inner_thirds_total(meta, thirds_stats, graph_inner_thirds_total, light_dark_cfg=light_dark_cfg)
    plot_inner_thirds_hourly_rate(meta, thirds_stats, graph_inner_thirds_rate, light_dark_cfg=light_dark_cfg)

    print("\n=== Inner Sensor — Recording Thirds ===")
    for t in thirds_stats:
        print(
            f"  {t['label']:14s} [{t['start_hour']:5.2f}h - {t['end_hour']:5.2f}h]: "
            f"{t['total_pokes']:4d} pokes ({t['pct_of_total']:5.1f}%) | "
            f"{t['pokes_per_hour']:5.1f} pokes/hour ({t['pokes_per_min']:.2f} pokes/min)"
        )

    ld_saved = False
    if light_dark_cfg is not None:
        ld_stats = compute_light_dark_stats(meta, inner_pokes, *light_dark_cfg)
        plot_inner_light_vs_dark(meta, ld_stats, graph_inner_ld)
        ld_saved = True
        print("\n=== Inner Sensor — Dark vs. Light Phase ===")
        for s in ld_stats:
            print(
                f"  {s['phase']:6s} ({s['duration_h']:5.2f} h): "
                f"{s['total_pokes']:4d} pokes ({s['pct']:5.1f}%) | "
                f"{s['pokes_per_hour']:5.1f} pokes/hour"
            )

    plot_total_inner_vs_both(meta, inner_pokes, both_pokes, graph_total_comp)
    plot_cumulative_inner_vs_both(
        meta, inner_pokes, both_pokes, graph_cum_comp, light_dark_cfg=light_dark_cfg
    )

    print("\nSaved outputs:")
    print(f"  Inner CSV          : {inner_csv}")
    print(f"  Both CSV           : {both_csv}")
    print(f"  Graph 1 (Inner Cum): {graph_inner}")
    print(f"  Graph 2 (Both Cum) : {graph_both}")
    print(f"  Graph 3 (Hourly)   : {graph_inner_hourly}")
    print(f"  Graph 4 (Thirds #) : {graph_inner_thirds_total}")
    print(f"  Graph 5 (Thirds /h): {graph_inner_thirds_rate}")
    if ld_saved:
        print(f"  Graph 6 (Light/Drk): {graph_inner_ld}")
    print(f"  Graph 7 (Total Cmp): {graph_total_comp}")
    print(f"  Graph 8 (Cum Cmp)  : {graph_cum_comp}")


if __name__ == "__main__":
    main()
