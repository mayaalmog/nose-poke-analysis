# Dual-Sensor Nose-Poke Analysis Report — `two mice over night with odor`

## 1. Recording Overview & Detection Parameters

| Parameter / Metric | Value |
| --- | --- |
| Binary format | 12-byte big-endian `float32` header (`>3f`: `1000.0 Hz`, chunk `100.0`, `2` channels) + sample-interleaved big-endian `float64` (`>f8`) |
| Sampling rate | `1000.0 Hz` |
| Recording duration | `88,132.1 s` (**`24.48 hours`**, `88,132,100` frames/channel) |
| Artificial reverse Light/Dark cycle | Start `17:07` \| **Day / Light (`22:00–10:00`)**: `12.00 h` \| **Night / Dark (`10:00–22:00`)**: `12.48 h` |
| Inner sensor (Channel 0, White trace) | Baseline **`4.391 V`** \| Hysteresis threshold: **`4.641 V`** rising (`+0.25 V`), **`4.541 V`** falling (`+0.15 V`) |
| Outer sensor (Channel 1, Red trace) | Baseline **`4.267 V`** \| Hysteresis threshold: **`4.517 V`** rising (`+0.25 V`), **`4.417 V`** falling (`+0.15 V`) |
| Pulse & artifact filtering | Minimum pulse duration **`10 ms`**; outer-only excursions without concurrent inner activation excluded (`0` rejected in this recording out of `236` outer sub-pulses) |
| **Total pokes — Inner sensor** | **`1,427`** (`1,313` inner-only [`92.0%`] + `114` dual-sensor [`8.0%`]) |
| **Total pokes — Inner + Outer combined** | **`114`** (`8.0%` of inner pokes) |
| First poke (Inner sensor) | `200.18 s` (`0.06 h`), duration `147 ms`, peak `4.829 V` |
| Last poke (Inner sensor) | `87,982.59 s` (`24.44 h`), duration `20 ms`, peak `4.752 V` |
| First poke (Inner + Outer combined) | `15,839.24 s` (`4.40 h`), duration `2,374 ms`, inner peak `4.859 V`, outer peak `4.521 V` |
| Last poke (Inner + Outer combined) | `87,967.96 s` (`24.44 h`), duration `3,322 ms`, inner peak `4.854 V`, outer peak `4.832 V` |

### Inner Sensor — Breakdown by Thirds & Lighting Phase

| Time Window | Total Pokes | Share of Total | Average Frequency |
| --- | --- | --- | --- |
| First Third (`0.00–8.16 h` \| `17:07–01:17`) | **480** | `33.6%` | **`58.8` pokes/hour** (`0.98/min`) |
| Middle Third (`8.16–16.32 h` \| `01:17–09:26`) | **392** | `27.5%` | **`48.0` pokes/hour** (`0.80/min`) |
| Last Third (`16.32–24.48 h` \| `09:26–17:36`) | **555** | `38.9%` | **`68.0` pokes/hour** (`1.13/min`) |
| Night / Dark Phase (`10:00–22:00`, `12.48 h`) | **627** | `43.9%` | **`50.2` pokes/hour** |
| Day / Light Phase (`22:00–10:00`, `12.00 h`) | **800** | `56.1%` | **`66.7` pokes/hour** |

### Extracted Data Tables (CSV)
- All Inner Sensor pokes (`1,427` rows): [`two_mice_over_night_with_odor_inner_pokes.csv`](two_mice_over_night_with_odor_inner_pokes.csv)
- Confirmed Inner + Outer Sensor pokes (`114` rows): [`two_mice_over_night_with_odor_both_sensors_pokes.csv`](two_mice_over_night_with_odor_both_sensors_pokes.csv)

---

## 2. Figures

### Graph 1 — Cumulative Nose Pokes Over Time (Inner Sensor)
![Cumulative Nose Pokes Over Time (Inner Sensor)](two_mice_over_night_with_odor_graph1_cumulative_inner.png)

### Graph 2 — Cumulative Nose Pokes Over Time (Inner + Outer Sensors Combined)
![Cumulative Nose Pokes Over Time (Inner + Outer Sensors Combined)](two_mice_over_night_with_odor_graph2_cumulative_both_sensors.png)

### Graph 3 — Number of Nose Pokes Per Individual Hour (`0–1` to `24–25*`) (Inner Sensor)
![Number of Nose Pokes Per Individual Hour (Inner Sensor)](two_mice_over_night_with_odor_graph3_inner_hourly_bins.png)

### Graph 4 — Comparison of Total Nose Pokes by Recording Thirds (Inner Sensor)
![Comparison of Total Nose Pokes by Recording Thirds (Inner Sensor)](two_mice_over_night_with_odor_graph4_inner_thirds_total.png)

### Graph 5 — Average Hourly Nose-Poke Frequency by Recording Thirds (Inner Sensor)
![Average Hourly Nose-Poke Frequency by Recording Thirds (Inner Sensor)](two_mice_over_night_with_odor_graph5_inner_thirds_hourly_rate.png)

### Graph 6 — Average Nose-Poke Frequency: Dark Phase (`10:00–22:00`) vs. Light Phase (`22:00–10:00`) (Inner Sensor)
![Dark vs. Light Phase Comparison (Inner Sensor)](two_mice_over_night_with_odor_graph6_inner_light_vs_dark.png)

### Graph 7 — Comparison of Total Nose Pokes: Inner Sensor vs. Inner + Outer Sensors Combined
![Total Pokes: Inner Sensor vs. Inner + Outer](two_mice_over_night_with_odor_graph7_total_inner_vs_both.png)

### Graph 8 — Comparison of Cumulative Nose-Poke Curves Over Time: Inner Sensor vs. Inner + Outer Sensors Combined
![Cumulative Pokes: Inner vs. Inner + Outer](two_mice_over_night_with_odor_graph8_cumulative_inner_vs_both.png)

---

## 3. Signal Quality Verification — Raw Trace Around the 9.0 h Surge

60-second raw voltage zoom-in (`1000 Hz` recording, `t = 32,470–32,530 s`, `~9.02 h` into the recording) verifying clean simultaneous Inner (`Ch 0`) and Outer (`Ch 1`) beam-break pulses during the active exploration bout:

![Raw Signal Zoom-In During 9.0 h Surge](two_mice_over_night_with_odor_raw_trace_9h_surge.png)
