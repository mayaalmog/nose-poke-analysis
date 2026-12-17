# Dual-Sensor Nose-Poke Analysis Report — `two mice over night without odor`

## 1. Recording Overview & Detection Parameters

| Parameter / Metric | Value |
| --- | --- |
| Binary format | 12-byte big-endian `float32` header (`>3f`: `1000.0 Hz`, chunk `100.0`, `2` channels) + sample-interleaved big-endian `float64` (`>f8`) |
| Sampling rate | `1000.0 Hz` |
| Recording duration | `88,594.7 s` (**`24.61 hours`**, `88,594,700` frames/channel) |
| Artificial reverse Light/Dark cycle | Start `17:39` \| **Day / Light (`22:00–10:00`)**: `12.00 h` \| **Night / Dark (`10:00–22:00`)**: `12.61 h` |
| Inner sensor (Channel 0, White trace) | Baseline **`4.375 V`** \| Hysteresis threshold: **`4.625 V`** rising (`+0.25 V`), **`4.525 V`** falling (`+0.15 V`) |
| Outer sensor (Channel 1, Red trace) | Baseline **`4.287 V`** \| Hysteresis threshold: **`4.537 V`** rising (`+0.25 V`), **`4.437 V`** falling (`+0.15 V`) |
| Pulse & artifact filtering | Minimum pulse duration **`10 ms`**; outer-only excursions without concurrent inner activation excluded (`1` rejected out of `441` outer sub-pulses) |
| **Total pokes — Inner sensor** | **`2,071`** (`1,870` inner-only [`90.3%`] + `201` dual-sensor [`9.7%`]) |
| **Total pokes — Inner + Outer combined** | **`201`** (`9.7%` of inner pokes) |
| First poke (Inner sensor) | `4.93 s` (`0.0014 h`), duration `274 ms`, peak `4.844 V` |
| Last poke (Inner sensor) | `88,540.36 s` (`24.59 h`), duration `2,590 ms`, peak `4.854 V` |
| First poke (Inner + Outer combined) | `102.97 s` (`0.03 h`), duration `2,888 ms`, inner peak `4.854 V`, outer peak `4.822 V` |
| Last poke (Inner + Outer combined) | `87,435.84 s` (`24.29 h`), duration `4,286 ms`, inner peak `4.854 V`, outer peak `4.623 V` |

### Inner Sensor — Breakdown by Thirds & Lighting Phase

| Time Window | Total Pokes | Share of Total | Average Frequency |
| --- | --- | --- | --- |
| First Third (`0.00–8.20 h` \| `17:39–01:51`) | **1,589** | `76.7%` | **`193.7` pokes/hour** (`3.23/min`) |
| Middle Third (`8.20–16.41 h` \| `01:51–10:04`) | **191** | `9.2%` | **`23.3` pokes/hour** (`0.39/min`) |
| Last Third (`16.41–24.61 h` \| `10:04–18:16`) | **291** | `14.1%` | **`35.5` pokes/hour** (`0.59/min`) |
| Night / Dark Phase (`10:00–22:00`, `12.61 h`) | **1,388** | `67.0%` | **`110.1` pokes/hour** |
| Day / Light Phase (`22:00–10:00`, `12.00 h`) | **683** | `33.0%` | **`56.9` pokes/hour** |

### Extracted Data Tables (CSV)
- All Inner Sensor pokes (`2,071` rows): [`two_mice_over_night_without_odor_inner_pokes.csv`](two_mice_over_night_without_odor_inner_pokes.csv)
- Confirmed Inner + Outer Sensor pokes (`201` rows): [`two_mice_over_night_without_odor_both_sensors_pokes.csv`](two_mice_over_night_without_odor_both_sensors_pokes.csv)

---

## 2. Figures

### Graph 1 — Cumulative Nose Pokes Over Time (Inner Sensor)
![Cumulative Nose Pokes Over Time (Inner Sensor)](two_mice_over_night_without_odor_graph1_cumulative_inner.png)

### Graph 2 — Cumulative Nose Pokes Over Time (Inner + Outer Sensors Combined)
![Cumulative Nose Pokes Over Time (Inner + Outer Sensors Combined)](two_mice_over_night_without_odor_graph2_cumulative_both_sensors.png)

### Graph 3 — Number of Nose Pokes Per Individual Hour (`0–1` to `24–25*`) (Inner Sensor)
![Number of Nose Pokes Per Individual Hour (Inner Sensor)](two_mice_over_night_without_odor_graph3_inner_hourly_bins.png)

### Graph 4 — Comparison of Total Nose Pokes by Recording Thirds (Inner Sensor)
![Comparison of Total Nose Pokes by Recording Thirds (Inner Sensor)](two_mice_over_night_without_odor_graph4_inner_thirds_total.png)

### Graph 5 — Average Hourly Nose-Poke Frequency by Recording Thirds (Inner Sensor)
![Average Hourly Nose-Poke Frequency by Recording Thirds (Inner Sensor)](two_mice_over_night_without_odor_graph5_inner_thirds_hourly_rate.png)

### Graph 6 — Average Nose-Poke Frequency: Dark Phase (`10:00–22:00`) vs. Light Phase (`22:00–10:00`) (Inner Sensor)
![Dark vs. Light Phase Comparison (Inner Sensor)](two_mice_over_night_without_odor_graph6_inner_light_vs_dark.png)

### Graph 7 — Comparison of Total Nose Pokes: Inner Sensor vs. Inner + Outer Sensors Combined
![Total Pokes: Inner Sensor vs. Inner + Outer](two_mice_over_night_without_odor_graph7_total_inner_vs_both.png)

### Graph 8 — Comparison of Cumulative Nose-Poke Curves Over Time: Inner Sensor vs. Inner + Outer Sensors Combined
![Cumulative Pokes: Inner vs. Inner + Outer](two_mice_over_night_without_odor_graph8_cumulative_inner_vs_both.png)
