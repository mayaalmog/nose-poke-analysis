# Mouse Nose-Poke Analysis (`.DAT` Olfactory Behavior Recordings)

Python pipelines for extracting analog nose-poke events from 24-hour LabVIEW / NI-DAQ `.DAT` recordings (olfactory hole-poke paradigm, LEC / Alzheimer's research), exporting detected events to CSV, and generating temporal & circadian analysis figures.

---

## Comparison — With Odor vs. Without Odor (Inner Sensor Only)

Full comparison report: [`comparison_with_and_without_odor/REPORT.md`](comparison_with_and_without_odor/REPORT.md) | Script: [`compare_odor_vs_no_odor.py`](compare_odor_vs_no_odor.py)

| Condition | Duration | Total Pokes (Inner) | Mean Rate | Start Time |
| --- | --- | --- | --- | --- |
| **With Odor** | `24.48 h` | **1,427** | `58.3 pokes/h` | `17:07` |
| **Without Odor** | `24.61 h` | **2,071** | `84.2 pokes/h` | `17:39` |

### Cumulative Nose Pokes: With Odor vs. Without Odor (Clock-Aligned with Day/Night Cycle)
![Cumulative Nose Pokes (Inner Sensor): With Odor vs. Without Odor](comparison_with_and_without_odor/comparison_graph1_cumulative_with_vs_without_odor.png)

### Total Cumulative Nose Pokes: With Odor vs. Without Odor
![Total Cumulative Nose Pokes (Inner Sensor): With Odor vs. Without Odor](comparison_with_and_without_odor/comparison_graph2_total_pokes_bar_with_vs_without_odor.png)

---

## Experiment 3 — `two mice over night without odor` (Dual-Sensor: Inner & Outer)

Full report: [`two_mice_over_night_without_odor/REPORT.md`](two_mice_over_night_without_odor/REPORT.md) | Script: [`analyze_dual_sensor.py`](analyze_dual_sensor.py)

| Parameter / Metric | Value |
| --- | --- |
| Format / Sampling rate | 2-channel sample-interleaved `>f8` at `1000.0 Hz` (`88,594,700` frames/ch) |
| Recording duration | **`24.61 hours`** (`88,594.7 s`, started `17:39`) |
| Artificial Light/Dark cycle | **Day / Light (`22:00–10:00`)**: `12.00 h` \| **Night / Dark (`10:00–22:00`)**: `12.61 h` |
| Inner sensor (Ch 0) | Baseline `4.375 V` \| Hysteresis `[4.525, 4.625] V` \| **`2,071` pokes** |
| Outer sensor (Ch 1) | Baseline `4.287 V` \| Hysteresis `[4.437, 4.537] V` \| **`201` dual-sensor pokes (`9.7%`)** (`1` outer artifact rejected) |
| First / Last poke (Inner) | `4.93 s` (`274 ms`, `4.844 V`) \| `88,540.36 s` / `24.59 h` (`2,590 ms`, `4.854 V`) |
| Inner Thirds (1st / 2nd / 3rd) | `1,589` (`193.7/h`, `76.7%`) \| `191` (`23.3/h`, `9.2%`) \| `291` (`35.5/h`, `14.1%`) |
| Inner Dark vs. Light Phase | Dark: `1,388` (`110.1/h`, `67.0%`) \| Light: `683` (`56.9/h`, `33.0%`) |

**Extracted CSV tables:**
- [`two_mice_over_night_without_odor_inner_pokes.csv`](two_mice_over_night_without_odor/two_mice_over_night_without_odor_inner_pokes.csv)
- [`two_mice_over_night_without_odor_both_sensors_pokes.csv`](two_mice_over_night_without_odor/two_mice_over_night_without_odor_both_sensors_pokes.csv)

### Graph 1 — Cumulative Nose Pokes Over Time (Inner Sensor)
![Cumulative Nose Pokes Over Time (Inner Sensor)](two_mice_over_night_without_odor/two_mice_over_night_without_odor_graph1_cumulative_inner.png)

### Graph 2 — Cumulative Nose Pokes Over Time (Inner + Outer Sensors Combined)
![Cumulative Nose Pokes Over Time (Inner + Outer Sensors Combined)](two_mice_over_night_without_odor/two_mice_over_night_without_odor_graph2_cumulative_both_sensors.png)

### Graph 3 — Number of Nose Pokes Per Individual Hour (`0–1` to `24–25*`) (Inner Sensor)
![Number of Nose Pokes Per Individual Hour (Inner Sensor)](two_mice_over_night_without_odor/two_mice_over_night_without_odor_graph3_inner_hourly_bins.png)

### Graph 4 — Comparison of Total Nose Pokes by Recording Thirds (Inner Sensor)
![Comparison of Total Nose Pokes by Recording Thirds (Inner Sensor)](two_mice_over_night_without_odor/two_mice_over_night_without_odor_graph4_inner_thirds_total.png)

### Graph 5 — Average Hourly Nose-Poke Frequency by Recording Thirds (Inner Sensor)
![Average Hourly Nose-Poke Frequency by Recording Thirds (Inner Sensor)](two_mice_over_night_without_odor/two_mice_over_night_without_odor_graph5_inner_thirds_hourly_rate.png)

### Graph 6 — Dark Phase (`10:00–22:00`) vs. Light Phase (`22:00–10:00`) (Inner Sensor)
![Dark vs. Light Phase Comparison (Inner Sensor)](two_mice_over_night_without_odor/two_mice_over_night_without_odor_graph6_inner_light_vs_dark.png)

### Graph 7 — Comparison of Total Nose Pokes: Inner Sensor vs. Inner + Outer Sensors Combined
![Total Pokes: Inner Sensor vs. Inner + Outer](two_mice_over_night_without_odor/two_mice_over_night_without_odor_graph7_total_inner_vs_both.png)

### Graph 8 — Cumulative Curves Comparison: Inner Sensor vs. Inner + Outer Sensors Combined
![Cumulative Pokes: Inner vs. Inner + Outer](two_mice_over_night_without_odor/two_mice_over_night_without_odor_graph8_cumulative_inner_vs_both.png)

---

## Experiment 2 — `two mice over night with odor` (Dual-Sensor: Inner & Outer)

Full report: [`two_mice_over_night_with_odor/REPORT.md`](two_mice_over_night_with_odor/REPORT.md) | Script: [`analyze_dual_sensor.py`](analyze_dual_sensor.py)

| Parameter / Metric | Value |
| --- | --- |
| Format / Sampling rate | 2-channel sample-interleaved `>f8` at `1000.0 Hz` (`88,132,100` frames/ch) |
| Recording duration | **`24.48 hours`** (`88,132.1 s`, started `17:07`) |
| Artificial Light/Dark cycle | **Day / Light (`22:00–10:00`)**: `12.00 h` \| **Night / Dark (`10:00–22:00`)**: `12.48 h` |
| Inner sensor (Ch 0) | Baseline `4.391 V` \| Hysteresis `[4.541, 4.641] V` \| **`1,427` pokes** |
| Outer sensor (Ch 1) | Baseline `4.267 V` \| Hysteresis `[4.417, 4.517] V` \| **`114` dual-sensor pokes (`8.0%`)** |
| First / Last poke (Inner) | `200.18 s` (`147 ms`, `4.829 V`) \| `87,982.59 s` / `24.44 h` (`20 ms`, `4.752 V`) |
| Inner Thirds (1st / 2nd / 3rd) | `480` (`58.8/h`) \| `392` (`48.0/h`) \| `555` (`68.0/h`) |
| Inner Dark vs. Light Phase | Dark: `627` (`50.2/h`) \| Light: `800` (`66.7/h`) |

**Extracted CSV tables:**
- [`two_mice_over_night_with_odor_inner_pokes.csv`](two_mice_over_night_with_odor/two_mice_over_night_with_odor_inner_pokes.csv)
- [`two_mice_over_night_with_odor_both_sensors_pokes.csv`](two_mice_over_night_with_odor/two_mice_over_night_with_odor_both_sensors_pokes.csv)

### Graph 1 — Cumulative Nose Pokes Over Time (Inner Sensor)
![Cumulative Nose Pokes Over Time (Inner Sensor)](two_mice_over_night_with_odor/two_mice_over_night_with_odor_graph1_cumulative_inner.png)

### Graph 2 — Cumulative Nose Pokes Over Time (Inner + Outer Sensors Combined)
![Cumulative Nose Pokes Over Time (Inner + Outer Sensors Combined)](two_mice_over_night_with_odor/two_mice_over_night_with_odor_graph2_cumulative_both_sensors.png)

### Graph 3 — Number of Nose Pokes Per Individual Hour (`0–1` to `24–25*`) (Inner Sensor)
![Number of Nose Pokes Per Individual Hour (Inner Sensor)](two_mice_over_night_with_odor/two_mice_over_night_with_odor_graph3_inner_hourly_bins.png)

### Graph 4 — Comparison of Total Nose Pokes by Recording Thirds (Inner Sensor)
![Comparison of Total Nose Pokes by Recording Thirds (Inner Sensor)](two_mice_over_night_with_odor/two_mice_over_night_with_odor_graph4_inner_thirds_total.png)

### Graph 5 — Average Hourly Nose-Poke Frequency by Recording Thirds (Inner Sensor)
![Average Hourly Nose-Poke Frequency by Recording Thirds (Inner Sensor)](two_mice_over_night_with_odor/two_mice_over_night_with_odor_graph5_inner_thirds_hourly_rate.png)

### Graph 6 — Dark Phase (`10:00–22:00`) vs. Light Phase (`22:00–10:00`) (Inner Sensor)
![Dark vs. Light Phase Comparison (Inner Sensor)](two_mice_over_night_with_odor/two_mice_over_night_with_odor_graph6_inner_light_vs_dark.png)

### Graph 7 — Comparison of Total Nose Pokes: Inner Sensor vs. Inner + Outer Sensors Combined
![Total Pokes: Inner Sensor vs. Inner + Outer](two_mice_over_night_with_odor/two_mice_over_night_with_odor_graph7_total_inner_vs_both.png)

### Graph 8 — Cumulative Curves Comparison: Inner Sensor vs. Inner + Outer Sensors Combined
![Cumulative Pokes: Inner vs. Inner + Outer](two_mice_over_night_with_odor/two_mice_over_night_with_odor_graph8_cumulative_inner_vs_both.png)

### Raw Signal QC Verification (9.0 h Surge, 60-second zoom-in)
![Raw Signal Zoom-In During 9.0 h Surge](two_mice_over_night_with_odor/two_mice_over_night_with_odor_raw_trace_9h_surge.png)

---

## Experiment 1 — Pilot Run (`System_Test_Run`, Single-Channel Recording)

Full report: [`pilot_run/REPORT.md`](pilot_run/REPORT.md) | Script: [`analyze_pokes.py`](analyze_pokes.py) | CSV: [`pilot_run/System_Test_Run_pokes.csv`](pilot_run/System_Test_Run_pokes.csv)

| Parameter / Metric | Value |
| --- | --- |
| Sampling rate / duration | `1000.0 Hz`, `72,679,500` samples (`72,679.5 s` ≈ `20.19 hours`) |
| Baseline / Threshold | `4.4211 V` / `4.5711 V` (`baseline + 0.15 V`, min duration `5 ms`) |
| **Total cumulative pokes** | **35** (`1` poke at `5.74 s`, `34`-pulse burst at `4,351.1–4,358.7 s`) |
| First / Middle / Last 100 s | `1` / `0` / `0` pokes per 100 s |
| First / Middle / Last 1 hour | `1` / `0` / `0` pokes per hour |
| First / Middle / Last 2 hours | `17.5` (`35` total) / `0.0` / `0.0` pokes per hour |
| First / Middle / Last Third (`6.73 h` each) | `5.20` (`35` pokes, `100%`) / `0.00` / `0.00` pokes per hour |

<details>
<summary>Show <code>pilot_run</code> (<code>System_Test_Run</code>) Figures (6 plots)</summary>

#### 1. Cumulative Nose Pokes Over Time
![Cumulative Nose Pokes Over Time](pilot_run/System_Test_Run_graph1_cumulative_pokes.png)

#### 2. Average Poke Rate in 100-Second Windows
![Average Nose-Poke Rate in 100-Second Windows](pilot_run/System_Test_Run_graph2_window_poke_rate.png)

#### 3. Average Poke Rate: First, Middle & Last Hour
![Average Nose-Poke Rate: First, Middle & Last Hour](pilot_run/System_Test_Run_graph3_hourly_window_poke_rate.png)

#### 4. Average Poke Rate: First, Middle & Last 2 Hours
![Average Nose-Poke Rate: First, Middle & Last 2 Hours](pilot_run/System_Test_Run_graph4_two_hour_window_poke_rate.png)

#### 5. Nose Pokes Per Individual Hour
![Nose Pokes Per Individual Hour](pilot_run/System_Test_Run_graph5_hourly_bins.png)

#### 6. Comparison Across Recording Thirds
![Nose-Poke Comparison by Recording Thirds](pilot_run/System_Test_Run_graph6_thirds_comparison.png)

</details>

---

## Usage

Install dependencies:
```bash
pip install -r requirements.txt
```

Run on a **2-channel** (Inner + Outer sensor) `.DAT` or `.zip` recording:
```bash
python analyze_dual_sensor.py path/to/recording.DAT --label "two mice over night with odor" --light-on 22:00 --light-off 10:00
```

Run on a **1-channel** `.DAT` or `.zip` recording:
```bash
python analyze_pokes.py path/to/recording.DAT --label System_Test_Run
```

*(Raw `.DAT` and `.zip` files are excluded from version control via `.gitignore` due to file size.)*
