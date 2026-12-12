# Mouse Nose-Poke Analysis (`.DAT` Olfactory Behavior Recording)

Python pipeline for extracting analog nose-poke events from 24-hour LabVIEW / NI-DAQ `.DAT` recordings (olfactory hole-poke paradigm, LEC / Alzheimer's research), exporting detected events to CSV, and generating temporal analysis figures.

---

## Recording Summary — `System_Test_Run`

| Parameter / Metric | Value |
| --- | --- |
| Binary format | 12-byte big-endian `float32` header (`>3f`: `1000.0 Hz`, chunk `100.0`, ch/param `6.0`) + big-endian `float64` (`>f8`) voltage trace |
| Sampling rate | `1000.0 Hz` |
| Total samples / duration | `72,679,500` samples (`72,679.5 s` ≈ `20.19 hours`) |
| Baseline voltage (median) | `4.4211 V` (ADC step ≈ `0.0051 V`) |
| Detection threshold | `4.5711 V` (`baseline + 0.15 V`, minimum pulse duration `5 ms`) |
| **Total cumulative pokes** | **35** |
| First poke | `5.74 s` (`0.0016 h`), duration `430 ms`, peak `4.885 V` |
| Last poke | `4,358.61 s` (`1.2107 h`), duration `70 ms`, peak `4.859 V` |
| First / Middle / Last 100 s | `1` / `0` / `0` pokes per 100 s |
| First / Middle / Last 1 hour | `1` / `0` / `0` pokes per hour |
| First / Middle / Last 2 hours | `17.5` (`35` total) / `0.0` / `0.0` pokes per hour |
| First / Middle / Last Third (`6.73 h` each) | `5.20` (`35` pokes, `100%`) / `0.00` / `0.00` pokes per hour |

> **Note on this recording:** All 35 detected events occur within the first `1.21` hours (`1` poke at `5.74 s` and a rapid `34`-pulse burst at `4,351.1–4,358.7 s`, ~`5.4 Hz`), with `0` beam-breaks detected during the remaining ~`19` hours. Extracted event timestamps and durations are available in [`System_Test_Run_pokes.csv`](System_Test_Run_pokes.csv).

---

## Generated Figures

### 1. Cumulative Nose Pokes Over Time
![Cumulative Nose Pokes Over Time](System_Test_Run_graph1_cumulative_pokes.png)

### 2. Average Poke Rate in 100-Second Windows (Start, Middle, End)
![Average Nose-Poke Rate in 100-Second Windows](System_Test_Run_graph2_window_poke_rate.png)

### 3. Average Poke Rate: First, Middle & Last Hour
![Average Nose-Poke Rate: First, Middle & Last Hour](System_Test_Run_graph3_hourly_window_poke_rate.png)

### 4. Average Poke Rate: First, Middle & Last 2 Hours
![Average Nose-Poke Rate: First, Middle & Last 2 Hours](System_Test_Run_graph4_two_hour_window_poke_rate.png)

### 5. Nose Pokes Per Individual Hour (`0–1` to `20–21`)
![Nose Pokes Per Individual Hour](System_Test_Run_graph5_hourly_bins.png)

### 6. Comparison Across Recording Thirds
![Nose-Poke Comparison by Recording Thirds](System_Test_Run_graph6_thirds_comparison.png)

---

## Usage

Install dependencies:
```bash
pip install -r requirements.txt
```

Run on any raw `.DAT` file or `.zip` archive containing a `.DAT` file:
```bash
python analyze_pokes.py path/to/recording.DAT
```

### Optional CLI Arguments
- `--out-dir <DIR>`: Output folder for CSV and PNGs (default: same folder as input file).
- `--threshold-offset <V>`: Voltage rise above median baseline required to detect a poke (default: `0.15` V).
- `--min-duration-ms <MS>`: Minimum pulse duration in milliseconds to filter single-sample ADC glitches (default: `5.0` ms).
- `--min-inter-poke-ms <MS>`: Optional debounce interval in ms to merge rapid bursts into a single poke bout (default: `0.0` ms).
- `--window-sec <SEC>`: Short window duration for Graph 2 (default: `100.0` s).
- `--label <NAME>`: Optional custom label used for output filenames and plot titles (default: input filename).

*(Raw `.DAT` files are excluded from version control via `.gitignore` due to file size.)*
