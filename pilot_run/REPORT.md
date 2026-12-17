# Pilot Run Nose-Poke Analysis Report — `System_Test_Run`

## 1. Recording Summary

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

Extracted CSV table: [`System_Test_Run_pokes.csv`](System_Test_Run_pokes.csv)

---

## 2. Figures

### 1. Cumulative Nose Pokes Over Time
![Cumulative Nose Pokes Over Time](System_Test_Run_graph1_cumulative_pokes.png)

### 2. Average Poke Rate in 100-Second Windows (Start, Middle, End)
![Average Nose-Poke Rate in 100-Second Windows](System_Test_Run_graph2_window_poke_rate.png)

### 3. Average Poke Rate: First, Middle & Last Hour
![Average Nose-Poke Rate: First, Middle & Last Hour](System_Test_Run_graph3_hourly_window_poke_rate.png)

### 4. Average Poke Rate: First, Middle & Last 2 Hours
![Average Nose-Poke Rate: First, Middle & Last 2 Hours](System_Test_Run_graph4_two_hour_window_poke_rate.png)

### 5. Nose Pokes Per Individual Hour (`0–1` to `20–21*`)
![Nose Pokes Per Individual Hour](System_Test_Run_graph5_hourly_bins.png)

### 6. Comparison Across Recording Thirds
![Nose-Poke Comparison by Recording Thirds](System_Test_Run_graph6_thirds_comparison.png)
