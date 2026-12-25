# PC-6316: Finite-$Re_\lambda$ Contact Pair Statistics of Settling Cloud Droplets ($Re_\lambda = 92.71$–$139.11$)

Machine-verified **partial computational result** for Physics Commons problem **`PC-6316`** (*Do cloud-droplet collision statistics saturate as Reynolds number rises?*).

> **Revision note & honest scope boundary:**
> - **7 of 16 archived shards (`results_0.json.gz`–`results_6.json.gz`, $N = 64, 96, 128$) are explicitly WITHDRAWN as invalid** (non-stationary energy blowup or frozen $k = 1$ condensate caused by missing conjugate-symmetry enforcement on the $k_z = 0$ plane in `data/solve.cpp.gz`). They remain archived solely for auditability and are rejected by `verify.py`.
> - **9 valid stationary turbulence shards (`results_7.json.gz`–`results_15.json.gz`, $N = 192, 256, 320$)** span only measured $Re_\lambda = 92.713$–$139.107$ (group means $93.72 \pm 1.11$, $117.62 \pm 3.14$, $137.89 \pm 1.72$; run-to-run sample SD, $n = 3, 4, 2$).
> - All conclusions are strictly restricted to $Re_\lambda \in [92.71, 139.11]$ at $\varepsilon_{\text{phys}} = 0.01\,\text{m}^2\,\text{s}^{-3}$ ($100\,\text{cm}^2\,\text{s}^{-3}$). This submission does **not** test or establish asymptotic saturation as $Re_\lambda \to \infty$ or at warm-cloud values.
> - All 16 archived JSON files carry `final: false`, meaning each file is the last 30-minute checkpoint saved near $\sim 11\,\text{h}$ wall time rather than a clean termination snapshot.

## 1. Root Cause & Withdrawal of `results_0`–`results_6` ($N = 64, 96, 128$)

`data/solve.cpp.gz` uses a 3D FFTW real-to-complex pseudo-spectral representation with fixed-power low-$k$ forcing (`famp = eps_target / (2 * Ef)` for $0 < |\mathbf{k}| \le 2.5$), but never re-imposes Hermitian (conjugate) symmetry $\hat{\mathbf{u}}(-k_x, -k_y, k_z) = \hat{\mathbf{u}}^*(k_x, k_y, k_z)$ on the self-conjugate planes $k_z = 0$ and $k_z = N/2$. Any floating-point roundoff creates an anti-Hermitian component on $k_z = 0$ that `fftw_execute_dft_c2r` projects out (so nonlinear transfer ignores it) while the linear forcing term amplifies it exponentially at rate $\approx f_{\text{amp}} - \nu k^2$ and `spec_stats` counts it in $E$, $D$, and $E_f$.

- **Exact $N = 96$ frozen-state prediction:** When the $k = 1$ anti-Hermitian mode dominates, equilibrium requires $f_{\text{amp}} = \nu \cdot 1^2$, giving $E_f = 1/(2\nu)$, $D = 1$, $\lambda = \sqrt{5}$, and $Re_\lambda = \sqrt{5 / (3\nu^3)}$. For `results_2` and `results_3` ($\nu = 0.0130946151$), this predicts **$Re_\lambda = 861.559486$**, matching the frozen late-time history value **`861.559`** (std `0.000`, `1/200` unique samples).
- **Direct reproduction & fix (`data/solve_fixed.cpp.gz`):**
  - Unmodified `solve.cpp` at $N = 96$ (unseeded, `OMP_NUM_THREADS=8`, `cray-fftw/3.3.10.11`) exhibits growing $k_z = 0$ / $k_z = N/2$ relative anti-Hermitian $L_2$ error: `3.098e-16` ($t = 0.337$) $\to$ `4.631e-16` ($t = 0.667$) $\to$ `5.860e-16` ($t = 1.260$).
  - With a seeded `1e-8` anti-Hermitian perturbation at $(\pm 1, 0, 0)$ on $N = 64$, unmodified `solve.cpp` amplifies it $11.8\times$ from `1.401e-07` ($t = 0.550$) to `1.654e-06` ($t = 10.079$), a growth rate of `0.259 / t` (consistent with `~3e-16` roundoff reaching $O(1)$ at $t \sim 113$–$160$, where `results_0`–`results_6` destabilized).
  - `data/solve_fixed.cpp.gz` adds `enforce_hermitian()` on $k_z = 0$ and $k_z = N/2$ (plus zeroing $\mathbf{k} = 0$) and logs `fluid.max_hermitian_err`; on the identical seeded $N = 64$ test it keeps `max_hermitian_err = 0.000e+00` across all 1,486 steps.
- **Why `results_0`–`results_6` are withdrawn rather than rerun:** A local CPU timing benchmark (`OMP_NUM_THREADS=8`, `cray-fftw/3.3.10.11`) with the archived particle counts gives $\sim 0.10\,\text{s/step}$ at $N = 64$ ($N_p = 2\times 10^5$ per species, $\sim 50\,\text{min}$ per shard to $t = 80$) and substantially longer at $N = 96$ ($N_p = 3\times 10^5$) and $N = 128$ ($N_p = 5\times 10^5$). Therefore `results_0`–`results_6` are formally withdrawn from all primary results.
- **Status of retained shards `results_7`–`results_15`:** These 9 shards were also generated with unpatched `data/solve.cpp.gz`, so they are not immune to the bug at arbitrarily long integration times. However, they terminated at $t = 26.14$–$86.38$ (well before the $t \approx 113$–$160$ blowup onset observed in `results_0`–`results_6`; at $t = 86.38$, a `3e-16` seed growing at `0.26–0.30 / t` remains $\lesssim 10^{-4}$ in amplitude and $\lesssim 10^{-8}$ in energy). Every retained shard passes all energy-balance, resolution, stationarity, and contact-pair checks (`eps_diss = 0.993`–`1.008`, `rel_budget_err = 8.44e-5`–`1.18e-4`, `kmax_eta_meas = 1.1988`–`1.2041`, `spec[1]/E = 0.301`–`0.341`, `Re_lambda` late-half std `4.03`–`12.19`).

## 2. Complete Shard Audit Table (9 Valid, 7 Withdrawn)

| Shard | Status | `N` | `seed` | `nu` | `t` | `final` | `eps_diss` | `rel_budget_err` | `kmax*eta` | `Re_lambda` | Tail `Re_lambda` (mean ± SD) | Tail uniq | `spec[1]/E` | `max g` | Note |
|---|---|---:|---:|---:|---:|:---:|---:|---:|---:|---:|:---:|---:|---:|---:|:---|
| `results_0.json.gz` | **WITHDRAWN** | 64 | 100 | 2.20098e-02 | 3218.99 | false | 11.255 | 1.30e+01 | 0.7290 | 217.571 | 218.82 ± 172.85 | 201/201 | 0.683 | 1.97e+06 | budget blowup |
| `results_1.json.gz` | **WITHDRAWN** | 64 | 101 | 2.20098e-02 | 2984.68 | false | 12.253 | 1.49e+01 | 0.7319 | 265.057 | 263.10 ± 189.98 | 200/200 | 0.703 | 1.58e+06 | budget blowup |
| `results_2.json.gz` | **WITHDRAWN** | 96 | 102 | 1.30946e-02 | 6796.68 | false | 1.026 | 1.21e-01 | 1.1958 | 837.954 | 861.56 ± 0.00 | 1/200 | 0.997 | 6.81e+03 | frozen $k=1$ |
| `results_3.json.gz` | **WITHDRAWN** | 96 | 103 | 1.30946e-02 | 7358.76 | false | 1.083 | 3.78e-01 | 1.1899 | 835.786 | 861.56 ± 0.00 | 1/200 | 0.993 | 7.24e+03 | frozen $k=1$ |
| `results_4.json.gz` | **WITHDRAWN** | 128 | 104 | 8.73459e-03 | 449.94 | false | 22.908 | 2.93e+01 | 0.6899 | 143.398 | 178.20 ± 19.64 | 201/201 | 0.439 | 9.61e+04 | budget blowup |
| `results_5.json.gz` | **WITHDRAWN** | 128 | 105 | 8.73459e-03 | 449.02 | false | 16.763 | 2.06e+01 | 0.7201 | 145.278 | 183.05 ± 14.69 | 200/200 | 0.506 | 2.47e+04 | budget blowup |
| `results_6.json.gz` | **WITHDRAWN** | 128 | 106 | 8.73459e-03 | 382.17 | false | 24.031 | 3.30e+01 | 0.7052 | 154.245 | 210.77 ± 31.90 | 199/200 | 0.456 | 7.11e+04 | budget blowup |
| `results_7.json.gz` | VALID | 192 | 107 | 5.08691e-03 | 66.11 | false | 1.002 | 9.15e-05 | 1.2003 | 93.531 | 94.41 ± 4.20 | 189/189 | 0.303 | 13.8 | 3187 pair samples |
| `results_8.json.gz` | VALID | 192 | 108 | 5.08691e-03 | 84.05 | false | 0.997 | 9.53e-05 | 1.2017 | 94.907 | 94.75 ± 4.73 | 192/193 | 0.318 | 13.6 | 4161 pair samples |
| `results_9.json.gz` | VALID | 192 | 109 | 5.08691e-03 | 86.38 | false | 0.997 | 1.18e-04 | 1.2017 | 92.713 | 93.19 ± 4.03 | 184/186 | 0.301 | 14 | 4293 pair samples |
| `results_10.json.gz` | VALID | 256 | 110 | 3.41206e-03 | 38.91 | false | 0.999 | 8.84e-05 | 1.2011 | 117.398 | 116.46 ± 5.22 | 175/176 | 0.325 | 13.4 | 2113 pair samples |
| `results_11.json.gz` | VALID | 256 | 111 | 3.41206e-03 | 40.35 | false | 0.993 | 8.44e-05 | 1.2032 | 114.189 | 114.54 ± 6.78 | 183/184 | 0.301 | 13.4 | 2207 pair samples |
| `results_12.json.gz` | VALID | 256 | 112 | 3.41206e-03 | 36.55 | false | 0.993 | 9.06e-05 | 1.2041 | 121.801 | 124.96 ± 12.19 | 186/187 | 0.341 | 13.2 | 1956 pair samples |
| `results_13.json.gz` | VALID | 256 | 113 | 3.41206e-03 | 40.51 | false | 0.998 | 8.94e-05 | 1.2015 | 117.076 | 114.61 ± 4.37 | 183/184 | 0.311 | 13.4 | 2218 pair samples |
| `results_14.json.gz` | VALID | 320 | 114 | 2.54195e-03 | 28.45 | false | 1.000 | 9.85e-05 | 1.2005 | 136.671 | 138.23 ± 4.09 | 161/162 | 0.316 | 12.9 | 1656 pair samples |
| `results_15.json.gz` | VALID | 320 | 115 | 2.54195e-03 | 26.14 | false | 1.008 | 1.01e-04 | 1.1988 | 139.107 | 133.68 ± 6.59 | 168/169 | 0.317 | 13.1 | 1477 pair samples |

All 9 valid shards use `particles_per_species = 1,000,000`, `beta_kmax_eta = 1.2`, `eps_target = 1.0`, `eps_phys_m2s3 = 0.01`, `mode = 0`, and cover `21.4`–`85.9` large-eddy turnover times after particle relaxation.

## 3. Contact Pair Statistics vs Measured $Re_\lambda$ (Valid Runs Only)

Fixed droplet parameters ($\nu_{\text{air}} = 1.5\times 10^{-5}\,\text{m}^2\,\text{s}^{-1}$, $\rho_p/\rho_f = 1000/1.2$, $g = 9.81\,\text{m}\,\text{s}^{-2}$, $\varepsilon_{\text{phys}} = 0.01\,\text{m}^2\,\text{s}^{-3} = 100\,\text{cm}^2\,\text{s}^{-3}$, giving $\eta_p = 7.622\times 10^{-4}\,\text{m}$, $\tau_{\eta,p} = 0.03873\,\text{s}$, $u_{\eta,p} = 0.01968\,\text{m}\,\text{s}^{-1}$). Contact statistics are accumulated in the finite spherical shell $r \in [0.9R, 1.1R]$ around $R = a_1 + a_2$. Uncertainties are **run-to-run sample standard deviations** (`ddof=1`) across independent seeds: $N = 192$ ($n = 3$, $Re_\lambda = 93.72 \pm 1.11$, range $[92.71, 94.91]$), $N = 256$ ($n = 4$, $Re_\lambda = 117.62 \pm 3.14$, range $[114.19, 121.80]$), $N = 320$ ($n = 2$, $Re_\lambda = 137.89 \pm 1.72$, range $[136.67, 139.11]$).

### 3a. Same-Size Settling Droplets ($a_1 = a_2$, 7 pairs)

| $a$ (µm) | `St` | `Sv` | $R/\eta$ | $g(R)$, $Re_\lambda=93.72$ | $g(R)$, $Re_\lambda=117.62$ | $g(R)$, $Re_\lambda=137.89$ | $\langle|w_r|\rangle/u_\eta$, $93.72$ | $\langle|w_r|\rangle/u_\eta$, $117.62$ | $\langle|w_r|\rangle/u_\eta$, $137.89$ | $\Delta g$ (320−192) | $\Delta\langle|w_r|\rangle/u_\eta$ (320−192) | min cnt |
|---:|---:|---:|---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|---:|
| 10 | 0.03188 | 0.61541 | 0.02624 | 1.280 ± 0.015 | 1.303 ± 0.235 | 1.285 ± 0.131 | 0.00490 ± 0.00020 | 0.00510 ± 0.00021 | 0.00529 ± 0.00084 | +0.005 ± 0.093 (+0.4%) | +0.00038 ± 0.00061 (+7.8%) | 263 |
| 15 | 0.07172 | 1.38466 | 0.03936 | 1.567 ± 0.040 | 1.571 ± 0.072 | 1.658 ± 0.041 | 0.00782 ± 0.00008 | 0.00797 ± 0.00017 | 0.00805 ± 0.00037 | +0.091 ± 0.037 (+5.8%) | +0.00022 ± 0.00027 (+2.8%) | 1120 |
| 20 | 0.12751 | 2.46162 | 0.05248 | 2.153 ± 0.021 | 2.244 ± 0.033 | 2.272 ± 0.176 | 0.01080 ± 0.00013 | 0.01066 ± 0.00019 | 0.01091 ± 0.00010 | +0.119 ± 0.125 (+5.5%) | +0.00011 ± 0.00010 (+1.0%) | 3773 |
| 25 | 0.19923 | 3.84628 | 0.06560 | 3.269 ± 0.031 | 3.293 ± 0.046 | 3.403 ± 0.006 | 0.01364 ± 0.00003 | 0.01374 ± 0.00004 | 0.01364 ± 0.00017 | +0.134 ± 0.019 (+4.1%) | -0.00000 ± 0.00012 (-0.0%) | 10476 |
| 30 | 0.28689 | 5.53865 | 0.07872 | 4.994 ± 0.001 | 5.116 ± 0.126 | 5.239 ± 0.098 | 0.01657 ± 0.00004 | 0.01669 ± 0.00029 | 0.01702 ± 0.00003 | +0.245 ± 0.070 (+4.9%) | +0.00045 ± 0.00003 (+2.7%) | 28208 |
| 40 | 0.51002 | 9.84648 | 0.10496 | 9.494 ± 0.171 | 9.514 ± 0.111 | 9.697 ± 0.125 | 0.02154 ± 0.00003 | 0.02187 ± 0.00025 | 0.02223 ± 0.00049 | +0.203 ± 0.133 (+2.1%) | +0.00069 ± 0.00035 (+3.2%) | 123249 |
| 50 | 0.79691 | 15.38513 | 0.13120 | 13.808 ± 0.167 | 13.366 ± 0.083 | 12.978 ± 0.126 | 0.02245 ± 0.00012 | 0.02311 ± 0.00022 | 0.02411 ± 0.00036 | -0.830 ± 0.131 (-6.0%) | +0.00167 ± 0.00027 (+7.4%) | 321425 |

Note: `Δ(320−192)` uncertainties are Welch-combined standard errors of the group means $\sqrt{\text{SD}_{192}^2/3 + \text{SD}_{320}^2/2}$; `N = 320` has only $n = 2$ runs (1 d.o.f.), and `10+10 µm` has only `263–271` contact-shell counts per run at $N = 320$ (so its `±0.131` SD is count-limited). For `50+50 µm` (`St = 0.79691`, `Sv = 15.38513`), the three $N$ groups do not overlap in either observable: $g(R)$ decreases monotonically by `-6.0%` (`13.808 → 13.366 → 12.978`) while $\langle|w_r|\rangle/u_\eta$ increases monotonically by `+7.4%` (`0.02245 → 0.02311 → 0.02411`). For `10–40 µm`, variations across $Re_\lambda = 93.7$–$137.9$ are smaller (`+0.4%` to `+5.8%` in $g(R)$; `0.0%` to `+7.8%` in $\langle|w_r|\rangle/u_\eta$).

### 3b. Bidisperse Settling Droplet Pairs ($a_1 \neq a_2$, 21 pairs)

| $(a_1, a_2)$ (µm) | $R/\eta$ | $g(R)$, $93.72$ | $g(R)$, $117.62$ | $g(R)$, $137.89$ | $\langle|w_r|\rangle/u_\eta$, $93.72$ | $\langle|w_r|\rangle/u_\eta$, $117.62$ | $\langle|w_r|\rangle/u_\eta$, $137.89$ | $\Delta g$% | $\Delta w$% |
|:---:|---:|:---:|:---:|:---:|:---:|:---:|:---:|---:|---:|
| (10, 15) | 0.03280 | 1.066 ± 0.002 | 1.067 ± 0.026 | 1.036 ± 0.032 | 0.3880 ± 0.0030 | 0.3883 ± 0.0044 | 0.3949 ± 0.0003 | -2.9% | +1.8% |
| (10, 20) | 0.03936 | 1.052 ± 0.003 | 1.049 ± 0.013 | 1.071 ± 0.005 | 0.9347 ± 0.0016 | 0.9331 ± 0.0115 | 0.9403 ± 0.0092 | +1.9% | +0.6% |
| (10, 25) | 0.04592 | 1.031 ± 0.008 | 1.028 ± 0.016 | 1.020 ± 0.015 | 1.6343 ± 0.0065 | 1.6427 ± 0.0071 | 1.6338 ± 0.0223 | -1.0% | -0.0% |
| (10, 30) | 0.05248 | 1.015 ± 0.001 | 1.025 ± 0.007 | 1.036 ± 0.009 | 2.5058 ± 0.0023 | 2.5294 ± 0.0163 | 2.5268 ± 0.0100 | +2.0% | +0.8% |
| (10, 40) | 0.06560 | 1.003 ± 0.003 | 1.002 ± 0.012 | 1.014 ± 0.005 | 4.7293 ± 0.0111 | 4.7336 ± 0.0085 | 4.7354 ± 0.0538 | +1.2% | +0.1% |
| (10, 50) | 0.07872 | 1.001 ± 0.000 | 1.001 ± 0.005 | 1.000 ± 0.014 | 7.5509 ± 0.0065 | 7.5716 ± 0.0167 | 7.5823 ± 0.0385 | -0.2% | +0.4% |
| (15, 20) | 0.04592 | 1.113 ± 0.004 | 1.112 ± 0.023 | 1.125 ± 0.009 | 0.5471 ± 0.0015 | 0.5465 ± 0.0038 | 0.5474 ± 0.0002 | +1.1% | +0.1% |
| (15, 25) | 0.05248 | 1.061 ± 0.005 | 1.058 ± 0.015 | 1.069 ± 0.017 | 1.2598 ± 0.0070 | 1.2619 ± 0.0030 | 1.2672 ± 0.0158 | +0.7% | +0.6% |
| (15, 30) | 0.05904 | 1.037 ± 0.005 | 1.037 ± 0.007 | 1.050 ± 0.008 | 2.1299 ± 0.0045 | 2.1335 ± 0.0167 | 2.1358 ± 0.0170 | +1.3% | +0.3% |
| (15, 40) | 0.07216 | 1.002 ± 0.002 | 1.004 ± 0.004 | 1.006 ± 0.020 | 4.3559 ± 0.0052 | 4.3420 ± 0.0243 | 4.3195 ± 0.0321 | +0.3% | -0.8% |
| (15, 50) | 0.08528 | 1.002 ± 0.001 | 0.998 ± 0.004 | 1.003 ± 0.008 | 7.1781 ± 0.0072 | 7.1746 ± 0.0228 | 7.1998 ± 0.0147 | +0.1% | +0.3% |
| (20, 25) | 0.05904 | 1.143 ± 0.003 | 1.139 ± 0.008 | 1.166 ± 0.016 | 0.7151 ± 0.0010 | 0.7162 ± 0.0020 | 0.7089 ± 0.0015 | +2.1% | -0.9% |
| (20, 30) | 0.06560 | 1.061 ± 0.004 | 1.063 ± 0.005 | 1.060 ± 0.005 | 1.6015 ± 0.0020 | 1.6036 ± 0.0077 | 1.5981 ± 0.0021 | -0.1% | -0.2% |
| (20, 40) | 0.07872 | 1.007 ± 0.002 | 1.013 ± 0.001 | 1.010 ± 0.001 | 3.8265 ± 0.0098 | 3.8408 ± 0.0104 | 3.8196 ± 0.0245 | +0.3% | -0.2% |
| (20, 50) | 0.09184 | 1.002 ± 0.001 | 1.001 ± 0.005 | 0.994 ± 0.011 | 6.6372 ± 0.0032 | 6.6441 ± 0.0220 | 6.6184 ± 0.0232 | -0.8% | -0.3% |
| (25, 30) | 0.07216 | 1.167 ± 0.001 | 1.171 ± 0.011 | 1.184 ± 0.003 | 0.8963 ± 0.0009 | 0.8969 ± 0.0046 | 0.8995 ± 0.0016 | +1.5% | +0.4% |
| (25, 40) | 0.08528 | 1.015 ± 0.002 | 1.018 ± 0.004 | 1.018 ± 0.008 | 3.1676 ± 0.0056 | 3.1663 ± 0.0241 | 3.1552 ± 0.0031 | +0.4% | -0.4% |
| (25, 50) | 0.09840 | 1.002 ± 0.001 | 0.998 ± 0.007 | 0.997 ± 0.003 | 5.9812 ± 0.0106 | 6.0008 ± 0.0179 | 5.9836 ± 0.0050 | -0.5% | +0.0% |
| (30, 40) | 0.09184 | 1.055 ± 0.002 | 1.063 ± 0.003 | 1.056 ± 0.001 | 2.3203 ± 0.0007 | 2.3174 ± 0.0070 | 2.3183 ± 0.0071 | +0.2% | -0.1% |
| (30, 50) | 0.10496 | 1.006 ± 0.004 | 1.002 ± 0.005 | 1.002 ± 0.000 | 5.1863 ± 0.0081 | 5.1988 ± 0.0090 | 5.1999 ± 0.0108 | -0.4% | +0.3% |
| (40, 50) | 0.11808 | 1.086 ± 0.003 | 1.087 ± 0.008 | 1.084 ± 0.005 | 2.9857 ± 0.0024 | 2.9947 ± 0.0023 | 2.9947 ± 0.0159 | -0.2% | +0.3% |

For all 21 bidisperse pairs, differential gravitational settling dominates $\langle|w_r|\rangle/u_\eta$ (varying by only `-0.9%` to `+1.8%` across $Re_\lambda = 93.7$–$137.9$, close to the isotropic differential-settling baseline $\frac{1}{2}|S_{v,1}-S_{v,2}|$ plus weak turbulent increment), and contact clustering remains modest ($g(R) \in [0.994, 1.184]$, changing by `-2.9%` to `+2.1%`).

## 4. Comparison with Rosa et al. (2013) & Honest Scope Limits

- **Literature benchmark:** Rosa, Parishani, Ayala, Grabowski & Wang (2013), *Kinematic and dynamic collision statistics of cloud droplets from high-resolution simulations*, *New J. Phys.* **15**, 045032 ([doi:10.1088/1367-2630/15/4/045032](https://doi.org/10.1088/1367-2630/15/4/045032)), simulated cloud droplets up to $R_\lambda \approx 500$ using a scalable hybrid DNS approach (including same-size droplets of radii 10–60 µm at $\varepsilon = 400\,\text{cm}^2\,\text{s}^{-3} = 0.04\,\text{m}^2\,\text{s}^{-3}$, power-law extrapolation to contact, deterministic vs stochastic forcing comparisons, and geometric and hydrodynamic interactions including gravity).
- **What this submission does NOT add:** It does **not** extend the $Re_\lambda$ frontier (its valid range $Re_\lambda = 92.71$–$139.11$ sits well inside Rosa et al.'s range up to $\approx 500$ and far below warm-cloud values), does **not** include hydrodynamic interactions or two-way coupling, does **not** perform $r \to R^+$ power-law extrapolation (it reports finite $[0.9R, 1.1R]$ shell averages), and does **not** establish whether collision statistics asymptotically saturate as $Re_\lambda \to \infty$.
- **What this submission DOES add:** A compact, self-contained, fully archived and machine-verified open dataset at $\varepsilon_{\text{phys}} = 0.01\,\text{m}^2\,\text{s}^{-3}$ ($100\,\text{cm}^2\,\text{s}^{-3}$) with independent-seed run-to-run uncertainties across all 28 droplet pairs (7 same-size + 21 bidisperse, `10–50 µm`), full spectral/history diagnostics, a documented root-cause analysis and fix (`data/solve_fixed.cpp.gz`) for a $k_z = 0$ Hermitian-symmetry forcing instability, and a fail-closed physics verifier (`verify.py`) that rejects all 7 invalid shards.
- **Modeling caveats:** One-way coupled point particles with linear Stokes drag and gravity (no hydrodynamic disturbance, no nonlinear drag correction, no coalescence/removal); `final: false` checkpoint snapshots; `n = 2` independent seeds at $N = 320$; finite contact shell `[0.9R, 1.1R]`; low contact counts (`263–271`/run) for `10+10 µm` at $N = 320$; unpatched `solve.cpp` used to generate `results_7`–`results_15` (safe here because $t_{\text{end}} \le 86.38 < 113$, verified by energy balance and stationarity checks).

## 5. Verification

Pure Python 3 standard library only (Python 3.6+ compatible, zero external dependencies):

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

- Verifies SHA-256 and byte counts (compressed and decompressed) for all `19` files in `data/manifest.json` (including `data/solve.cpp.gz` and `data/solve_fixed.cpp.gz`).
- Applies real physics gates (energy balance `|eps_diss - 1| <= 0.05`, `rel_budget_err <= 1e-3`, `|kmax*eta - 1.2| <= 0.05`, `spec[1]/E <= 0.6`, non-frozen/stationary `Re_lambda_history`, fluid formula self-consistency, sampling duration `>= 15` eddy turnovers, `pair_samples >= 1000`, contact-shell count/positivity/unit/kernel checks) to **all 16 shards**: confirms `9/9` valid shards PASS and `7/7` withdrawn shards FAIL.
- Recomputes all `342` group/pair run-to-run means and SDs directly from `data/results_7..15.json.gz` and asserts agreement with `summary.json`.
- Rejects `6/6` fail-closed tamper tests (`bad_manifest_sha`, `perturbed_shard_count`, `perturbed_budget_err`, `perturbed_frozen_re`, `perturbed_contact_g`, `perturbed_withdraw_accept`).
- Byte-identical across 2 consecutive runs (`check_output.txt` SHA-256 `eed83b4b91edbd1987addf62b0bfd062b2e31a3b29237b8e92559adee60fa942`).
