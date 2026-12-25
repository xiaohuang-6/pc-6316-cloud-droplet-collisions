# PC-6316 — Partial Computational Result (Revised)

Machine-verified **partial result** for Physics Commons **`PC-6316`** (*Do cloud-droplet collision statistics saturate as Reynolds number rises?*):

- **Valid runs (9 shards):** `data/results_7.json.gz`–`data/results_15.json.gz` (`N = 192, 256, 320`; measured `Re_lambda = 92.713–139.107`; group means `93.72 ± 1.11`, `117.62 ± 3.14`, `137.89 ± 1.72`; `eps_diss = 0.993–1.008`, `rel_budget_err <= 1.18e-4`).
- **Withdrawn invalid runs (7 shards):** `data/results_0.json.gz`–`data/results_6.json.gz` (`N = 64, 96, 128`) are explicitly withdrawn due to non-stationary energy blowup (`N = 64, 128`) or a frozen `k = 1` condensate at `Re_lambda = 861.559` (`N = 96`), traced to missing conjugate-symmetry enforcement on `kz = 0` / `kz = N/2` in `data/solve.cpp.gz` (patched in `data/solve_fixed.cpp.gz`).
- **Scope:** Strictly limited to `Re_lambda = 92.71–139.11` at `eps_phys = 0.01 m^2/s^3` (`100 cm^2/s^3`), below Rosa et al. (2013) (`doi:10.1088/1367-2630/15/4/045032`, `Re_lambda ~ 500`). Does **not** test asymptotic saturation.
- See [`proof.md`](proof.md) for full shard audits, same-size and bidisperse contact `g(R)` and `<|w_r|>/u_eta` tables with run-to-run uncertainties, root-cause diagnostics, and Rosa et al. (2013) comparison.
- Reproduce with `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (`check_output.txt` SHA-256 `eed83b4b91edbd1987addf62b0bfd062b2e31a3b29237b8e92559adee60fa942`, byte-identical across 2 runs, `9` valid PASS, `7/7` withdrawn REJECTED, `6/6` tamper tests REJECTED).
