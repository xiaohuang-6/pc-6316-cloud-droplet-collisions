# Verification Log — PC-6316

- Audited all 16 archived shards (`data/results_0.json.gz`–`results_15.json.gz`) and `data/solve.cpp.gz`.
- Withdrew 7 invalid shards (`results_0`–`results_6`, `N = 64, 96, 128`): `N = 64, 128` show `eps_diss = 11.255–24.031` (`rel_budget_err = 13.0–33.0`); `N = 96` freezes at `k = 1` with `Re_lambda = 861.559` (matching theoretical `sqrt(5/(3*nu^3)) = 861.559486`).
- Verified `kz = 0` / `kz = N/2` anti-Hermitian forcing instability in `solve.cpp` (`N = 96` unseeded `3.098e-16 -> 5.860e-16`; `N = 64` seeded `1e-8` grows `1.401e-07 -> 1.654e-06` at `0.259/t`) and archived patched `data/solve_fixed.cpp.gz` (`max_hermitian_err = 0.000e+00` on the same seeded test).
- Noted all 16 shards have `final: false` (checkpoint snapshots near ~11 h wall time); `results_7`–`results_15` ended at `t = 26.14–86.38` before the `t ~ 113–160` blowup onset and pass all stationarity/balance checks.
- Rebuilt `verify.py` (pure Python 3 stdlib, Python 3.6+ compatible) to replace the stop-time check with real physics gates, confirming `9/9` valid PASS, `7/7` withdrawn REJECTED, `342` recomputed group/pair stats verified, and `6/6` tamper tests REJECTED.
- Confirmed byte-identical `check_output.txt` across two consecutive runs (`eed83b4b91edbd1987addf62b0bfd062b2e31a3b29237b8e92559adee60fa942`).
