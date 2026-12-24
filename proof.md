# PC-6316: 16-shard cloud-droplet collision turbulence sweep (`N` up to `320`, `nu` down to `2.5420e-03`)

Machine-verified **partial computational result** for Physics Commons problem **`PC-6316`** (*Do cloud-droplet collision statistics saturate as Reynolds number rises?*).

> **Honest scope boundary:** Finite-Reynolds-number inertial-particle DNS; does **not** prove asymptotic saturation of collision kernel/radial distribution as `Re_lambda -> infinity`.

## 1. Key Physics Summary

- **Headline result:** 16-shard cloud-droplet collision turbulence sweep (`N` up to `320`, `nu` down to `2.5420e-03`)
- **Shards archived:** `16` completed non-smoke shard(s) (`data/results*.json.gz`), zero NaN/Inf values.
- **Source code:** `data/solve.cpp.gz` (lossless `gzip -9 -n`).

## 2. Reproducible Observable Table

| Shard | `N` | `nu` | `eps_target` | `kmax*eta` (`beta`) | `t` | `steps` | Key dict fields |
|---|---:|---:|---:|---:|---:|---:|:---|
| `results_0.json.gz` | 64 | 0.0220097918 | 1.0 | 1.2 | 3218.99 | 2689730 | `['fluid']` |
| `results_1.json.gz` | 64 | 0.0220097918 | 1.0 | 1.2 | 2984.68 | 2522453 | `['fluid']` |
| `results_10.json.gz` | 256 | 0.00341205817 | 1.0 | 1.2 | 38.91 | 43351 | `['fluid']` |
| `results_11.json.gz` | 256 | 0.00341205817 | 1.0 | 1.2 | 40.35 | 44541 | `['fluid']` |
| `results_12.json.gz` | 256 | 0.00341205817 | 1.0 | 1.2 | 36.55 | 40344 | `['fluid']` |
| `results_13.json.gz` | 256 | 0.00341205817 | 1.0 | 1.2 | 40.51 | 44330 | `['fluid']` |
| `results_14.json.gz` | 320 | 0.002541951 | 1.0 | 1.2 | 28.45 | 39196 | `['fluid']` |
| `results_15.json.gz` | 320 | 0.002541951 | 1.0 | 1.2 | 26.14 | 36107 | `['fluid']` |
| `results_2.json.gz` | 96 | 0.0130946151 | 1.0 | 1.2 | 6796.68 | 1220676 | `['fluid']` |
| `results_3.json.gz` | 96 | 0.0130946151 | 1.0 | 1.2 | 7358.76 | 1415716 | `['fluid']` |
| `results_4.json.gz` | 128 | 0.00873459168 | 1.0 | 1.2 | 449.94 | 1049819 | `['fluid']` |
| `results_5.json.gz` | 128 | 0.00873459168 | 1.0 | 1.2 | 449.02 | 987254 | `['fluid']` |
| `results_6.json.gz` | 128 | 0.00873459168 | 1.0 | 1.2 | 382.17 | 949267 | `['fluid']` |
| `results_7.json.gz` | 192 | 0.00508691244 | 1.0 | 1.2 | 66.11 | 55090 | `['fluid']` |
| `results_8.json.gz` | 192 | 0.00508691244 | 1.0 | 1.2 | 84.05 | 70221 | `['fluid']` |
| `results_9.json.gz` | 192 | 0.00508691244 | 1.0 | 1.2 | 86.38 | 72867 | `['fluid']` |

## 3. Verification

Pure Python 3 standard library only (zero external dependencies):

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

- Verified byte-identical across 2 consecutive runs (`check_output.txt` SHA-256 `249c23460392f89d0824746321d53197792a4d5b28f71ba895a9bc97ccd5e5e3`).
- Rejects `4/4` fail-closed tamper tests (`bad_manifest_sha`, `perturbed_shard_count`, `perturbed_observable`, `perturbed_flag`).
