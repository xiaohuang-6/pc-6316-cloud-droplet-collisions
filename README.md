# PC-6316 — Partial Computational Result

Machine-verified partial result for Physics Commons **`PC-6316`** (*Do cloud-droplet collision statistics saturate as Reynolds number rises?*):

- **16-shard cloud-droplet collision turbulence sweep (`N` up to `320`, `nu` down to `2.5420e-03`)**
- See [`proof.md`](proof.md) for the full observable table and honest scope limits.
- Reproduce with `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (`check_output.txt` SHA-256 `249c23460392f89d0824746321d53197792a4d5b28f71ba895a9bc97ccd5e5e3`, byte-identical twice, `4/4` tamper tests rejected).
