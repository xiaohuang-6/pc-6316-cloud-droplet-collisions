#!/usr/bin/env python3
"""Pure Python 3 stdlib fail-closed physics verifier for PC-6316."""
import copy
import gzip
import hashlib
import json
import math
import os


def sha256_hex(b):
    return hashlib.sha256(b).hexdigest()


def check_finite(x, path=""):
    if isinstance(x, float):
        if math.isnan(x) or math.isinf(x):
            raise AssertionError("Non-finite float at %s: %r" % (path, x))
    elif isinstance(x, dict):
        for k, v in x.items():
            check_finite(v, "%s.%s" % (path, k))
    elif isinstance(x, list):
        for i, v in enumerate(x):
            check_finite(v, "%s[%d]" % (path, i))


def mean_sd(xs):
    m = sum(xs) / float(len(xs))
    if len(xs) > 1:
        var = sum((x - m) ** 2 for x in xs) / float(len(xs) - 1)
        sd = math.sqrt(var)
    else:
        sd = 0.0
    return m, sd


def physics_failures(fn, obj, ref_species, th):
    """Return list of physics/stationarity/consistency failure tags for one shard."""
    fails = []
    fl = obj["fluid"]

    if obj.get("mode") != 0:
        fails.append("wrong_mode")
    if abs(obj["eps_target"] - 1.0) > 1e-12:
        fails.append("eps_target_mismatch")
    if abs(obj["beta_kmax_eta"] - 1.2) > 1e-12:
        fails.append("beta_mismatch")
    if abs(obj["eps_phys_m2s3"] - 0.01) > 1e-12:
        fails.append("eps_phys_mismatch")

    for s, rs in zip(obj["species"], ref_species):
        for k in ("a_um", "St", "Sv", "a_over_eta"):
            if abs(s[k] - rs[k]) > 1e-9 * max(1.0, abs(rs[k])):
                fails.append("species_param_mismatch")
                break

    # 1. Energy injection vs dissipation balance & step budget error
    eps_rel = abs(fl["eps_diss"] - obj["eps_target"]) / obj["eps_target"]
    if eps_rel > th["eps_diss_rel_tol"]:
        fails.append("eps_diss_balance(%.3f)" % fl["eps_diss"])
    if fl["rel_budget_err"] > th["rel_budget_err_max"]:
        fails.append("rel_budget_err(%.2e)" % fl["rel_budget_err"])

    # 2. Kolmogorov resolution k_max * eta_meas vs target beta
    if abs(fl["kmax_eta_meas"] - obj["beta_kmax_eta"]) > th["kmax_eta_tol"]:
        fails.append("kmax_eta_meas(%.4f)" % fl["kmax_eta_meas"])

    # 3. No k=1 condensate
    if fl["E"] <= 0.0 or fl["spectrum"][1] / fl["E"] > th["spec1_over_E_max"]:
        fails.append("spec1_over_E(%.3f)" % (fl["spectrum"][1] / max(fl["E"], 1e-30)))

    # 4. Non-frozen, stationary Re_lambda over sampling window
    t0 = max(4.0, obj["t_first_pair_sample"])
    hist = [r for t, r in fl["Re_lambda_history"] if t >= t0]
    if len(hist) < 20:
        fails.append("short_re_history(%d)" % len(hist))
    else:
        mid = len(hist) // 2
        h1, h2 = hist[:mid], hist[mid:]
        m_all = sum(hist) / float(len(hist))
        m1 = sum(h1) / float(len(h1))
        m2 = sum(h2) / float(len(h2))
        sd2 = math.sqrt(sum((v - m2) ** 2 for v in h2) / float(len(h2)))
        ufrac2 = len(set(h2)) / float(len(h2))
        if sd2 < th["re_lambda_tail_std_min"]:
            fails.append("frozen_re_lambda_tail_std(%.3f)" % sd2)
        if ufrac2 < th["re_lambda_tail_unique_frac_min"]:
            fails.append("frozen_re_lambda_unique_frac(%.3f)" % ufrac2)
        if abs(m2 / max(m1, 1e-30) - 1.0) > th["re_lambda_half_ratio_rel_max"]:
            fails.append("re_lambda_drift(%.3f)" % (m2 / max(m1, 1e-30)))
        if max(hist) / max(m_all, 1e-30) > th["re_lambda_max_over_mean_max"]:
            fails.append("re_lambda_spike(%.3f)" % (max(hist) / max(m_all, 1e-30)))

    # 5. Fluid formula self-consistency (allowing small Jensen difference from time-averaging)
    urms_calc = math.sqrt(2.0 * fl["E"] / 3.0)
    re_calc = fl["urms"] * fl["lambda"] / obj["nu"]
    eta_calc = (obj["nu"] ** 3 / max(fl["eps_diss"], 1e-30)) ** 0.25
    keta_calc = obj["kcut"] * fl["eta_meas"]
    if abs(fl["urms"] / urms_calc - 1.0) > 0.02:
        fails.append("urms_inconsistent")
    if abs(fl["Re_lambda"] / re_calc - 1.0) > 0.02:
        fails.append("re_lambda_inconsistent")
    if abs(fl["eta_meas"] / eta_calc - 1.0) > 0.02:
        fails.append("eta_meas_inconsistent")
    if abs(fl["kmax_eta_meas"] / keta_calc - 1.0) > 1e-3:
        fails.append("kmax_eta_inconsistent")

    # 6. Sampling duration and pair contact-shell checks
    t_eddy = fl["L_int"] / max(fl["urms"], 1e-30)
    dur_te = (obj["t"] - obj["t_first_pair_sample"]) / max(t_eddy, 1e-30)
    if obj["pair_samples"] < th["min_pair_samples"]:
        fails.append("few_pair_samples(%d)" % obj["pair_samples"])
    if dur_te < th["min_sampling_eddy_turnovers"]:
        fails.append("short_sampling_window(%.2f)" % dur_te)

    u_eta = obj["u_eta"]
    eta = obj["eta"]
    edges = obj["r_bins_over_eta_edges"]
    if len(obj["pairs"]) != 28:
        fails.append("pair_count(%d)" % len(obj["pairs"]))
    for p in obj["pairs"]:
        cs = p["contact_shell"]
        cnt = cs["count"]
        g = cs["g"]
        w = cs["mean_abs_wr"]
        wu = cs["mean_abs_wr_over_ueta"]
        ker = cs["kernel_spherical_2piR2_absw_g"]
        R = p["R_over_eta"] * eta
        if cnt < th["min_contact_count"]:
            fails.append("low_contact_count(%d,%d:%d)" % (int(p["a1_um"]), int(p["a2_um"]), int(cnt)))
            break
        if not (th["contact_g_min"] <= g <= th["contact_g_max"]):
            fails.append("unphysical_contact_g(%d,%d:%.2e)" % (int(p["a1_um"]), int(p["a2_um"]), g))
            break
        if not (w > 0.0 and wu > 0.0):
            fails.append("nonpositive_contact_wr")
            break
        if abs(w / u_eta - wu) > 1e-5 * max(1.0, abs(wu)):
            fails.append("wr_unit_mismatch")
            break
        ker_calc = 2.0 * math.pi * R * R * w * g
        if abs(ker_calc - ker) > 1e-4 * max(1e-30, abs(ker)):
            fails.append("kernel_formula_mismatch")
            break
        if p["a1_um"] == p["a2_um"]:
            b = max(k for k in range(len(edges) - 1) if edges[k] <= p["R_over_eta"])
            b_abs = p["bins"]["mean_abs_wr"][b]
            b_mean = p["bins"]["mean_wr"][b]
            if b_abs > 0.0 and abs(b_mean) / b_abs > th["same_size_mean_wr_bias_max"]:
                fails.append("same_size_mean_wr_bias")
                break

    return fails


def verify_once(data_dir, manifest, summary, tamper=None):
    # 1. File integrity (gz + raw SHA-256 and exact byte counts)
    for idx, (fn, meta) in enumerate(sorted(manifest["files"].items())):
        gz = open(os.path.join(data_dir, fn), "rb").read()
        gz_sha = ("0" * 64) if (tamper == "bad_manifest_sha" and idx == 0) else sha256_hex(gz)
        assert gz_sha == meta["gz_sha256"] and len(gz) == meta["gz_bytes"], "gz mismatch %s" % fn
        raw = gzip.decompress(gz)
        assert sha256_hex(raw) == meta["raw_sha256"] and len(raw) == meta["raw_bytes"], "raw mismatch %s" % fn

    # 2. Load all archived shards and verify finiteness
    valid_list = list(summary["valid_shard_files"])
    withdrawn_list = list(summary["withdrawn_shard_files"])
    if tamper == "perturbed_withdraw_accept":
        valid_list.append(withdrawn_list[2])
        withdrawn_list = [x for x in withdrawn_list if x != withdrawn_list[2]]
    if tamper == "perturbed_shard_count":
        valid_list = valid_list[:-1]

    all_list = sorted(set(valid_list) | set(withdrawn_list))
    assert len(set(valid_list) & set(withdrawn_list)) == 0, "valid/withdrawn overlap"
    assert len(valid_list) == summary["valid_shard_count"], "valid shard count mismatch"
    assert len(withdrawn_list) == summary["withdrawn_shard_count"], "withdrawn shard count mismatch"
    assert len(all_list) == summary["total_archived_shards"], "total shard count mismatch"

    shards = {}
    for fn in all_list:
        obj = json.loads(gzip.decompress(open(os.path.join(data_dir, fn), "rb").read()).decode("utf-8"))
        check_finite(obj, fn)
        shards[fn] = obj

    if tamper == "perturbed_budget_err":
        shards["results_7.json.gz"] = copy.deepcopy(shards["results_7.json.gz"])
        shards["results_7.json.gz"]["fluid"]["rel_budget_err"] = 0.05
    elif tamper == "perturbed_frozen_re":
        shards["results_7.json.gz"] = copy.deepcopy(shards["results_7.json.gz"])
        hist = shards["results_7.json.gz"]["fluid"]["Re_lambda_history"]
        for k in range(len(hist) // 2, len(hist)):
            hist[k][1] = 861.559
    elif tamper == "perturbed_contact_g":
        shards["results_7.json.gz"] = copy.deepcopy(shards["results_7.json.gz"])
        shards["results_7.json.gz"]["pairs"][0]["contact_shell"]["g"] = 1.5e6

    th = summary["thresholds"]
    ref_species = shards[valid_list[0]]["species"]

    # 3. Verify all valid shards PASS every physics gate
    for fn in valid_list:
        fails = physics_failures(fn, shards[fn], ref_species, th)
        assert not fails, "Valid shard %s failed physics checks: %s" % (fn, fails)

    # 4. Verify all withdrawn shards are genuinely INVALID (caught by the same physics gates)
    withdrawn_fails = {}
    for fn in withdrawn_list:
        fails = physics_failures(fn, shards[fn], ref_species, th)
        assert fails, "Withdrawn shard %s unexpectedly passed physics checks" % fn
        withdrawn_fails[fn] = fails

    # 5. Recompute Re_lambda range and all group/pair statistics directly from valid shards
    valid_res = [shards[fn]["fluid"]["Re_lambda"] for fn in valid_list]
    assert abs(min(valid_res) - summary["re_lambda_range_valid"][0]) <= 1e-3, "Re_lambda min mismatch"
    assert abs(max(valid_res) - summary["re_lambda_range_valid"][1]) <= 1e-3, "Re_lambda max mismatch"

    checked_stats = 0
    for grp in summary["group_summary"]:
        fns = grp["shards"]
        res = [shards[fn]["fluid"]["Re_lambda"] for fn in fns]
        rm, rsd = mean_sd(res)
        assert abs(rm - grp["Re_lambda_mean"]) <= 1e-5, "group Re_lambda mean mismatch"
        assert abs(rsd - grp["Re_lambda_sd"]) <= 1e-5, "group Re_lambda sd mismatch"
        checked_stats += 2

    for ip, ps in enumerate(summary["pair_stats"]):
        for grp in summary["group_summary"]:
            N_key = str(grp["N"])
            fns = grp["shards"]
            gs = [shards[fn]["pairs"][ip]["contact_shell"]["g"] for fn in fns]
            ws = [shards[fn]["pairs"][ip]["contact_shell"]["mean_abs_wr_over_ueta"] for fn in fns]
            gm, gsd = mean_sd(gs)
            wm, wsd = mean_sd(ws)
            ref = ps["by_N"][N_key]
            assert abs(gm - ref["g_mean"]) <= 1e-5, "g_mean mismatch"
            assert abs(gsd - ref["g_sd"]) <= 1e-5, "g_sd mismatch"
            assert abs(wm - ref["wr_over_ueta_mean"]) <= 1e-7, "wr_mean mismatch"
            assert abs(wsd - ref["wr_over_ueta_sd"]) <= 1e-7, "wr_sd mismatch"
            checked_stats += 4

    return len(valid_list), len(withdrawn_list), checked_stats, withdrawn_fails


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(here, "data")
    manifest = json.load(open(os.path.join(data_dir, "manifest.json"), "r", encoding="utf-8"))
    summary = json.load(open(os.path.join(here, "summary.json"), "r", encoding="utf-8"))

    nv, nw, nstats, wfails = verify_once(data_dir, manifest, summary)

    tamper_names = (
        "bad_manifest_sha",
        "perturbed_shard_count",
        "perturbed_budget_err",
        "perturbed_frozen_re",
        "perturbed_contact_g",
        "perturbed_withdraw_accept",
    )
    tampers = {}
    for tm in tamper_names:
        try:
            verify_once(data_dir, manifest, summary, tamper=tm)
            raise RuntimeError("Tamper %s unexpectedly passed" % tm)
        except AssertionError:
            tampers[tm] = "REJECTED"

    print("%s PHYSICS VERIFICATION: PASS" % summary["problem_id"])
    print("valid_shards=%d withdrawn_invalid_shards=%d manifest_files=%d recomputed_group_stats=%d" % (
        nv, nw, len(manifest["files"]), nstats
    ))
    print("valid_re_lambda_range=[%.3f, %.3f]" % (
        summary["re_lambda_range_valid"][0], summary["re_lambda_range_valid"][1]
    ))
    print("withdrawn_caught=%d/%d" % (len(wfails), nw))
    for fn in sorted(wfails.keys(), key=lambda s: int(s.split("_")[1].split(".")[0])):
        print("  REJECTED_INVALID %s: %s" % (fn, ",".join(wfails[fn])))
    print("same_size_contact_summary (eps_phys=%.2f m^2/s^3, shell=%s):" % (
        summary["eps_phys_m2s3"], summary["contact_shell"]
    ))
    for grp in summary["group_summary"]:
        print("  N=%d n=%d Re_lambda=%.2f+-%.2f" % (
            grp["N"], grp["n_runs"], grp["Re_lambda_mean"], grp["Re_lambda_sd"]
        ))
    for ps in summary["pair_stats"]:
        if not ps["same_size"]:
            continue
        b192 = ps["by_N"]["192"]
        b256 = ps["by_N"]["256"]
        b320 = ps["by_N"]["320"]
        print("  a=%.0fum St=%.5f Sv=%.5f R/eta=%.5f | g=%.3f+-%.3f, %.3f+-%.3f, %.3f+-%.3f | wr/u=%.5f+-%.5f, %.5f+-%.5f, %.5f+-%.5f" % (
            ps["a1_um"], ps["St1"], ps["Sv1"], ps["R_over_eta"],
            b192["g_mean"], b192["g_sd"], b256["g_mean"], b256["g_sd"], b320["g_mean"], b320["g_sd"],
            b192["wr_over_ueta_mean"], b192["wr_over_ueta_sd"],
            b256["wr_over_ueta_mean"], b256["wr_over_ueta_sd"],
            b320["wr_over_ueta_mean"], b320["wr_over_ueta_sd"],
        ))
    print("tamper_tests=%s" % repr(tampers))


if __name__ == "__main__":
    main()
