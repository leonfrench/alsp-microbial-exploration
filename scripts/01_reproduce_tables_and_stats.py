#!/usr/bin/env python3
"""Reproduce all primary statistical results reported in README.md from the compact
derived tables in data/ (runs locally in <10 seconds without downloading raw SRA files).
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA = REPO_ROOT / "data"


def cmh_2x2(tables: list[tuple[float, float, float, float]]) -> tuple[float, float, float, float]:
    num_or = den_or = num_z = var_z = 0.0
    P_R = Q_R = P_S = Q_S = 0.0
    for a, b, c, d in tables:
        n = a + b + c + d
        if n <= 1:
            continue
        r1, r2, c1, c2 = a + b, c + d, a + c, b + d
        if r1 <= 0 or r2 <= 0 or c1 <= 0 or c2 <= 0:
            continue
        R, S = (a * d) / n, (b * c) / n
        num_or += R
        den_or += S
        num_z += a - (r1 * c1) / n
        var_z += (r1 * r2 * c1 * c2) / (n * n * (n - 1.0))
        P, Q = (a + d) / n, (b + c) / n
        P_R += P * R
        Q_R += Q * R
        P_S += P * S
        Q_S += Q * S
    if var_z <= 0 or den_or <= 0 or num_or <= 0:
        return float("nan"), float("nan"), float("nan"), 1.0
    mh_or = num_or / den_or
    chi2 = (max(0.0, abs(num_z) - 0.5) ** 2) / var_z
    p_val = float(stats.chi2.sf(chi2, df=1))
    var_log = (
        P_R / (2.0 * num_or * num_or)
        + (P_S + Q_R) / (2.0 * num_or * den_or)
        + Q_S / (2.0 * den_or * den_or)
    )
    se = math.sqrt(max(0.0, var_log))
    return mh_or, math.exp(math.log(mh_or) - 1.96 * se), math.exp(math.log(mh_or) + 1.96 * se), p_val


def matched_perm_p(df: pd.DataFrame, col: str, n_perm: int = 20000, seed: int = 20261202) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    groups, obs = [], 0.0
    for _, g in df.groupby(["sra_accession", "stratum_id"], sort=False):
        pv = g[g["role"] == "PM_T1_empty"][col].dropna().to_numpy(dtype=float)
        nv = g[g["role"] == "Neg_matched_empty"][col].dropna().to_numpy(dtype=float)
        if len(pv) == 1 and len(nv) > 0:
            obs += pv[0] - nv.mean()
            groups.append(np.concatenate([pv, nv]))
    perms = np.zeros(n_perm)
    for arr in groups:
        m = len(arr)
        s = arr.sum()
        picks = arr[rng.integers(0, m, n_perm)]
        perms += picks - (s - picks) / (m - 1)
    p2 = float((np.sum(np.abs(perms) >= abs(obs) - 1e-12) + 1) / (n_perm + 1))
    return obs, p2


def main():
    ms = pd.read_csv(DATA / "srp507313_12run_master_summary.tsv", sep="\t")
    qbl = pd.read_csv(DATA / "core_nt_qblast_verification.tsv", sep="\t")
    ct = pd.read_csv(DATA / "celltype_nuclear_enrichment.tsv", sep="\t")
    emp = pd.read_csv(DATA / "all12_matched_empty_droplets.tsv.gz", sep="\t")
    axm = pd.read_csv(DATA / "axonal_module_enrichment.tsv", sep="\t")
    g32 = pd.read_csv(DATA / "per_gene_32_axonal_tests.tsv", sep="\t")

    print("=" * 84)
    print("SRP507313 (Pan et al., Acta Neuropathol Commun 2024) — Reproduced Core Statistics")
    print("=" * 84)

    # 1. Sequencing & Pasteurella multocida totals
    tot_spots = int(ms["total_spots"].sum())
    pm_t1 = int(ms["pm_t1_reads"].sum())
    pm_alsp = int(ms.loc[ms["alsp_group"] == "ALSP", "pm_t1_reads"].sum())
    pm_ctl = int(ms.loc[ms["alsp_group"] != "ALSP", "pm_t1_reads"].sum())
    pm_empty = int(ms["pm_t1_empty_lt50"].sum())
    pm_low = int(ms["pm_t1_low50_399"].sum())
    pm_nuc = int(ms["pm_t1_nuc_ge400"].sum())
    pm_valid = pm_empty + pm_low + pm_nuc
    pm_exact_cxg = int(ms["pm_t1_exact_cxg"].sum())
    pm_umis = int(ms["pm_t1_unique_cb_umi"].sum())
    pbv_tot = int(ms["pbv_total_aligned"].sum())
    pbv_nontso = int(ms["pbv_nontso_any_aligned"].sum())

    print(f"\n1. Cohort totals (12 runs): {tot_spots:,} sequencing spots")
    print(f"   P. multocida Tier 1 reads: {pm_t1:,} total ({pm_alsp:,} ALSP, {pm_ctl:,} Controls/AD); {pm_umis} unique [run, CB, UMI]")
    print(f"   Valid-CB Tier 1 breakdown (n={pm_valid:,}; invalid CB={pm_t1 - pm_valid}):")
    print(f"     Empty (<50 host UMI):       {pm_empty:,} ({100*pm_empty/pm_valid:.1f}%)")
    print(f"     Low-count (50-399 UMI):     {pm_low:,} ({100*pm_low/pm_valid:.1f}%)")
    print(f"     Combined non-nuclear <400:  {pm_empty + pm_low:,} ({100*(pm_empty+pm_low)/pm_valid:.1f}%)")
    print(f"     Real nuclei (>=400 UMI):    {pm_nuc:,} ({100*pm_nuc/pm_valid:.1f}%; {pm_exact_cxg} reads in {int(ct['obs_pm_nuclei'].sum())} exact CELLxGENE nuclei)")
    print(f"   Porcine bastrovirus: {pbv_tot:,} alignments (100% MK387176.1 TSO overhang nt 1-54), {pbv_nontso} non-TSO alignments")
    if "prior_pbv_czid_rpm" in ms.columns:
        a_m = ms[ms["alsp_group"] == "ALSP"]
        c_m = ms[ms["alsp_group"] != "ALSP"]
        _, p_pbv_cz = stats.mannwhitneyu(a_m["prior_pbv_czid_rpm"], c_m["prior_pbv_czid_rpm"], alternative="two-sided")
        _, p_pbv_st = stats.mannwhitneyu(a_m["prior_pbv_stat_cpm"], c_m["prior_pbv_stat_cpm"], alternative="two-sided")
        print(
            f"     Prior PBV CZ-ID/SeqtoID RPM: ALSP mean={a_m['prior_pbv_czid_rpm'].mean():.2f} vs Ctl={c_m['prior_pbv_czid_rpm'].mean():.2f} "
            f"({a_m['prior_pbv_czid_rpm'].mean()/c_m['prior_pbv_czid_rpm'].mean():.1f}x, MW p={p_pbv_cz:.4f})"
        )
        print(
            f"     Prior PBV NCBI STAT CPM    : ALSP mean={a_m['prior_pbv_stat_cpm'].mean():.2f} vs Ctl={c_m['prior_pbv_stat_cpm'].mean():.2f} "
            f"({a_m['prior_pbv_stat_cpm'].mean()/c_m['prior_pbv_stat_cpm'].mean():.1f}x, MW p={p_pbv_st:.4f})"
        )

    # 2. Independent core_nt QBLAST validation
    pm_qbl = qbl[qbl["group"].str.startswith("PM_T1")]
    n_qbl_ok = int((pm_qbl["top_def"].fillna("").str.contains("Pasteurella multocida") & (pm_qbl["pm_bitscore_margin"] > 0)).sum())
    print(f"\n2. Independent NCBI core_nt QBLAST: {n_qbl_ok}/{len(pm_qbl)} tested Tier 1 sequences strictly confirmed P. multocida")

    # 3. Cross-platform concordance & covariate confounding
    r_cz, p_cz = stats.pearsonr(ms["pm_t1_rpm"], ms["prior_czid_rpm"])
    rho_cz, _ = stats.spearmanr(ms["pm_t1_rpm"], ms["prior_czid_rpm"])
    print(f"\n3. Concordance & quality/batch correlations:")
    print(f"   PM Tier 1 RPM vs CZ-ID/SeqtoID RPM: Pearson r={r_cz:.4f} (p={p_cz:.2e}), Spearman rho={rho_cz:.4f}")
    for x, y, label in [
        ("pm_t1_rpm", "empty_spot_frac", "All 12: PM RPM vs empty-droplet frac"),
        ("pm_t1_rpm", "rin",             "All 12: PM RPM vs RIN"),
        ("pm_t1_rpm", "pmi_hr",          "All 12: PM RPM vs PMI (hr)"),
        ("pm_t1_rpm", "tso_pct",         "All 12: PM RPM vs TSO %"),
        ("tso_pct",   "rin",             "All 12: TSO % vs RIN"),
    ]:
        rho, p = stats.spearmanr(ms[x], ms[y])
        print(f"   {label:38s}: Spearman rho={rho:+.4f} (p={p:.5f})")
    ctl = ms[ms["alsp_group"] == "not_ALSP"]
    for x, y, label in [
        ("pm_t1_rpm", "rin",             "Controls/AD (n=7): PM RPM vs RIN"),
        ("pm_t1_rpm", "empty_spot_frac", "Controls/AD (n=7): PM RPM vs empty frac"),
    ]:
        rho, p = stats.spearmanr(ctl[x], ctl[y])
        print(f"   {label:38s}: Spearman rho={rho:+.4f} (p={p:.5f})")

    # 4. CELLxGENE microglia & cell-type check
    mic = ct[ct["cell_type"] == "microglial cell"].iloc[0]
    print(f"\n4. CELLxGENE nuclear localization ({int(ct['obs_pm_nuclei'].sum())} exact-matched PM+ nuclei / {int(ct['atlas_total_nuclei'].sum()):,} published nuclei):")
    print(f"   Microglia: {int(mic['obs_pm_nuclei'])}/{int(mic['atlas_total_nuclei']):,} (min binomial p across 8 cell types = {ct['binomial_p'].min():.3f})")

    # 5. Matched empty-droplet axonal 32-gene enrichment
    print(f"\n5. Matched empty-droplet axonal 32-gene test (n={int((emp['role']=='PM_T1_empty').sum())} PM+ vs {int((emp['role']=='Neg_matched_empty').sum())} matched PM-):")
    sub_ax = axm[(axm["module"] == "Axonal_32_all") & (axm["subset"].isin(["All_12_runs", "ALSP_5_runs", "not_ALSP_7_runs"]))]
    for _, r in sub_ax.iterrows():
        print(
            f"   {r['subset']:16s} {r['mode']:3s}: det={r['pos_det_pct']:5.2f}% vs {r['neg_det_pct']:5.2f}% (OR={r['bc_cmh_run_or']:.2f}, p={r['bc_cmh_run_p']:.3f}) | "
            f"CP10K={r['pos_cp10k_pooled']:6.2f} vs {r['neg_cp10k_pooled']:6.2f} (OR={r['umi_cmh_run_or']:.2f}, 95% CI {r['umi_cmh_run_ci_lo']:.2f}-{r['umi_cmh_run_ci_hi']:.2f}, p={r['umi_cmh_run_p']:.3f})"
        )

    # 6. MAPT zoom-in & leave-one-droplet-out sensitivity
    print("\n6. MAPT zoom-in across ALSP vs Controls/AD:")
    mapt_rows = g32[g32["gene"] == "MAPT"]
    for _, r in mapt_rows.iterrows():
        print(
            f"   {r['subset']:16s} {r['mode']:3s}: PM+ {int(r['pos_umis']):2d} UMI ({int(r['pos_bcs'])} bcs, {r['pos_cp10k']:5.2f} CP10K) vs "
            f"Neg {int(r['neg_umis']):2d} UMI ({int(r['neg_bcs'])} bcs, {r['neg_cp10k']:5.2f} CP10K) | "
            f"UMI CMH OR={r['umi_cmh_or']:.2f} (p={r['umi_cmh_p']:.4f}, FDR32={r['umi_bh_fdr32']:.2f}) | BC CMH p={r['bc_cmh_p']:.4f}"
        )

    alsp_emp = emp[emp["alsp_group"] == "ALSP"].copy()
    obs_tx, p_tx = matched_perm_p(alsp_emp, "tx_MAPT", n_perm=20000)
    obs_gn, p_gn = matched_perm_p(alsp_emp, "gen_MAPT", n_perm=20000)
    alsp_emp["tx_mapt_bin"] = (alsp_emp["tx_MAPT"] > 0).astype(float)
    _, p_bin = matched_perm_p(alsp_emp, "tx_mapt_bin", n_perm=20000)
    print(f"   ALSP exact matched permutation (20,000 draws): tx_MAPT obs={obs_tx:+.1f} UMI (p={p_tx:.4f}), droplet bin p={p_bin:.4f}; gen_MAPT obs={obs_gn:+.1f} (p={p_gn:.4f})")

    ap = alsp_emp[alsp_emp["role"] == "PM_T1_empty"]
    an = alsp_emp[alsp_emp["role"] == "Neg_matched_empty"]
    ap_drop = ap[ap["cell_barcode"] != "TTAGGCACAGCCCACA"]
    or_all, pf_all = stats.fisher_exact([[int(ap["tx_MAPT"].sum()), int(ap["tx_tot_umis"].sum() - ap["tx_MAPT"].sum())],
                                         [int(an["tx_MAPT"].sum()), int(an["tx_tot_umis"].sum() - an["tx_MAPT"].sum())]])
    or_drp, pf_drp = stats.fisher_exact([[int(ap_drop["tx_MAPT"].sum()), int(ap_drop["tx_tot_umis"].sum() - ap_drop["tx_MAPT"].sum())],
                                         [int(an["tx_MAPT"].sum()), int(an["tx_tot_umis"].sum() - an["tx_MAPT"].sum())]])
    print(f"   ALSP tx_MAPT leave-one-droplet-out: all (8 vs 33 UMI) Fisher OR={or_all:.2f}, p={pf_all:.4f} -> drop TTAGGCACAGCCCACA (6 vs 33 UMI) OR={or_drp:.2f}, p={pf_drp:.4f}")

    # 7. Independent cohort replication check: Du et al. (Nature Immunology 2025; SRP577974)
    du_dir = DATA / "du2025_srp577974_replication"
    du_lib = pd.read_csv(du_dir / "prior_candidates_by_library.tsv", sep="\t")
    du_rep = pd.read_csv(du_dir / "prior_candidates_replication.tsv", sep="\t")
    print("\n7. Independent replication cohort — Du et al. (Nature Immunology 2025; SRP577974, 28 libraries / 6 ALSP vs 3 Control donors):")
    from itertools import combinations
    for sp, meth in [
        ("Pasteurella multocida", "CZID_NT"),
        ("Pasteurella multocida", "STAT_self"),
        ("Porcine bastrovirus", "CZID_NT"),
        ("Porcine bastrovirus", "STAT_self"),
    ]:
        sub = du_lib[(du_lib["species"] == sp) & (du_lib["method"] == meth)]
        don = sub.groupby(["donor", "disease"], as_index=False).agg(
            mean_norm=("normalized_value", "mean"),
            raw_sum=("raw_count", "sum"),
        )
        vals = don["mean_norm"].to_numpy(dtype=float)
        is_alsp = (don["disease"] == "ALSP").to_numpy()
        n_a = int(is_alsp.sum())
        n_c = int((~is_alsp).sum())
        ranks = stats.rankdata(vals, method="average")
        obs_rsum = float(ranks[is_alsp].sum())
        all_rsums = [float(ranks[list(comb)].sum()) for comb in combinations(range(len(vals)), n_a)]
        p_hi = sum(x >= obs_rsum - 1e-12 for x in all_rsums) / len(all_rsums)
        p_lo = sum(x <= obs_rsum + 1e-12 for x in all_rsums) / len(all_rsums)
        p_2s = min(1.0, 2.0 * min(p_hi, p_lo))
        u_stat = obs_rsum - n_a * (n_a + 1) / 2.0
        rb = 2.0 * u_stat / (n_a * n_c) - 1.0
        det_a = int((don.loc[is_alsp, "raw_sum"] >= 1).sum())
        det_c = int((don.loc[~is_alsp, "raw_sum"] >= 1).sum())
        _, p_fish = stats.fisher_exact([[det_a, n_a - det_a], [det_c, n_c - det_c]])
        raw_a = int(don.loc[is_alsp, "raw_sum"].sum())
        raw_c = int(don.loc[~is_alsp, "raw_sum"].sum())
        mean_a = float(don.loc[is_alsp, "mean_norm"].mean())
        mean_c = float(don.loc[~is_alsp, "mean_norm"].mean())
        row_ref = du_rep[(du_rep["normalized_name"] == sp.lower()) & (du_rep["method"] == meth) & (du_rep["scope"] == "all_donors_mean")].iloc[0]
        q_target = float(row_ref["targeted_q_alsp_higher_four_tests"])
        print(
            f"   {sp:22s} {meth:9s}: ALSP {det_a}/{n_a} ({raw_a:2d} cts, mean {mean_a:.5f}) vs Ctl {det_c}/{n_c} ({raw_c:2d} cts, mean {mean_c:.5f}) | "
            f"r_b={rb:+.3f}, 2s p={p_2s:.3f}, 1s p={p_hi:.3f}, q={q_target:.2f}, Fisher p={p_fish:.3f}"
        )


if __name__ == "__main__":
    main()
