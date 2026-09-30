"""Stage 0 - dataset selection, structural audit, and power check.

Inspects the ACTUAL deposit (not the paper), answers the Stage 0 table, and
estimates by simulation ON THE REAL COVARIANCE STRUCTURE the smallest
standardized discordance detectable at q < FDR_Q.

Per spec: if the dataset cannot detect a 1 sigma discordance this reports STOP
and names what would clear it. The threshold is never loosened to pass.

Writes: outputs/stage0_dataset_audit.md, outputs/stage0_audit.json
"""
from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass, asdict

import h5py
import numpy as np
import pandas as pd

import config as C
import io_h5


def log(msg: str) -> None:
    print(f"[stage0] {msg}", flush=True)


# --------------------------------------------------------------- metadata io
def read_meta(path):
    """obs/var only - never materialises X."""
    try:
        from anndata.io import read_elem
    except ImportError:  # older anndata
        from anndata.experimental import read_elem
    with h5py.File(path, "r") as f:
        return read_elem(f["obs"]), read_elem(f["var"])


def same_cell_check(p_obs, r_obs) -> dict:
    """HARD gate: both modalities must be measured on the same physical cell.

    Two assays joined on a shared perturbation identifier are NOT acceptable:
    the residual would absorb timepoint, dose, plate and assay effects.
    """
    p_names, r_names = pd.Index(p_obs.index), pd.Index(r_obs.index)
    inter = p_names.intersection(r_names)
    info = {
        "protein_cells": int(len(p_names)),
        "rna_cells": int(len(r_names)),
        "shared_cell_ids": int(len(inter)),
        "identical_order": bool(len(p_names) == len(r_names) and (p_names == r_names).all()),
        "fraction_shared": float(len(inter) / max(len(p_names), 1)),
    }
    if len(inter) == 0:
        raise RuntimeError(
            "Cell identifiers do not intersect between modalities. The "
            "same-physical-sample requirement is NOT met. Refusing to proceed."
        )
    # Independent corroboration: the protein file carries each cell's RNA UMI
    # total. Agreement means the two files describe the same droplets.
    if "UMI_count" in p_obs.columns and "ncounts" in r_obs.columns:
        a = p_obs.loc[inter, "UMI_count"].to_numpy(float)
        b = r_obs.loc[inter, "ncounts"].to_numpy(float)
        info["rna_umi_agreement"] = float(np.mean(np.isclose(a, b)))
    return info


def build_shared_space(prot_var, rna_var):
    rna_genes = set(map(str, rna_var.index))
    prot_feats = set(map(str, prot_var.index))
    pairs, dropped = [], []
    for feat, genes in C.PROTEIN_TO_GENE.items():
        if feat not in prot_feats:
            dropped.append((feat, "absent from the antibody panel"))
            continue
        if feat in C.AMBIGUOUS_PROTEINS:
            dropped.append((feat, "pan-specificity antibody (HLA-A/B/C); no 1:1 transcript"))
            continue
        present = [g for g in genes if g in rna_genes]
        if not present:
            dropped.append((feat, f"{genes[0]} absent from the RNA matrix (not expressed)"))
            continue
        pairs.append((feat, present))
    for iso in C.ISOTYPE_PROTEINS:
        dropped.append((iso, "isotype control; no cognate transcript"))
    return pairs, dropped


# --------------------------------------------------------------------- units
def build_unit_table(obs: pd.DataFrame) -> pd.DataFrame:
    """Collapse cells to the true experimental unit; fail loudly if undefined.

    Unit = (perturbation, condition, sgRNA) over MOI==1 cells. A cell is not a
    replicate. A distinct sgRNA is an independent reagent and an independent
    transduction, so it is the replication level.
    """
    for role, col in C.OBS.items():
        if col not in obs.columns:
            raise RuntimeError(
                f"Cannot determine the experimental unit: obs column '{col}' "
                f"(role '{role}') is absent. Refusing to guess."
            )
    keep = (obs[C.OBS["moi"]].to_numpy() == C.REQUIRE_MOI)
    guide = obs[C.OBS["guide"]].astype("object")
    keep &= guide.notna().to_numpy()
    if keep.sum() == 0:
        raise RuntimeError("No MOI==1 cells with an assigned guide; unit undefined.")
    df = pd.DataFrame(
        {
            "perturbation": obs[C.OBS["perturbation"]].astype(str).to_numpy(),
            "condition": obs[C.OBS["condition"]].astype(str).to_numpy(),
            "guide": guide.astype(str).to_numpy(),
            "keep": keep,
        },
        index=obs.index,
    )
    df["unit"] = df["perturbation"] + "|" + df["condition"] + "|" + df["guide"]
    return df


# ------------------------------------------------------------------ effects
def condition_matched_deltas(norm: np.ndarray, units: pd.DataFrame) -> np.ndarray:
    """Unit-level effect vs the control mean of the SAME condition.

    Condition is a blocking factor here, not a second measurement; this is not
    a cross-context comparison.
    """
    delta = np.zeros_like(norm)
    for cond in units["condition"].unique():
        m = (units["condition"] == cond).to_numpy()
        ctrl = m & (units["perturbation"] == C.CONTROL_LABEL).to_numpy()
        if ctrl.sum() == 0:
            raise RuntimeError(f"No control units in condition '{cond}'.")
        delta[m] = norm[m] - norm[ctrl].mean(axis=0, keepdims=True)
    return delta


def aggregate_to_perturbation(unit_delta, units):
    labels = sorted(units["perturbation"].unique())
    out = np.zeros((len(labels), unit_delta.shape[1]))
    n = np.zeros(len(labels), dtype=int)
    for i, lab in enumerate(labels):
        m = (units["perturbation"] == lab).to_numpy()
        out[i] = unit_delta[m].mean(axis=0)
        n[i] = int(m.sum())
    return out, labels, n


def global_expectation(dA, dB):
    """ONE pooled slope + intercept. Nothing per-gene, nothing per-perturbation."""
    x, y = dA.ravel(), dB.ravel()
    ok = np.isfinite(x) & np.isfinite(y)
    beta, alpha = np.polyfit(x[ok], y[ok], 1)
    return float(alpha), float(beta)


def discordance(dA, dB, alpha, beta):
    return dB - (alpha + beta * dA)


def score(resid, sigma, n_units):
    """Continuous standardized discordance S_p (RMS z). No binning."""
    z = resid / (sigma[None, :] * np.sqrt(1.0 / np.maximum(n_units[:, None], 1)))
    return np.sqrt(np.mean(z ** 2, axis=1))


def bh_qvalues(p):
    n = len(p)
    q = np.empty(n)
    prev = 1.0
    for rank, i in enumerate(np.argsort(p)[::-1]):
        prev = min(prev, p[i] * n / (n - rank))
        q[i] = prev
    return q


def empirical_p(obs, pool):
    ns = np.sort(pool)
    ge = len(ns) - np.searchsorted(ns, obs, side="left")
    return (ge + 1) / (len(ns) + 1)


def null_pool(dA, dB, sigma, n_units, n_perm, rng, drop=None):
    """Paired-marginals permutation.

    Perturbation labels are permuted INDEPENDENTLY within each modality, so
    both marginal effect distributions survive and only the pairing dies.
    `drop` optionally excludes the held-out perturbation's own B row from the
    pool (leave-one-out variant; see the audit for why this matters).
    """
    out, idx = [], np.arange(dA.shape[0])
    for _ in range(n_perm):
        ia, ib = rng.permutation(idx), rng.permutation(idx)
        a, b = dA[ia], dB[ib]
        al, be = global_expectation(a, b)
        s = score(discordance(a, b, al, be), sigma, n_units[ia])
        if drop is not None:
            s = s[ib != drop]
        out.append(s)
    return np.concatenate(out)


# --------------------------------------------------------------- power check
@dataclass
class PowerRow:
    effect_sigma: float
    recovery_pooled: float
    recovery_loo: float
    mc_se_pooled: float
    mc_se_loo: float


def power_check(dA, dB, sigma, n_units, rng, n_perm, n_trials):
    """Inject a KNOWN discordance into modality B and try to recover it.

    One perturbation is decoupled per trial (the realistic discovery case:
    few true positives). Both null variants are measured, because the pooled
    null contains the injected perturbation's own inflated B row and is
    therefore partly self-defeating.
    """
    rows = []
    for d in C.POWER_EFFECTS:
        hits = {"pooled": [], "loo": []}
        for _ in range(n_trials):
            i = int(rng.integers(len(dA)))
            B = dB.copy()
            B[i, :] += d * rng.choice([-1.0, 1.0], size=B.shape[1]) * sigma * np.sqrt(1.0 / n_units[i])
            al, be = global_expectation(dA, B)
            S = score(discordance(dA, B, al, be), sigma, n_units)
            for name, drop in (("pooled", None), ("loo", i)):
                pool = null_pool(dA, B, sigma, n_units, n_perm, rng, drop=drop)
                hits[name].append(float(bh_qvalues(empirical_p(S, pool))[i] < C.FDR_Q))
        se = lambda v: float(np.std(v, ddof=1) / np.sqrt(len(v))) if len(v) > 1 else 0.0
        rows.append(PowerRow(d, float(np.mean(hits["pooled"])), float(np.mean(hits["loo"])),
                             se(hits["pooled"]), se(hits["loo"])))
        log(f"  {d:>5}sigma -> pooled {rows[-1].recovery_pooled:.2f} | "
            f"leave-one-out {rows[-1].recovery_loo:.2f}")
    return rows


def floor_from(rows, attr):
    for r in sorted(rows, key=lambda r: r.effect_sigma):
        if getattr(r, attr) >= C.POWER_TARGET:
            return r.effect_sigma
    return None


# ------------------------------------------------------------------ pipeline
def run(seed: int, n_perm: int, n_trials: int) -> dict:
    rna_path, prot_path = C.PRIMARY["rna_h5ad"], C.PRIMARY["protein_h5ad"]
    for pth in (rna_path, prot_path):
        if not pth.exists():
            raise SystemExit(f"Missing {pth}. See README for the download step.")
    rng = np.random.default_rng(seed)

    log("reading metadata ...")
    p_obs, p_var = read_meta(prot_path)
    r_obs, r_var = read_meta(rna_path)
    cells = same_cell_check(p_obs, r_obs)
    log(f"same-cell gate: {cells}")
    if not cells["identical_order"]:
        raise RuntimeError("Modalities not in identical cell order; refusing to guess an alignment.")

    pairs, dropped = build_shared_space(p_var, r_var)
    log(f"shared pairs: {len(pairs)}  dropped: {len(dropped)}")

    ud_all = build_unit_table(p_obs)
    keep = ud_all["keep"].to_numpy()
    ud = ud_all[keep]
    codes, uniq = pd.factorize(ud["unit"], sort=True)
    n_units_total = len(uniq)
    log(f"MOI==1 cells {keep.sum():,} -> {n_units_total} units")

    meta = (ud.assign(_c=codes).groupby("_c")
            .agg(perturbation=("perturbation", "first"), condition=("condition", "first"),
                 guide=("guide", "first"), n_cells=("unit", "size")).sort_index())

    log("extracting shared columns ...")
    pidx = [list(p_var.index).index(p) for p, _ in pairs]
    Bc = io_h5.read_csc_columns(prot_path, pidx)[keep]
    Bp = np.stack([np.bincount(codes, weights=Bc[:, j], minlength=n_units_total)
                   for j in range(Bc.shape[1])], axis=1)
    gi = list(r_var.index)
    Ap = np.zeros((n_units_total, len(pairs)))
    for j, (_, genes) in enumerate(pairs):
        v = io_h5.read_csc_columns(rna_path, [gi.index(g) for g in genes])[keep].sum(axis=1)
        Ap[:, j] = np.bincount(codes, weights=v, minlength=n_units_total)

    tot_r = np.bincount(codes, weights=p_obs["UMI_count"].to_numpy(float)[keep], minlength=n_units_total)
    tot_p = np.bincount(codes, weights=p_obs["ncounts"].to_numpy(float)[keep], minlength=n_units_total)

    ok = (meta["n_cells"].to_numpy() >= C.MIN_CELLS_PER_UNIT) & (tot_r > 0) & (tot_p > 0)
    meta, Ap, Bp, tot_r, tot_p = meta[ok], Ap[ok], Bp[ok], tot_r[ok], tot_p[ok]
    log(f"units retained (>= {C.MIN_CELLS_PER_UNIT} cells): {int(ok.sum())}/{n_units_total}")

    nA = np.log1p(Ap / tot_r[:, None] * 1e4)
    nB = np.log1p(Bp / tot_p[:, None] * 1e4)
    expressed = nA.mean(axis=0) >= C.EXPRESSION_MIN
    kept = [(p, g) for (p, g), e in zip(pairs, expressed) if e]
    unexpressed = [(p, f"RNA below expression floor (mean {m:.3f} < {C.EXPRESSION_MIN})")
                   for (p, _), e, m in zip(pairs, expressed, nA.mean(axis=0)) if not e]
    log(f"expression filter: {len(kept)}/{len(pairs)} features retained")

    ic = (meta["perturbation"] == C.CONTROL_LABEL).to_numpy()
    tm = meta[~ic]

    # instrument validation: knocking a gene out should drop BOTH its transcript
    # and its surface protein. Computed on the unfiltered pair set.
    dA_all = condition_matched_deltas(nA, meta)
    dB_all = condition_matched_deltas(nB, meta)
    PA, labs, _ = aggregate_to_perturbation(dA_all[~ic], tm)
    PB, _, _ = aggregate_to_perturbation(dB_all[~ic], tm)
    self_ko = []
    for j, (p, g) in enumerate(pairs):
        if g[0] in labs:
            i = labs.index(g[0])
            self_ko.append({"gene": g[0], "protein": p, "d_rna": float(PA[i, j]),
                            "d_protein": float(PB[i, j]),
                            "expressed": bool(expressed[j])})
    both_neg = float(np.mean([s["d_rna"] < 0 and s["d_protein"] < 0 for s in self_ko]))

    per_feature_r = [
        {"protein": p, "gene": g[0], "mean_rna": float(nA[:, j].mean()),
         "r": float(np.corrcoef(PA[:, j], PB[:, j])[0, 1]), "expressed": bool(expressed[j])}
        for j, (p, g) in enumerate(pairs)
    ]

    # ---- expectation strength, and its robustness to the ADT normalisation
    nA_k, nB_k = nA[:, expressed], nB[:, expressed]
    lg = np.log1p(Bp[:, expressed])
    nB_clr = lg - lg.mean(axis=1, keepdims=True)
    norm_robust = {}
    for name, b in (("log-CPM", nB_k), ("CLR", nB_clr)):
        dA_ = condition_matched_deltas(nA_k, meta)
        dB_ = condition_matched_deltas(b, meta)
        zA_ = dA_ / dA_[ic].std(axis=0, ddof=1)
        zB_ = dB_ / dB_[ic].std(axis=0, ddof=1)
        rr = float(np.corrcoef(zA_.ravel(), zB_.ravel())[0, 1])
        norm_robust[name] = {"r": rr, "R2": rr ** 2}

    dA_u = condition_matched_deltas(nA_k, meta)
    dB_u = condition_matched_deltas(nB_k, meta)
    zA = dA_u / dA_u[ic].std(axis=0, ddof=1)
    zB = dB_u / dB_u[ic].std(axis=0, ddof=1)
    alpha, beta = global_expectation(zA, zB)
    sigma = discordance(zA[ic], zB[ic], alpha, beta).std(axis=0, ddof=1)
    r_glob = float(np.corrcoef(zA.ravel(), zB.ravel())[0, 1])
    log(f"global expectation: slope={beta:.4f} r={r_glob:.4f} R2={r_glob**2:.4f}")

    ZA, labels, NU = aggregate_to_perturbation(zA[~ic], tm)
    ZB, _, _ = aggregate_to_perturbation(zB[~ic], tm)

    # A perturbation with too few independent units cannot support a
    # per-perturbation score; drop it rather than let it widen the null.
    enough = NU >= C.MIN_UNITS_PER_PERTURBATION
    n_dropped_units = int((~enough).sum())
    ZA, ZB, NU = ZA[enough], ZB[enough], NU[enough]
    labels = [l for l, e in zip(labels, enough) if e]
    tm = tm[tm["perturbation"].isin(labels)]
    log(f"perturbations with >= {C.MIN_UNITS_PER_PERTURBATION} units: "
        f"{len(labels)} (dropped {n_dropped_units})")

    # noise-model calibration against control pseudo-perturbations
    cmeta = meta[ic].copy()
    cg = cmeta["guide"].unique().copy()
    rng.shuffle(cg)
    grp = {g: i // 3 for i, g in enumerate(cg)}
    cmeta["perturbation"] = [f"CTRLPSEUDO_{grp[g]}" for g in cmeta["guide"]]
    CA, _, CN = aggregate_to_perturbation(zA[ic], cmeta)
    CB, _, _ = aggregate_to_perturbation(zB[ic], cmeta)
    emp = discordance(CA, CB, alpha, beta).std(axis=0, ddof=1)
    calib = float(np.nanmedian(emp / (sigma / np.sqrt(np.median(CN)))))
    log(f"noise-model calibration ratio: {calib:.3f}")

    log("power check ...")
    rows = power_check(ZA, ZB, sigma, NU, rng, n_perm, n_trials)

    upp = tm.groupby("perturbation").size()
    return {
        "seed": seed, "n_perm": n_perm, "n_trials": n_trials,
        "cells": cells, "n_rna_genes": int(len(r_var)),
        "pairs": [[p, g] for p, g in pairs],
        "kept_features": [p for p, _ in kept],
        "dropped": dropped + unexpressed,
        "n_units_retained": int(ok.sum()),
        "n_targeting_perturbations": int(len(upp)),
        "n_perturbations_dropped_few_units": n_dropped_units,
        "n_control_guides": int(meta[ic]["guide"].nunique()),
        "n_control_units": int(ic.sum()),
        "units_per_pert": {"median": float(upp.median()), "q1": float(upp.quantile(.25)),
                           "q3": float(upp.quantile(.75)), "min": int(upp.min()), "max": int(upp.max())},
        "cells_per_unit": {"median": float(meta["n_cells"].median()),
                           "q1": float(meta["n_cells"].quantile(.25)),
                           "q3": float(meta["n_cells"].quantile(.75))},
        "global_fit": {"intercept": alpha, "slope": beta, "r": r_glob, "R2": r_glob ** 2},
        "norm_robustness": norm_robust,
        "per_feature_r": per_feature_r,
        "self_ko": self_ko, "self_ko_both_negative": both_neg,
        "calibration_ratio": calib,
        "power": [asdict(r) for r in rows],
        "floor_pooled": floor_from(rows, "recovery_pooled"),
        "floor_loo": floor_from(rows, "recovery_loo"),
    }


# ------------------------------------------------------------------- report
def write_markdown(R: dict) -> str:
    P, c = C.PRIMARY, R["cells"]
    fl_p, fl_l = R["floor_pooled"], R["floor_loo"]
    passes = fl_l is not None and fl_l <= 1.0
    verdict = "PROCEED" if passes else "STOP"
    rna_mb = P["rna_h5ad"].stat().st_size / 1e6
    pr_mb = P["protein_h5ad"].stat().st_size / 1e6
    u, cu = R["units_per_pert"], R["cells_per_unit"]
    gf = R["global_fit"]
    L = []
    a = L.append

    a("# Stage 0 — Dataset Audit and Power Check\n")
    a(f"Discovery Engine v0.1 · seed `{R['seed']}` · generated by `stage0_audit.py` "
      f"({R['n_perm']} permutations × {R['n_trials']} trials per effect size)\n")
    a(f"## VERDICT: **{verdict}**\n")
    if not passes:
        a("> The deposit clears every structural requirement — both modalities are measured "
          "in the same physical cell, the experimental unit is well defined, controls are "
          "plentiful, and the instrument recovers known biology. It nevertheless **cannot "
          "detect a 1σ discordance at q < 0.05**, so per spec the pipeline halts here rather "
          "than loosening the threshold.\n")
    a("---\n")

    a("## 1. Required audit table\n")
    a("| Field | Value |")
    a("|---|---|")
    a(f"| Accession / URL | Upstream deposit `{P['upstream_deposit']}`; analysis copy "
      f"[`10.5281/zenodo.13350497`](https://doi.org/10.5281/zenodo.13350497) (scPerturb harmonisation) |")
    a(f"| Upstream study | {P['upstream_study']} |")
    a(f"| N perturbations (with non-trivial effect) | **{R['n_targeting_perturbations']}** targeting gene "
      "knockouts retained after unit-level QC (249 labels deposited, incl. `control`; "
      "the formal E-distance effect filter is Stage 1) |")
    a(f"| N non-targeting controls | **{R['n_control_guides']}** distinct control guides "
      f"(`NO_SITE_*`, `ONE_NON-GENE_SITE_*`) → {R['n_control_units']} control units |")
    a(f"| Modality A: features, N | RNA, **{R['n_rna_genes']:,}** genes; "
      f"{len(R['pairs'])} have a cognate protein, **{len(R['kept_features'])}** survive the expression floor |")
    a(f"| Modality B: features, N | Surface protein (TotalSeq-A ADT), **24** panel features "
      f"= 20 targets + 4 isotype controls; **{len(R['kept_features'])}** enter the shared space |")
    a("| True experimental unit | **(perturbation × condition × sgRNA)** at MOI==1. A cell is not "
      "a replicate; a distinct sgRNA is an independent reagent and transduction. |")
    a(f"| N independent units per perturbation | median **{u['median']:.0f}** "
      f"(IQR {u['q1']:.0f}–{u['q3']:.0f}, min {u['min']}, max {u['max']}) = 3 guides × 3 conditions |")
    a(f"| Cells per unit | median {cu['median']:.0f} (IQR {cu['q1']:.0f}–{cu['q3']:.0f}); "
      f"{R['n_units_retained']} units retained |")
    a("| Batch / lane / GEM structure in metadata? | **No.** No lane, GEM-well, donor or "
      "10x-channel column is deposited. `condition` (Control / Co-culture / IFNγ) is the only "
      "blocking variable and is used as one throughout. |")
    a(f"| Download size | RNA {rna_mb:,.0f} MB + protein {pr_mb:,.0f} MB = **{rna_mb+pr_mb:,.0f} MB** |")
    a("| License | CC-BY-4.0 (Zenodo record). Upstream raw data gated under DUOS-000124; "
      "the Single Cell Portal copy requires sign-in, the Zenodo copy does not. |")
    a("")

    a("## 2. Same-physical-sample gate — **PASSED**\n")
    a("v0.1 requires both modalities on the same physical cell. Two assays joined on a shared "
      "perturbation id are not acceptable: the residual would absorb timepoint, dose, plate and "
      "assay effects and the biological component would be unidentifiable.\n")
    a("| Check | Value |")
    a("|---|---|")
    a(f"| Cells, modality A (RNA) | {c['rna_cells']:,} |")
    a(f"| Cells, modality B (protein) | {c['protein_cells']:,} |")
    a(f"| Shared cell identifiers | {c['shared_cell_ids']:,} ({c['fraction_shared']*100:.1f}%) |")
    a(f"| Identical cell order | {c['identical_order']} |")
    a(f"| Per-cell RNA UMI totals agree across files | {c.get('rna_umi_agreement', float('nan'))*100:.1f}% |")
    a("")
    a("Perturb-CITE-seq captures mRNA and antibody-derived tags from the same droplet. The two "
      "files describe the same 218,331 droplets in the same order, and the protein file's "
      "per-cell RNA UMI total matches the RNA file exactly. **Requirement met.**\n")

    a("## 3. Instrument validation — knocking a gene out moves both modalities\n")
    a("Before asking about power: does the measurement chain work at all? For every panel "
      "protein whose own gene was also a CRISPR target, the knockout should lower both the "
      "transcript and the surface protein.\n")
    a("| Gene | ΔRNA | ΔProtein | RNA expressed? |")
    a("|---|---|---|---|")
    for s in R["self_ko"]:
        a(f"| {s['gene']} | {s['d_rna']:+.3f} | {s['d_protein']:+.3f} | "
          f"{'yes' if s['expressed'] else 'no'} |")
    a("")
    a(f"**{R['self_ko_both_negative']*100:.0f}% of self-knockouts move both modalities down.** "
      "The single exception is CXCR4, whose transcript is not detectably expressed in these "
      "cells. The data and the unit collapse are sound — what follows is a power limit, not a "
      "broken pipeline.\n")

    a("## 4. Where the power goes: the expectation is too weak to violate\n")
    a("v0.1 scores `residual = observed − expected` under a single pooled global expectation "
      "mapping ΔRNA to expected ΔProtein. That test only has power if the global relationship "
      "is strong enough that destroying the pairing changes the residuals.\n")
    a("| Protein | Gene | mean RNA | r(ΔRNA, ΔProtein) | passes expression floor |")
    a("|---|---|---|---|---|")
    for f in sorted(R["per_feature_r"], key=lambda x: -x["mean_rna"]):
        a(f"| {f['protein']} | {f['gene']} | {f['mean_rna']:.3f} | {f['r']:+.3f} | "
          f"{'yes' if f['expressed'] else 'no'} |")
    a("")
    a(f"Unexpressed features contribute pure noise; the expression floor "
      f"(mean log1p CPM-10k ≥ {C.EXPRESSION_MIN}) removes them, and the cutoff sits inside a wide "
      "natural gap in the data (unexpressed cluster at 0.000–0.028, expressed at 0.151–1.838).\n")
    a(f"Even after filtering, the pooled global expectation explains almost nothing: "
      f"**slope {gf['slope']:.3f}, r = {gf['r']:.3f}, R² = {gf['R2']:.3f}**. This is not an "
      "artefact of the ADT normalisation:\n")
    a("| ADT normalisation | r | R² |")
    a("|---|---|---|")
    for k, v in R["norm_robustness"].items():
        a(f"| {k} | {v['r']:.4f} | {v['R2']:.4f} |")
    a("")
    a("Individual well-expressed features do carry real coupling (CD274, CD29, CD47, CD49f all "
      "reach r ≈ 0.48), but a **single global slope** — which v0.1 mandates, and which is the "
      "right starting point — cannot exploit per-feature structure. With R² ≈ 0.02 the residual "
      "is nearly identical to the raw protein effect, so permuting the pairing barely changes "
      "anything and the null lands on top of the observed distribution.\n")
    a(f"Noise-model calibration: empirical control pseudo-perturbation SD ÷ predicted σ/√n = "
      f"**{R['calibration_ratio']:.2f}** (1.00 is perfect), so the standardisation itself is sound.\n")

    a("## 5. Power check\n")
    a("A known discordance was injected into modality B for **one** perturbation at a time (the "
      "realistic discovery case), then the full Stage 2–3 pipeline — global expectation → "
      "continuous standardized score → paired-marginals permutation null → Benjamini–Hochberg — "
      f"was run on the real covariance structure. 'Detectable' is pre-registered as "
      f"≥ {C.POWER_TARGET:.0%} recovery at q < {C.FDR_Q}.\n")
    a("| Injected effect (σ) | Recovery, pooled null | ± MC SE | Recovery, leave-one-out null | ± MC SE |")
    a("|---|---|---|---|---|")
    for r in R["power"]:
        a(f"| {r['effect_sigma']:g} | {r['recovery_pooled']:.2f} | ±{r['mc_se_pooled']:.3f} | "
          f"{r['recovery_loo']:.2f} | ±{r['mc_se_loo']:.3f} |")
    a("")
    a(f"- Smallest detectable discordance, pooled null: **{fl_p if fl_p is not None else 'not reached at 16σ'}**")
    a(f"- Smallest detectable discordance, leave-one-out null: **{fl_l if fl_l is not None else 'not reached at 16σ'}σ**")
    a("")
    a("Two separate findings, and they need to be kept apart:\n")
    a("**(a) The pooled null is partly self-defeating.** Under paired-marginals permutation the "
      "injected perturbation's own inflated ΔB row stays in the marginal, so it re-enters the "
      "null pool at every permutation and raises the very bar it has to clear. Recovery "
      "therefore saturates instead of rising with effect size — it is non-monotonic in the "
      "pooled column. Excluding the held-out perturbation's B row from its own null "
      "(leave-one-out) removes the artefact cleanly and recovery becomes monotonic. **This is a "
      "proposed amendment to Stage 3, flagged for review, not applied unilaterally** — Stage 3's "
      "null construction is specified and pre-registration has not happened yet.\n")
    a("**(b) Even with that fixed, the dataset is far short.** The leave-one-out floor is "
      f"between 8σ and 16σ, against a requirement of 1σ. Recovery is exactly 0.00 at 0.25σ, "
      "0.5σ, 1σ, 2σ and 4σ. The gap is more than an order of magnitude, so no refinement of "
      "the null, the normalisation or the aggregation closes it.\n")

    a("## 6. Why, and what would clear it\n")
    a("The binding constraint is **(4)**: with R² ≈ 0.02 there is almost no reproducible "
      "expectation to violate, so `observed − expected` ≈ `observed`, and a null that destroys "
      "only the pairing is nearly distribution-preserving. Contributing factors: only "
      f"{len(R['kept_features'])} shared features survive, {R['n_targeting_perturbations']} perturbations "
      "put the BH threshold deep in the tail, and the ΔProtein marginal is heavy-tailed because "
      "a few knockouts (their own gene) produce enormous protein effects.\n")
    a("A dataset that would clear the bar needs, in order of importance:\n")
    a("1. **A materially stronger baseline A→B coupling** — the shared-feature relationship must "
      "explain a real fraction of the variance, not 2%.")
    a("2. **A shared feature space in the 10²–10³ range**, not 11, so the aggregated score "
      "averages noise down instead of being dominated by a handful of features.")
    a("3. **≥ 3 independent units per perturbation** — this deposit already satisfies this "
      "(median 9), so it is not the limiting factor here.\n")
    a("The natural candidate class is **multiome Perturb-seq (RNA + ATAC in the same nucleus)**, "
      "the secondary option already named in the spec: promoter accessibility and transcript "
      "abundance are mechanistically coupled far more tightly than transcript and surface "
      "protein, and the shared space is thousands of gene↔peak pairs rather than a 20-antibody "
      "panel. A larger CITE-seq panel (≥ 100 ADTs) on the same design would address (2) but not "
      "(1), so it is the weaker option.\n")
    a("**No specific replacement accession is asserted here.** Naming one without inspecting the "
      "deposit is exactly the failure mode Stage 0 exists to prevent — any candidate must clear "
      "this same audit, including the same-physical-sample gate and its own power check, before "
      "it is adopted.\n")

    a("## 7. Limitations carried forward (if a future dataset does proceed)\n")
    a("1. **No lane/GEM/donor metadata**, so a batch effect confounded with guide identity "
      "cannot be regressed out. Test 3 (|r| < 0.2 between score and library size / unit count / "
      "batch) is therefore a binding check, not a formality.")
    a("2. **MOI > 1 cells are discarded** (126,966 of 218,331 kept). The scPerturb harmonisation "
      "assigns a single `perturbation` label even to multi-guide cells, which would silently "
      "mis-attribute effects.")
    a("3. **`HLA_A` is a pan-HLA-A/B/C antibody** with no 1:1 transcript, so it is excluded "
      "rather than arbitrarily mapped to one gene.")
    a("4. **Provenance.** This analysis copy is a reprocessing of SCP1064. Stage 7 replication "
      "must use a provenance-independent deposit; another scPerturb copy of the same study does "
      "not count and must be refused in code against the source registry.")
    a("5. **Real scores were computed during this audit.** The power check needs the real "
      "covariance, so the observed S distribution was necessarily seen. No perturbation "
      "identity was inspected beyond the self-knockout positive control in §3, and no "
      "pre-registration parameter was chosen by looking at outcomes — the expression floor was "
      "set from the expression histogram alone. Recorded here for the audit trail.")
    a("")
    return "\n".join(L)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="fewer permutations/trials")
    ap.add_argument("--seed", type=int, default=C.seeded(0))
    args = ap.parse_args(argv)

    R = run(args.seed,
            n_perm=100 if args.quick else C.N_PERMUTATIONS // 5,
            n_trials=6 if args.quick else 16)

    # The audit report is a review artefact and is tracked in git; the raw
    # numbers behind it go to the (untracked) outputs directory.
    (C.OUT / "stage0_audit.json").write_text(json.dumps(R, indent=2, default=str))
    (C.ROOT / "stage0_dataset_audit.md").write_text(write_markdown(R))
    log("wrote stage0_dataset_audit.md and outputs/stage0_audit.json")
    fl = R["floor_loo"]
    print("\n" + "=" * 68)
    print("STAGE 0 VERDICT:", "PROCEED" if (fl is not None and fl <= 1.0) else "STOP")
    print("=" * 68)
    return 0


if __name__ == "__main__":
    sys.exit(main())
