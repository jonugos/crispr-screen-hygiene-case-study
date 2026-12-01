"""Automated pipeline hygiene checks for functional-genomics biomarker discovery.

Implements four transferable, fail-fast checks:
1. Screen & growth-format verification (prevents 2D 'Mixed/Unknown' lines being labeled 3D Organoids).
2. Transitive multi-identifier donor & derivative overlap verification across Cohort partitions
   (connected components across ModelID, PatientID, SangerModelID, WTSIMasterCellID, COSMICID,
   RRID, and StrippedCellLineName).
3. Conservation-checked sample attrition logging from raw matrix -> partition -> final N_analyzed.
4. Direct CRISPR screen-quality computation via Strictly Standardized Mean Difference / NNMD
   (positive vs negative control genes, strictly excluding all candidate predictors/targets).
"""

from __future__ import annotations

from collections import defaultdict
from typing import Iterable, Mapping

import numpy as np
import pandas as pd


EXCLUDED_CONTROL_GENES = {
    "ALAS1", "UROD", "ALAD", "HMBS", "UROS", "CPOX", "PPOX", "FECH",
    "HMGCS1", "FDPS", "SQLE", "FDFT1",
    "TUBB", "TUBB4B", "HLA-A", "HLA-B", "HLA-C",
    "PRKACA", "PRKAR1A", "GNAI2", "ACSL4",
    "ALG1", "DPAGT1", "MPDU1",
}


def build_donor_derivative_components(
    model_df: pd.DataFrame,
    cmp_model_list_df: pd.DataFrame | None = None,
) -> tuple[dict[str, str], pd.DataFrame]:
    """Build connected components across all donor and derivative identifiers.

    Returns (model_id -> component_id, node_summary_df).
    """
    parent: dict[str, str] = {}

    def find(x: str) -> str:
        while parent.get(x, x) != x:
            parent[x] = parent.get(parent[x], parent[x])
            x = parent[x]
        return x

    def union(a: str, b: str) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    def clean_val(v) -> str | None:
        if pd.isna(v):
            return None
        s = str(v).strip()
        if not s or s.lower() in {"nan", "none", "unknown", "na"}:
            return None
        if s.endswith(".0") and s[:-2].isdigit():
            s = s[:-2]
        return s

    id_cols = [
        ("ModelID", "MID"),
        ("PatientID", "PID"),
        ("SangerModelID", "SIDM"),
        ("WTSIMasterCellID", "WTSI"),
        ("COSMICID", "COSMIC"),
        ("RRID", "RRID"),
        ("StrippedCellLineName", "STRIP"),
    ]

    all_mids = []
    for _, row in model_df.iterrows():
        mid = clean_val(row.get("ModelID"))
        if not mid:
            continue
        root_key = f"MID:{mid}"
        parent.setdefault(root_key, root_key)
        all_mids.append(mid)
        for col, prefix in id_cols[1:]:
            if col in model_df.columns:
                val = clean_val(row.get(col))
                if val:
                    k = f"{prefix}:{val.upper() if prefix == 'STRIP' else val}"
                    parent.setdefault(k, k)
                    union(root_key, k)

    if cmp_model_list_df is not None and len(cmp_model_list_df) > 0:
        for _, row in cmp_model_list_df.iterrows():
            sidm = clean_val(row.get("model_id"))
            if not sidm:
                continue
            cmp_root = f"SIDM:{sidm}"
            parent.setdefault(cmp_root, cmp_root)
            for col, prefix in [
                ("patient_id", "CMP_PID"),
                ("RRID", "RRID"),
                ("COSMIC_ID", "COSMIC"),
                ("BROAD_ID", "MID"),
            ]:
                if col in cmp_model_list_df.columns:
                    val = clean_val(row.get(col))
                    if val:
                        k = f"{prefix}:{val}"
                        parent.setdefault(k, k)
                        union(cmp_root, k)

    mid_to_comp = {mid: find(f"MID:{mid}") for mid in all_mids}
    comp_members: dict[str, list[str]] = defaultdict(list)
    for mid, comp in mid_to_comp.items():
        comp_members[comp].append(mid)

    return mid_to_comp, pd.DataFrame(
        {"ModelID": list(mid_to_comp.keys()), "DonorDerivativeComponent": list(mid_to_comp.values())}
    )


def verify_screen_growth_format(
    cohort_name: str,
    model_ids: Iterable[str],
    expected_format: str,
    model_df: pd.DataFrame,
    ng3d_meta: pd.DataFrame | None = None,
    screen_map: pd.DataFrame | None = None,
    qc_df: pd.DataFrame | None = None,
) -> dict:
    """Assert growth-format consistency for a cohort before allowing downstream evaluation.

    expected_format in {'2D', '3D_Organoid'}.
    """
    mids = sorted(set(str(x) for x in model_ids))
    if not mids:
        return {
            "cohort": cohort_name,
            "expected_format": expected_format,
            "n_models": 0,
            "n_screens": 0,
            "screen_types": {},
            "n_nextgen_true": 0,
            "n_traditional2d_true": 0,
            "status": "EMPTY_PASS",
        }

    m_sub = model_df[model_df["ModelID"].astype(str).isin(mids)]
    n_nextgen = 0
    n_trad2d = 0
    if ng3d_meta is not None and len(ng3d_meta) > 0:
        ng_sub = ng3d_meta[ng3d_meta["ModelID"].astype(str).isin(mids)]
        if "IsNextGen" in ng_sub.columns:
            n_nextgen = int((ng_sub["IsNextGen"].astype(str).str.upper() == "TRUE").sum())
        if "IsTraditional2D" in ng_sub.columns:
            n_trad2d = int((ng_sub["IsTraditional2D"].astype(str).str.upper() == "TRUE").sum())

    screen_types: dict[str, int] = {}
    n_screens = 0
    if screen_map is not None and qc_df is not None:
        sm = screen_map[screen_map["ModelID"].astype(str).isin(mids)].merge(
            qc_df[["ScreenID", "ScreenType", "Library"]], on="ScreenID", how="left"
        )
        n_screens = int(len(sm))
        screen_types = sm["ScreenType"].fillna("Unknown").astype(str).value_counts().to_dict()

    if expected_format == "3D_Organoid":
        # Strict automated gate: zero traditional 2D models or 2DS screens allowed in a 3D organoid cohort
        assert n_trad2d == 0, f"{cohort_name}: Found {n_trad2d} IsTraditional2D==True models in 3D cohort!"
        assert n_nextgen == len(mids) or len(mids) == 0, (
            f"{cohort_name}: Only {n_nextgen}/{len(mids)} models have IsNextGen==True!"
        )
        bad_2ds = screen_types.get("2DS", 0)
        assert bad_2ds == 0, f"{cohort_name}: Found {bad_2ds} '2DS' screens in 3D_Organoid cohort!"
    elif expected_format == "2D":
        # Flag if any genuine 3DO/3DN screen leaked into a 2D cohort
        bad_3d = screen_types.get("3DO", 0) + screen_types.get("3DN", 0)
        assert bad_3d == 0, f"{cohort_name}: Found {bad_3d} genuine 3D screens inside a 2D cohort!"
        assert n_nextgen == 0, f"{cohort_name}: Found {n_nextgen} IsNextGen==True models inside 2D cohort!"

    growth_counts = m_sub["GrowthPattern"].fillna("NaN").astype(str).value_counts().to_dict() if len(m_sub) else {}
    return {
        "cohort": cohort_name,
        "expected_format": expected_format,
        "n_models": int(len(mids)),
        "n_screens": n_screens,
        "screen_types": screen_types,
        "growth_patterns": growth_counts,
        "n_nextgen_true": n_nextgen,
        "n_traditional2d_true": n_trad2d,
        "status": "PASS",
    }


def verify_zero_donor_derivative_overlap(
    partitions: Mapping[str, Iterable[str]],
    model_df: pd.DataFrame,
    cmp_model_list_df: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Assert zero ModelID and zero DonorDerivativeComponent overlap across mutually exclusive cohorts."""
    mid_to_comp, _ = build_donor_derivative_components(model_df, cmp_model_list_df=cmp_model_list_df)
    part_names = list(partitions.keys())
    part_sets = {k: set(str(x) for x in v) for k, v in partitions.items()}
    comp_sets = {
        k: {mid_to_comp.get(m, f"MID:{m}") for m in s}
        for k, s in part_sets.items()
    }

    rows = []
    for i in range(len(part_names)):
        for j in range(i + 1, len(part_names)):
            a, b = part_names[i], part_names[j]
            m_ov = sorted(part_sets[a] & part_sets[b])
            c_ov = sorted(comp_sets[a] & comp_sets[b])
            assert len(m_ov) == 0, f"ModelID overlap between {a} and {b}: {m_ov}"
            assert len(c_ov) == 0, f"Donor/derivative overlap between {a} and {b}: {c_ov}"
            rows.append({
                "Cohort_A": a,
                "N_A": len(part_sets[a]),
                "Cohort_B": b,
                "N_B": len(part_sets[b]),
                "ModelID_Overlap": len(m_ov),
                "DonorDerivativeComponent_Overlap": len(c_ov),
                "Status": "PASS",
            })
    return pd.DataFrame(rows)


def build_attrition_record(
    cohort: str,
    test_name: str,
    n_raw_matrix: int,
    n_partition_assigned: int,
    n_missing_y: int,
    n_missing_x: int,
    n_missing_cn_or_cov: int,
    n_analyzed: int,
    imputed_covariates: dict[str, int] | None = None,
    notes: str = "",
) -> dict:
    """Create and validate an exact sample attrition record."""
    n_dropped_post_part = n_missing_y + n_missing_x + n_missing_cn_or_cov
    assert n_partition_assigned - n_dropped_post_part == n_analyzed, (
        f"Attrition arithmetic mismatch for {cohort} / {test_name}: "
        f"{n_partition_assigned} - ({n_missing_y}+{n_missing_x}+{n_missing_cn_or_cov}) != {n_analyzed}"
    )
    return {
        "Cohort": cohort,
        "Test": test_name,
        "N_Raw_Matrix": int(n_raw_matrix),
        "N_Partition_Assigned": int(n_partition_assigned),
        "Dropped_Missing_Y": int(n_missing_y),
        "Dropped_Missing_X": int(n_missing_x),
        "Dropped_Missing_CN_or_Cov": int(n_missing_cn_or_cov),
        "N_Analyzed": int(n_analyzed),
        "Imputed_Covariates": str(imputed_covariates or {}),
        "Notes": notes,
    }


def compute_crispr_screen_nnmd(
    dep_df: pd.DataFrame,
    pos_ctrl_genes: Iterable[str],
    neg_ctrl_genes: Iterable[str],
) -> pd.Series:
    """Compute Strictly Standardized Mean Difference / NNMD screen quality per model.

    NNMD = (mean(neg_controls) - mean(pos_controls)) / std(neg_controls).
    Higher positive values indicate stronger essential vs non-essential separation.
    Candidate predictors and target genes are explicitly stripped before computation.
    """
    pos_cols = [g for g in pos_ctrl_genes if g in dep_df.columns and g not in EXCLUDED_CONTROL_GENES]
    neg_cols = [g for g in neg_ctrl_genes if g in dep_df.columns and g not in EXCLUDED_CONTROL_GENES]
    if len(pos_cols) < 10 or len(neg_cols) < 10:
        raise ValueError(f"Insufficient control genes for NNMD: pos={len(pos_cols)}, neg={len(neg_cols)}")
    pos_mat = dep_df[pos_cols].to_numpy(dtype=float)
    neg_mat = dep_df[neg_cols].to_numpy(dtype=float)
    pos_mean = np.nanmean(pos_mat, axis=1)
    neg_mean = np.nanmean(neg_mat, axis=1)
    neg_sd = np.maximum(np.nanstd(neg_mat, axis=1, ddof=1), 1e-4)
    nnmd = (neg_mean - pos_mean) / neg_sd
    return pd.Series(nnmd, index=dep_df.index, name="Screen_NNMD")
