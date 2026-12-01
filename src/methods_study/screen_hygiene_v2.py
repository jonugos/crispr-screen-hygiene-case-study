"""Post-benchmark refined screen-level hygiene prototype (W2_Refined_ScreenLevel).

NOTE: Developed AFTER freezing the external benchmark protocol and observing W1's
model-vs-screen false exclusion on Han et al. (PMC7368463). Kept separate from
src/pipeline_hygiene.py (W1_Audit_v1_Unmodified) so v1 remains strictly untouched.
"""

from __future__ import annotations

import re
from collections import defaultdict
from typing import Iterable

import pandas as pd

DERIVED_TOKEN_RE = re.compile(r"(_avg$|3dto2d|3d/2d|_2d_to_invivo|_3d_to_invivo)", re.I)
SCREEN_FORMAT_RULES = [
    (re.compile(r"_invivo$", re.I), "InVivo_Xenograft"),
    (re.compile(r"_3d$", re.I), "3D_Spheroid"),
    (re.compile(r"_2d$", re.I), "2D_Monolayer"),
]
H_SERIES_RE = re.compile(r"^H(\d{2,4}[A-Z]?)$", re.I)


def canonical_cell_line_token(raw_name: str) -> str:
    """Extract canonical cell-line token from screen ID and harmonize ATCC H### -> NCIH###."""
    base = str(raw_name).strip()
    for suf in ["_2d_to_invivo", "_3d_to_invivo", "_3dto2d", "_3d", "_2d", "_invivo"]:
        if base.lower().endswith(suf):
            base = base[: -len(suf)]
            break
    stripped = re.sub(r"[^A-Za-z0-9]", "", base).upper()
    m = H_SERIES_RE.match(stripped)
    if m:
        return f"NCIH{m.group(1).upper()}"
    return stripped


def classify_screen_column_v2(col_name: str, explicit_screen_format: str | None = None) -> str:
    """Classify screen column strictly from screen-level assay metadata/suffix (independent of model 2D history)."""
    s = str(col_name).strip()
    if DERIVED_TOKEN_RE.search(s):
        return "Derived_Summary_Contrast"
    if explicit_screen_format:
        return explicit_screen_format
    for pat, label in SCREEN_FORMAT_RULES:
        if pat.search(s):
            return label
    return "Unknown_Format"


def resolve_external_donors_v2(
    screen_columns: Iterable[str],
    model_df: pd.DataFrame,
    existing_components: dict[str, str],
) -> tuple[pd.DataFrame, dict[str, set[str]]]:
    """Resolve external screen labels to canonical cell-line tokens and DepMap donor/derivative components."""
    strip_to_mids: dict[str, list[str]] = defaultdict(list)
    for _, r in model_df.iterrows():
        st = r.get("StrippedCellLineName")
        mid = r.get("ModelID")
        if pd.notna(st) and pd.notna(mid):
            strip_to_mids[str(st).strip().upper()].append(str(mid).strip())

    rows = []
    comp_to_screens: dict[str, set[str]] = defaultdict(set)
    for col in screen_columns:
        fmt = classify_screen_column_v2(col)
        canon = canonical_cell_line_token(col)
        mids = strip_to_mids.get(canon, []) if fmt != "Derived_Summary_Contrast" else []
        primary_mid = sorted(mids)[0] if mids else None
        comp = existing_components.get(primary_mid, f"EXT_STR:{canon}") if primary_mid else f"EXT_STR:{canon}"
        if fmt != "Derived_Summary_Contrast":
            comp_to_screens[comp].add(str(col))
        rows.append({
            "Screen_Column": str(col),
            "W2_Screen_Format": fmt,
            "Canonical_CellLine": canon,
            "Matched_DepMap_ModelID": primary_mid or "",
            "Resolved_Donor_Component": comp,
        })
    return pd.DataFrame(rows), dict(comp_to_screens)
