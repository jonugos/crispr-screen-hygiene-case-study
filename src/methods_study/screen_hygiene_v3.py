"""Dataset-agnostic screen-level hygiene classifier (W3_General_Ontology_PreFrozen).

Developed from structural principles and multi-format ontologies across Han et al. (2020)
and Neiswender et al. (2026) BEFORE downloading any spreadsheet from Zimmerman et al.
(Nature Communications 2025, PMC11885535), then frozen in Git prior to out-of-sample testing.

Key design principles:
1. Assay format depends strictly on the physical screen substrate/environment
   (InVivo_Tumour > explicit 3D_Culture > explicit 2D_Culture > model fallback),
   so explicit assay context overrides Model.csv / cell-line origin labels (e.g.
   2D adherent lines grown in 3D Matrigel domes or xenografts; 3D organoids grown
   flat on 2D plastic).
2. Column roles separate gene/reagent metadata identifiers, derived statistical/
   baseline/contrast/summary columns (including T0 baseline, p-values, FDR, contrasts
   spanning >=2 format classes, pan-line averages, and within-(donor,format) means when
   replicate siblings exist), and valid endpoint functional screens.
3. Cross-study donor/derivative resolution harmonizes ACH/SIDM IDs, delimited 4-digit
   NextGen numeric prefixes, punctuation-stripped CellLineName / StrippedCellLineName /
   CCLEName prefixes, and ATCC/NCI H#### <-> NCIH#### aliases via longest whole-token
   matching before mapping to PatientID/CellLine connected components.
"""

from __future__ import annotations

import re
from collections import defaultdict
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd

from xlsx_minimal_reader import list_sheets, read_sheet_rows

# Assay environment regexes (checked strictly by token boundary; underscore treated as separator)
INVIVO_RE = re.compile(
    r"\b(in[\s_/-]*vivo|invivo|vivo|xenograft\w*|tumou?r\w*|orthotopic|subcutaneous|flank|allograft|mouse|mice|murine|pdx)\b",
    re.I,
)
EXPLICIT_3D_RE = re.compile(
    r"\b(3d|3do|dome\w*|matrigel|spheroid\w*|tumou?roid\w*|ultralow|ultra[\s_/-]*low|ula|hydrogel|scaffold|hanging[\s_/-]*drop|spinner)\b",
    re.I,
)
EXPLICIT_2D_RE = re.compile(
    r"\b(2d|2ds|plastic|monolayer\w*|tcp|flat[\s_/-]*bottom|dish|dishes|plate|flask|in[\s_/-]*vitro|invitro|vitro|passaged|cultured?[\s_/-]*cells?|\bculture\w*)\b",
    re.I,
)
ORGANOID_ORIGIN_RE = re.compile(r"\borganoid\w*\b", re.I)
TRADITIONAL_2D_ORIGIN_RE = re.compile(r"\b(adherent|suspension)\b", re.I)

# Derived / non-endpoint column patterns
META_COL_RE = re.compile(
    r"^(gene(\s+symbol|\s+id|\s+name)?|symbol|hgnc\w*|entrez\w*|ensembl\w*|sgrna\w*|guide\w*|oligo\w*|sequence|barcode\w*|primer\w*|pathway\w*|category|class|control\w*|description|annotation|note|notes|rank|goodsgrna|num[\s_/-]*sgrna|n[\s_/-]*sgrna|chr|chromosome|start|end)$",
    re.I,
)
BASELINE_T0_RE = re.compile(
    r"\b(t0|t[\s_/-]*0|day[\s_/-]*0|d0|initial|plasmid|input|pre[\s_/-]*passage|baseline[\s_/-]*pool|day[\s_/-]*zero)\b",
    re.I,
)
STAT_DISPERSION_RE = re.compile(
    r"\b(p[\s_/-]*val\w*|pvalue|p[\s_/-]*value|fdr|q[\s_/-]*val\w*|qvalue|padj|p[\s_/-]*adj|adj[\s_/-]*p\w*|bh[\s_/-]*p\w*|t[\s_/-]*stat\w*|tstat|statistic|wald|chi2|sd|std|stdev|sem|se|var|variance|ci95|ci[\s_/-]*low|ci[\s_/-]*high|lfcse|neg[\s_/-]*rank|pos[\s_/-]*rank|neg[\s_/-]*score|pos[\s_/-]*score)\b",
    re.I,
)
STANDALONE_P_RE = re.compile(r"(?:^|[\s:_-])(p|q)(?:$|[\s:_-])", re.I)
CONTRAST_TOKEN_RE = re.compile(
    r"(3dto2d|2dto3d|3d/2d|2d/3d|[\s_-]to[\s_-]|\bvs\.?\b|\bversus\b|\bminus\b|\bdiff\w*\b|\bdelta\b|\bcontrast\b|\bratio\b|\blog2?fc[\s_/-]*(ratio|diff|vivo|vitro|3d|2d)\b)",
    re.I,
)
PAN_GROUP_RE = re.compile(r"\b(all|pan|combined|pooled|overall|consensus|grand|across[\s_/-]*lines?)\b", re.I)
SUMMARY_AGG_RE = re.compile(r"\b(avg|average|mean|median|summary)\b", re.I)

MEDIA_SF_RE = re.compile(r"\b(sf|serum[\s_/-]*free|serumfree)\b", re.I)
MEDIA_SERUM_RE = re.compile(r"\b(serum|fbs)\b", re.I)
MEDIA_BASE_RE = re.compile(r"\b(nat|alt)\b", re.I)

H_SERIES_RE = re.compile(r"^H(\d{2,4}[A-Z]?)$", re.I)
ACH_RE = re.compile(r"\b(ACH-\d{6})\b", re.I)
SIDM_RE = re.compile(r"\b(SIDM\d{5})\b", re.I)
NG4_RE = re.compile(r"\b(0\d{3}|[1-9]\d{3})(?=[\s_-]+(?:adh|org)\b)", re.I)
NG4_ANY_RE = re.compile(r"^(\d{4})$")
STOP_ALIAS_TOKENS = {
    "ALL", "CELL", "LINE", "LINES", "SCREEN", "SCREENS", "VIVO", "VITRO",
    "DOME", "PLASTIC", "SERUM", "FREE", "MEAN", "AVG", "ZSCORE", "SCORE",
    "NORM", "CTRL", "CONTROL", "REP", "REP1", "REP2", "REP3", "REP4",
    "LFC", "LOGFC", "FOLD", "CHANGE", "DATA", "TABLE", "SHEET", "GENE",
    "PDAC", "LUAD", "NSCLC", "HUMAN", "TUMOR", "TUMOUR", "CULTURE",
}


def _norm_sep(text: str) -> str:
    """Normalize underscores and punctuation into spaces for regex boundary matching."""
    return re.sub(r"[_/|.:()\[\]-]+", " ", str(text or "")).strip()


def _detect_format_flags(text: str) -> set[str]:
    norm = _norm_sep(text)
    flags: set[str] = set()
    if INVIVO_RE.search(norm):
        flags.add("InVivo_Tumour")
    if EXPLICIT_3D_RE.search(norm):
        flags.add("3D_Culture")
    if EXPLICIT_2D_RE.search(norm):
        flags.add("2D_Culture")
    return flags


def classify_assay_format_v3(label: str, sample_meta_text: str = "") -> str:
    """Determine physical assay substrate strictly from explicit screen/sample context."""
    combined = f"{label} {sample_meta_text}".strip()
    norm = _norm_sep(combined)
    flags = _detect_format_flags(combined)
    if len(flags) >= 2:
        # Multi-format string without explicit separation belongs to Derived_Summary_Contrast
        return "MultiFormat_Ambiguous"
    if "InVivo_Tumour" in flags:
        return "InVivo_Tumour"
    if "3D_Culture" in flags:
        return "3D_Culture"
    if "2D_Culture" in flags:
        return "2D_Culture"
    if ORGANOID_ORIGIN_RE.search(norm):
        return "3D_Culture"
    if TRADITIONAL_2D_ORIGIN_RE.search(norm):
        return "2D_Culture"
    return "Unknown_Format"


def extract_media_covariate_v3(label: str) -> dict[str, str]:
    """Extract media supplement (Serum vs Serum_Free) and base media tag when labeled."""
    norm = _norm_sep(label)
    if MEDIA_SF_RE.search(norm):
        supp = "Serum_Free"
    elif MEDIA_SERUM_RE.search(norm):
        supp = "Serum"
    else:
        supp = "Unspecified"
    m_base = MEDIA_BASE_RE.search(norm)
    base = m_base.group(1).upper() if m_base else "Unspecified"
    return {"media_supplement": supp, "media_base": base}


def classify_screen_column_v3(
    col_label: str,
    sample_meta_text: str = "",
    has_replicate_siblings: bool = False,
    has_resolved_donor: bool | None = None,
) -> dict[str, str]:
    """Classify any phenotype/matrix column into Role + AssayFormat without DepMap history leakage."""
    raw = str(col_label).strip()
    combined = f"{raw} {sample_meta_text}".strip()
    norm = _norm_sep(combined)
    norm_raw = _norm_sep(raw)

    # Check leaf header directly when sheet::col format is passed
    leaf = raw.split("::")[-1].strip() if "::" in raw else raw
    leaf_norm = _norm_sep(leaf)
    if META_COL_RE.match(leaf_norm):
        return {"role": "Metadata_Identifier", "format": "Not_A_Screen", "reason": "metadata_column_name"}

    if BASELINE_T0_RE.search(norm):
        return {"role": "Derived_Summary_Contrast", "format": "Derived_Summary_Contrast", "reason": "baseline_t0_input"}

    if STAT_DISPERSION_RE.search(norm_raw) or STANDALONE_P_RE.search(leaf_norm):
        return {"role": "Derived_Summary_Contrast", "format": "Derived_Summary_Contrast", "reason": "statistical_metric"}

    flags = _detect_format_flags(combined)
    if len(flags) >= 2 or CONTRAST_TOKEN_RE.search(norm):
        return {"role": "Derived_Summary_Contrast", "format": "Derived_Summary_Contrast", "reason": "cross_format_contrast"}

    if PAN_GROUP_RE.search(norm):
        return {"role": "Derived_Summary_Contrast", "format": "Derived_Summary_Contrast", "reason": "pan_line_summary"}

    has_summary_word = bool(SUMMARY_AGG_RE.search(norm))
    if has_summary_word:
        if has_resolved_donor is False or has_replicate_siblings:
            reason = "no_single_donor_summary" if has_resolved_donor is False else "within_arm_summary_with_replicates"
            return {"role": "Derived_Summary_Contrast", "format": "Derived_Summary_Contrast", "reason": reason}

    fmt = classify_assay_format_v3(raw, sample_meta_text=sample_meta_text)
    if fmt == "MultiFormat_Ambiguous":
        return {"role": "Derived_Summary_Contrast", "format": "Derived_Summary_Contrast", "reason": "cross_format_contrast"}
    return {"role": "Raw_Screen", "format": fmt, "reason": "explicit_assay_ontology"}


def _build_alias_lookup(model_df: pd.DataFrame) -> tuple[dict[str, set[str]], set[str]]:
    """Build stripped alias -> set of DepMap ModelIDs and all ModelID set."""
    alias_to_mids: dict[str, set[str]] = defaultdict(set)
    all_mids: set[str] = set()
    for _, r in model_df.iterrows():
        mid = str(r.get("ModelID", "")).strip()
        if not mid.startswith("ACH-"):
            continue
        all_mids.add(mid)
        candidates = [r.get("StrippedCellLineName"), r.get("CellLineName")]
        ccle = r.get("CCLEName")
        if pd.notna(ccle) and "_" in str(ccle):
            candidates.append(str(ccle).split("_", 1)[0])
        for c in candidates:
            if pd.isna(c):
                continue
            cleaned = re.sub(r"[^A-Za-z0-9]", "", str(c)).upper()
            if len(cleaned) >= 3 and cleaned not in STOP_ALIAS_TOKENS:
                alias_to_mids[cleaned].add(mid)
    return dict(alias_to_mids), all_mids


def _resolve_label_to_donor(
    label: str,
    alias_to_mids: dict[str, set[str]],
    all_mids: set[str],
    sidm_to_mid: dict[str, str],
    existing_components: dict[str, str],
) -> tuple[str, str, str]:
    """Resolve a single screen/column label to (Canonical_Token, DepMap_ModelID, Donor_Component)."""
    text = str(label).strip()

    # 1. Explicit ACH or SIDM identifier anywhere in label
    m_ach = ACH_RE.search(text.upper())
    if m_ach and m_ach.group(1) in all_mids:
        mid = m_ach.group(1)
        return mid, mid, existing_components.get(mid, f"MID:{mid}")

    m_sid = SIDM_RE.search(text.upper())
    if m_sid and m_sid.group(1) in sidm_to_mid:
        mid = sidm_to_mid[m_sid.group(1)]
        return m_sid.group(1), mid, existing_components.get(mid, f"MID:{mid}")

    # 2. NextGen 4-digit model prefix (e.g. 0048_Adh_..., 3052_Org_...)
    m_ng = NG4_RE.search(text)
    if m_ng:
        num = m_ng.group(1)
        mid = f"ACH-{int(num):06d}"
        if mid in all_mids:
            return num, mid, existing_components.get(mid, f"MID:{mid}")
        return num, "", f"EXT_NG:{mid}"

    # 3. Tokenize label into space/underscore/punctuation-delimited chunks AND hyphen-joined runs
    # Strip trailing assay/format/stat annotations from leaf name if clean
    raw_chunks = [c for c in re.split(r"[\s:;/|,()]+", text.upper()) if c]
    candidate_strings: list[str] = []

    # Generate contiguous sub-phrases (length 1..3 tokens) stripped of non-alphanumerics
    # so "MIA PaCa-2 in vitro" -> "MIAPACA2" and "BXPC-3" -> "BXPC3" match without matching "PC3".
    for i in range(len(raw_chunks)):
        for win in (3, 2, 1):
            if i + win <= len(raw_chunks):
                joined = re.sub(r"[^A-Z0-9]", "", "".join(raw_chunks[i : i + win]))
                if len(joined) >= 3 and joined not in STOP_ALIAS_TOKENS:
                    candidate_strings.append(joined)
        # Also split each chunk on underscores individually
        for sub in re.split(r"[_-]+", raw_chunks[i]):
            cleaned = re.sub(r"[^A-Z0-9]", "", sub)
            if len(cleaned) >= 3 and cleaned not in STOP_ALIAS_TOKENS:
                candidate_strings.append(cleaned)
                m_h = H_SERIES_RE.match(cleaned)
                if m_h:
                    candidate_strings.append(f"NCIH{m_h.group(1).upper()}")
            if NG4_ANY_RE.match(cleaned):
                candidate_strings.append(f"NG4:{cleaned}")

    # Expand H#### inside candidate_strings too
    expanded: list[str] = []
    seen = set()
    for cand in candidate_strings:
        if cand not in seen:
            seen.add(cand)
            expanded.append(cand)
        m_h = H_SERIES_RE.match(cand)
        if m_h:
            alias = f"NCIH{m_h.group(1).upper()}"
            if alias not in seen:
                seen.add(alias)
                expanded.append(alias)

    # Pick longest exact alias hit in Model.csv
    hits: list[tuple[int, str, str]] = []
    for cand in expanded:
        if cand.startswith("NG4:"):
            num = cand.split(":", 1)[1]
            mid = f"ACH-{int(num):06d}"
            if mid in all_mids:
                hits.append((6, num, mid))
        elif cand in alias_to_mids:
            for mid in sorted(alias_to_mids[cand]):
                hits.append((len(cand), cand, mid))

    if hits:
        hits.sort(key=lambda x: (-x[0], x[2]))
        _, canon, mid = hits[0]
        return canon, mid, existing_components.get(mid, f"MID:{mid}")

    # 4. Fallback canonical external token (non-format first token)
    for sub in re.split(r"[\s_:;/|()]+", text.upper()):
        cleaned = re.sub(r"[^A-Z0-9]", "", sub)
        if len(cleaned) >= 2 and cleaned not in STOP_ALIAS_TOKENS and not _detect_format_flags(cleaned):
            return cleaned, "", f"EXT_STR:{cleaned}"
    return "", "", "UNRESOLVED_DONOR"


def resolve_external_donors_v3(
    screen_labels: Iterable[str],
    model_df: pd.DataFrame,
    existing_components: dict[str, str],
    sample_meta_map: dict[str, str] | None = None,
    extra_model_ids: Iterable[str] | None = None,
) -> tuple[pd.DataFrame, dict[str, set[str]]]:
    """Classify all candidate matrix/screen columns with replicate-aware summary detection."""
    alias_to_mids, all_mids = _build_alias_lookup(model_df)
    if extra_model_ids is not None:
        all_mids = set(all_mids) | {str(m).strip() for m in extra_model_ids if str(m).strip().startswith("ACH-")}
    sidm_to_mid: dict[str, str] = {}
    if "SangerModelID" in model_df.columns:
        for _, r in model_df[["ModelID", "SangerModelID"]].dropna().iterrows():
            sidm_to_mid[str(r["SangerModelID"]).strip().upper()] = str(r["ModelID"]).strip()

    sample_meta_map = sample_meta_map or {}
    labels = [str(x).strip() for x in screen_labels]

    # Pass 1: resolve donor + preliminary format to detect within-(donor, format) replicate groups
    prelim: list[dict] = []
    donor_fmt_raw_counts: dict[tuple[str, str], int] = defaultdict(int)
    for col in labels:
        meta_txt = sample_meta_map.get(col, "")
        canon, mid, comp = _resolve_label_to_donor(col, alias_to_mids, all_mids, sidm_to_mid, existing_components)
        has_donor = bool(comp != "UNRESOLVED_DONOR" and canon)
        pre = classify_screen_column_v3(
            col,
            sample_meta_text=meta_txt,
            has_replicate_siblings=False,
            has_resolved_donor=has_donor,
        )
        is_agg = bool(SUMMARY_AGG_RE.search(_norm_sep(f"{col} {meta_txt}")))
        if pre["role"] == "Raw_Screen" and not is_agg and pre["format"] in {"2D_Culture", "3D_Culture", "InVivo_Tumour"} and has_donor:
            donor_fmt_raw_counts[(comp, pre["format"])] += 1
        prelim.append({
            "col": col,
            "meta_txt": meta_txt,
            "canon": canon,
            "mid": mid,
            "comp": comp,
            "has_donor": has_donor,
        })

    # Pass 2: final classification with replicate-sibling awareness
    rows = []
    comp_to_screens: dict[str, set[str]] = defaultdict(set)
    for item in prelim:
        col = item["col"]
        meta_txt = item["meta_txt"]
        comp = item["comp"]
        pre_fmt = classify_assay_format_v3(col, sample_meta_text=meta_txt)
        n_rep_sib = donor_fmt_raw_counts.get((comp, pre_fmt), 0)
        cls = classify_screen_column_v3(
            col,
            sample_meta_text=meta_txt,
            has_replicate_siblings=(n_rep_sib >= 2),
            has_resolved_donor=item["has_donor"],
        )
        media = extract_media_covariate_v3(f"{col} {meta_txt}")
        is_endpoint = cls["role"] == "Raw_Screen"
        if is_endpoint and item["has_donor"]:
            comp_to_screens[comp].add(col)
        rows.append({
            "Screen_Column": col,
            "W3_Column_Role": cls["role"],
            "W3_Screen_Format": cls["format"],
            "W3_Decision_Reason": cls["reason"],
            "Media_Supplement": media["media_supplement"],
            "Media_Base": media["media_base"],
            "Canonical_CellLine": item["canon"] if is_endpoint else "",
            "Matched_DepMap_ModelID": item["mid"] if is_endpoint else "",
            "Resolved_Donor_Component": comp if is_endpoint else "",
        })
    return pd.DataFrame(rows), dict(comp_to_screens)


def _find_gene_col_idx(header: list[str]) -> int | None:
    """Locate the gene symbol column in a parsed worksheet header."""
    for idx, h in enumerate(header):
        hn = _norm_sep(h).lower()
        if hn in {"gene", "gene symbol", "symbol", "target", "target gene", "hgnc symbol", "official symbol"}:
            return idx
    for idx, h in enumerate(header):
        hn = _norm_sep(h).lower()
        if "gene" in hn and not any(bad in hn for bad in ("id", "type", "group", "pathway")):
            return idx
    return None


def extract_crispr_tables_from_xlsx(xlsx_path: str | Path) -> list[dict]:
    """Parse an arbitrary OpenXML .xlsx workbook into clean gene-level screen DataFrames.

    Automatically detects the true header row (0..6), unfolds horizontal banner multi-headers
    when row (hdr-1) has >= 2 column group spans, propagates worksheet name into column context
    when informative, and keeps all candidate gene-level phenotype tables while preserving raw labels.
    """
    xlsx_path = Path(xlsx_path)
    tables: list[dict] = []
    for sname in list_sheets(xlsx_path):
        rows = read_sheet_rows(xlsx_path, sname)
        if len(rows) < 10:
            continue

        # Detect header row within first 6 rows
        hdr_row_idx = None
        gene_col_idx = None
        for r_idx in range(min(6, len(rows))):
            cand_hdr = [str(c).strip() if c is not None else "" for c in rows[r_idx]]
            gidx = _find_gene_col_idx(cand_hdr)
            non_empty = sum(1 for c in cand_hdr if c)
            if gidx is not None and non_empty >= 3:
                hdr_row_idx = r_idx
                gene_col_idx = gidx
                break
        if hdr_row_idx is None or gene_col_idx is None:
            continue

        raw_hdr = [str(c).strip() if c is not None else "" for c in rows[hdr_row_idx]]
        # Check for preceding merged group banner row (only if >= 2 distinct non-empty data cells)
        banner_filled = [""] * len(raw_hdr)
        if hdr_row_idx >= 1:
            prev = rows[hdr_row_idx - 1]
            non_empty_data_banners = [
                (i, str(v).strip())
                for i, v in enumerate(prev)
                if i != gene_col_idx and v is not None and str(v).strip() and len(str(v).strip()) <= 60
            ]
            if len(non_empty_data_banners) >= 2:
                cur = ""
                for i in range(len(raw_hdr)):
                    if i < len(prev) and prev[i] is not None and str(prev[i]).strip():
                        cur = str(prev[i]).strip()
                    banner_filled[i] = cur

        # Construct preserved column headers (incorporating banner + sheet context when informative)
        sheet_has_info = bool(
            _detect_format_flags(sname)
            or any(len(tok) >= 3 and tok.upper() not in STOP_ALIAS_TOKENS for tok in re.split(r"[\s_-]+", sname))
        )
        col_names: list[str] = []
        raw_leaf_names: list[str] = []
        used_names: dict[str, int] = defaultdict(int)
        for i, leaf in enumerate(raw_hdr):
            leaf_clean = leaf if leaf else f"col_{i}"
            raw_leaf_names.append(leaf_clean)
            if i == gene_col_idx:
                cname = "Gene_Symbol"
            else:
                parts = []
                if sheet_has_info and sname.lower() not in {"sheet1", "sheet2", "summary", "data"}:
                    parts.append(sname)
                if banner_filled[i] and banner_filled[i].lower() not in leaf_clean.lower():
                    parts.append(banner_filled[i])
                parts.append(leaf_clean)
                cname = " :: ".join(parts)
            used_names[cname] += 1
            if used_names[cname] > 1:
                cname = f"{cname}__dup{used_names[cname]}"
            col_names.append(cname)

        data_rows = rows[hdr_row_idx + 1 :]
        padded = []
        width = len(col_names)
        for r in data_rows:
            arr = list(r[:width]) + [None] * max(0, width - len(r))
            padded.append(arr)
        df = pd.DataFrame(padded, columns=col_names).dropna(how="all").reset_index(drop=True)
        if len(df) < 10:
            continue

        # Check gene symbol cardinality & exclude pure sgRNA-oligo tables without aggregation
        genes = df["Gene_Symbol"].dropna().astype(str).str.strip()
        genes = genes[genes != ""]
        n_rows = len(genes)
        n_uniq_genes = int(genes.nunique())
        # Count numeric columns
        num_cols = []
        for c in col_names:
            if c == "Gene_Symbol":
                continue
            ser = pd.to_numeric(df[c], errors="coerce")
            if ser.notna().sum() >= max(10, int(0.4 * len(df))):
                df[c] = ser
                num_cols.append(c)
        if not num_cols:
            continue

        is_sgrna_row_level = any(re.match(r"^(sgrna|guide|sequence)", r_n, re.I) for r_n in raw_leaf_names) and n_rows > n_uniq_genes * 1.5
        tables.append({
            "sheet_name": sname,
            "header_row": hdr_row_idx,
            "gene_col_raw": raw_hdr[gene_col_idx],
            "raw_headers": raw_leaf_names,
            "n_rows": int(len(df)),
            "n_unique_genes": n_uniq_genes,
            "is_sgrna_level": bool(is_sgrna_row_level),
            "numeric_columns": num_cols,
            "df": df,
        })
    return tables
