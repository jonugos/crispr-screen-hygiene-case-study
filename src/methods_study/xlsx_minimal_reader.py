"""Pure-Python OpenXML (.xlsx) sheet reader using exact cell coordinate letters."""

from __future__ import annotations

import io
import re
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd

NS_MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
NS_REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
CELL_COL_RE = re.compile(r"^([A-Z]+)")


def _col_letters_to_idx(col: str) -> int:
    idx = 0
    for ch in col:
        idx = idx * 26 + (ord(ch) - 64)
    return idx - 1


def _open_zip(source: str | Path | bytes) -> zipfile.ZipFile:
    if isinstance(source, (bytes, bytearray)):
        return zipfile.ZipFile(io.BytesIO(source))
    return zipfile.ZipFile(Path(source))


def _sheet_map(zf: zipfile.ZipFile) -> dict[str, str]:
    wb = ET.fromstring(zf.read("xl/workbook.xml"))
    rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
    rid_to_target = {}
    for rel in rels:
        rid = rel.attrib.get("Id")
        target = rel.attrib.get("Target", "").lstrip("/")
        if not target.startswith("xl/"):
            target = f"xl/{target}"
        if rid:
            rid_to_target[rid] = target

    mapping: dict[str, str] = {}
    for s in wb.findall(f".//{{{NS_MAIN}}}sheet"):
        name = s.attrib.get("name", "")
        rid = s.attrib.get(f"{{{NS_REL}}}id", "")
        if name and rid in rid_to_target:
            mapping[name] = rid_to_target[rid]
    return mapping


def list_sheets(source: str | Path | bytes) -> list[str]:
    """Return ordered worksheet names from an .xlsx file."""
    with _open_zip(source) as zf:
        return list(_sheet_map(zf).keys())


def _parse_shared_strings(zf: zipfile.ZipFile) -> list[str]:
    if "xl/sharedStrings.xml" not in zf.namelist():
        return []
    root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
    out: list[str] = []
    for si in root.findall(f"{{{NS_MAIN}}}si"):
        out.append("".join(t.text or "" for t in si.findall(f".//{{{NS_MAIN}}}t")))
    return out


def read_sheet_rows(source: str | Path | bytes, sheet_name: str) -> list[list]:
    """Read all rows of a named worksheet as aligned Python lists."""
    with _open_zip(source) as zf:
        smap = _sheet_map(zf)
        if sheet_name not in smap:
            raise KeyError(f"Sheet {sheet_name!r} not in {list(smap.keys())}")
        ss = _parse_shared_strings(zf)
        root = ET.fromstring(zf.read(smap[sheet_name]))

    parsed_rows: list[tuple[int, dict[int, object]]] = []
    max_col = 0
    for rw in root.findall(f".//{{{NS_MAIN}}}row"):
        rnum = int(rw.attrib.get("r", len(parsed_rows) + 1))
        row_dict: dict[int, object] = {}
        fallback_col = 0
        for c in rw.findall(f"{{{NS_MAIN}}}c"):
            ref = c.attrib.get("r", "")
            m = CELL_COL_RE.match(ref)
            cidx = _col_letters_to_idx(m.group(1)) if m else fallback_col
            fallback_col = cidx + 1
            max_col = max(max_col, cidx)

            ctype = c.attrib.get("t", "n")
            v_el = c.find(f"{{{NS_MAIN}}}v")
            is_el = c.find(f"{{{NS_MAIN}}}is")

            val: object = None
            if ctype == "s" and v_el is not None and v_el.text is not None:
                val = ss[int(v_el.text)]
            elif ctype == "inlineStr" and is_el is not None:
                val = "".join(t.text or "" for t in is_el.findall(f".//{{{NS_MAIN}}}t"))
            elif ctype == "str" and v_el is not None:
                val = v_el.text
            elif ctype == "e":
                val = np.nan
            elif ctype == "b" and v_el is not None:
                val = bool(int(v_el.text))
            elif v_el is not None and v_el.text is not None:
                try:
                    val = float(v_el.text)
                except ValueError:
                    val = v_el.text
            row_dict[cidx] = val
        parsed_rows.append((rnum, row_dict))

    if not parsed_rows:
        return []
    width = max_col + 1
    out_rows: list[list] = []
    for _, rd in parsed_rows:
        arr = [None] * width
        for ci, val in rd.items():
            arr[ci] = val
        out_rows.append(arr)
    return out_rows


def read_sheet_df(
    source: str | Path | bytes,
    sheet_name: str,
    header_row: int = 0,
) -> pd.DataFrame:
    """Read an .xlsx worksheet into a DataFrame using the specified 0-based header row."""
    rows = read_sheet_rows(source, sheet_name)
    if header_row >= len(rows):
        return pd.DataFrame()
    raw_hdr = rows[header_row]
    cols = [str(c).strip() if c is not None and str(c).strip() != "" else f"col_{i}" for i, c in enumerate(raw_hdr)]
    data = rows[header_row + 1 :]
    df = pd.DataFrame(data, columns=cols)
    return df.dropna(how="all").reset_index(drop=True)
