#!/usr/bin/env python3
"""
Parse the three raw-fastq directory trees (off-target, PCSK9, SFTPC),
join against the ENA run-info TSV for PRJNA1157587, and emit SQL
INSERT statements for the `sequencing_files` table.

Run this ON THE HPC where the folders + TSV actually live, e.g.:

    python3 build_sequencing_inserts.py \
        --off-target /home/em3g20/lnp/NGS_for_off_target_analysis \
        --pcsk9 /home/em3g20/lnp/NGS_for_in_vivo_PCSK9_editing \
        --sftpc /home/em3g20/lnp/NGS_for_in_vivo_SFTPC_editing \
        --ena-tsv /home/em3g20/lnp/PRJNA1157587_ena.tsv \
        --out /home/em3g20/lnp/inserts_sequencing_files.sql

Then load into sqlite:
    sqlite3 /home/em3g20/lnp/lnp.db < 001_add_sequencing_files.sql
    sqlite3 /home/em3g20/lnp/lnp.db < inserts_sequencing_files.sql
"""
import argparse
import csv
import re
import sqlite3
from pathlib import Path

# ---------------------------------------------------------------
# 1. Parse folder names into structured fields
# ---------------------------------------------------------------

OFFTARGET_RE = re.compile(
    r"^(?P<group>Editing|Neg Ctrl)_(?P<gene>AAVS1|EMX1)-(?P<site>S\d+)-(?P<rep>rep\d+)-"
    r"(?P<sitetype>ON|OFT(?P<oftnum>\d+))$"
)

PCSK9_SFTPC_RE = re.compile(
    r"^(?P<gene>PCSK9|SFTPC)_(?:(?P<negctrl>neg ctrl)_)?(?P<rep>rep\d+)-(?P<tissue>liver|lung)$"
)


def parse_offtarget(folder_name: str, sample_group: str):
    m = OFFTARGET_RE.match(folder_name)
    if not m:
        return None
    d = m.groupdict()
    return {
        "folder_name": folder_name,
        "sample_group": sample_group,
        "target_gene": d["gene"],
        "target_site_label": d["site"],
        "replicate": d["rep"],
        "tissue": None,
        "is_negative_control": d["group"] == "Neg Ctrl",
        "site_type": "ON" if d["sitetype"] == "ON" else "OFT",
        "off_target_index": int(d["oftnum"]) if d.get("oftnum") else None,
    }


def parse_pcsk9_sftpc(folder_name: str, sample_group: str):
    m = PCSK9_SFTPC_RE.match(folder_name)
    if not m:
        return None
    d = m.groupdict()
    return {
        "folder_name": folder_name,
        "sample_group": sample_group,
        "target_gene": d["gene"],
        "target_site_label": None,
        "replicate": d["rep"],
        "tissue": d["tissue"],
        "is_negative_control": bool(d["negctrl"]),
        "site_type": None,
        "off_target_index": None,
    }


def scan_dir(root: Path, sample_group: str, parser):
    rows = []
    if not root.exists():
        print(f"WARNING: {root} does not exist, skipping")
        return rows
    for sub in sorted(root.iterdir()):
        if not sub.is_dir():
            continue
        parsed = parser(sub.name, sample_group)
        if parsed is None:
            print(f"WARNING: could not parse folder name: {sub.name!r} — skipping, fix regex/add manually")
            continue
        fastqs = sorted(sub.glob("*.fastq.gz"))
        r1 = next((f for f in fastqs if "_R1_" in f.name), None)
        r2 = next((f for f in fastqs if "_R2_" in f.name), None)
        parsed["r1_path"] = str(r1) if r1 else None
        parsed["r2_path"] = str(r2) if r2 else None
        if r1 is None or r2 is None:
            print(f"WARNING: {sub} missing R1 or R2 — check manually (found: {[f.name for f in fastqs]})")
        rows.append(parsed)
    return rows


# ---------------------------------------------------------------
# 2. Load ENA run info and build a lookup for fuzzy join
# ---------------------------------------------------------------

def load_ena(tsv_path: Path):
    """
    library_name looks like: seq_PCSK9-liver-ctrl-5, seq_SFTPC-lung-edit-1,
    seq_AAVS1-2ctrl4, seq_AAVS1-2edit3, etc. Order/vocabulary differs from
    the folder names, so build a normalized key: (gene, tissue_or_none,
    ctrl_or_edit, rep_number) -> row.
    """
    ena_rows = []
    with open(tsv_path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            ena_rows.append(row)
    return ena_rows


def normalize_ena_library_name(lib_name: str):
    """
    Parse ENA library_name into a normalized dict for joining against folder-derived
    rows. Two families are recognized here (both have matching folders on disk):

    Family A (off-target dataset):
        seq_AAVS1-S1-edit-OFT3-2   seq_EMX1-S3-ctrl-ON-1
        -> gene, site (S1/S2/S3), status (edit/ctrl), site_type (OFT/ON),
           off_target_index, rep (trailing digit)

    Family C (in vivo PCSK9/SFTPC):
        seq_PCSK9-liver-ctrl-5    seq_SFTPC-lung-edit-1
        -> gene, tissue, status, rep

    NOTE: a third family exists (seq_AAVS1-1a1, seq_EMX1-2ctrl3, seq_CFTR-542a1,
    etc.) belonging to the Fig.4 in-vitro dataset (Geo-AAVS1-EMX1-CFTR-reorganized
    raw data / Final_NGS_analysis). No folder for this has been scanned yet, so
    it intentionally returns None here — extend once that rar is unpacked.
    """
    lib_name = lib_name.replace("seq_", "")

    # Family A: off-target dataset
    m = re.match(
        r"^(AAVS1|EMX1)-S(\d+)-(ctrl|edit)-(?:OFT(\d+)|ON)-(\d+)$", lib_name
    )
    if m:
        gene, site, status, oft_idx, repnum = m.groups()
        site_type = "OFT" if oft_idx else "ON"
        return {
            "family": "off_target",
            "gene": gene,
            "site": f"S{site}",
            "is_ctrl": status == "ctrl",
            "site_type": site_type,
            "off_target_index": int(oft_idx) if oft_idx else None,
            "rep": int(repnum),
        }

    # Family C: in vivo PCSK9 / SFTPC
    m = re.match(r"^(PCSK9|SFTPC)-(liver|lung)-(ctrl|edit)-(\d+)$", lib_name)
    if m:
        gene, tissue, status, repnum = m.groups()
        return {
            "family": "in_vivo",
            "gene": gene,
            "tissue": tissue,
            "is_ctrl": status == "ctrl",
            "rep": int(repnum),
        }

    # Family B: Fig.4 in-vitro dataset (AAVS1-1a1, EMX1-2ctrl3, CFTR-542a1, ...)
    # No matching folder scanned yet -> return None so these are cleanly counted
    # as "not yet joinable" rather than silently mismatched.
    m = re.match(r"^(AAVS1|EMX1)-(\d+)(a|b|c|d|ctrl)(\d+)$", lib_name)
    if m:
        return None
    m = re.match(r"^CFTR-(542|1282)(a|b|c|d|e|f|ctrl)(\d+)$", lib_name)
    if m:
        return None

    return None  # genuinely unmatched — will be flagged for manual review


def build_ena_lookup(ena_rows):
    """
    Returns (lookup, family_b_count, unmatched_names).
    lookup key differs by family:
      off_target: (gene, site, site_type, off_target_index, is_ctrl, rep)
      in_vivo:    (gene, tissue, is_ctrl, rep)
    """
    lookup = {}
    unmatched = []
    family_b_count = 0
    for row in ena_rows:
        lib = row["library_name"]
        parsed = normalize_ena_library_name(lib)
        if parsed is None:
            # distinguish "known but unhandled" family B from truly unknown
            if re.match(r"^seq_(AAVS1|EMX1)-\d+(a|b|c|d|ctrl)\d+$", lib) or re.match(
                r"^seq_CFTR-(542|1282)(a|b|c|d|e|f|ctrl)\d+$", lib
            ):
                family_b_count += 1
            else:
                unmatched.append(lib)
            continue

        if parsed["family"] == "off_target":
            key = (
                "off_target",
                parsed["gene"],
                parsed["site"],
                parsed["site_type"],
                parsed["off_target_index"],
                parsed["is_ctrl"],
                parsed["rep"],
            )
        else:  # in_vivo
            key = ("in_vivo", parsed["gene"], parsed["tissue"], parsed["is_ctrl"], parsed["rep"])
        lookup[key] = row

    print(f"NOTE: {family_b_count} ENA rows belong to Family B (Fig.4 in-vitro) — no folder scanned yet, skipped")
    if unmatched:
        print(f"WARNING: {len(unmatched)} ENA library_names matched NO known family: {unmatched[:10]}")
    return lookup


def match_row_to_ena(row, ena_lookup):
    rep_num = int(re.search(r"\d+", row["replicate"]).group()) if row["replicate"] else None
    if row["sample_group"] == "off_target":
        key = (
            "off_target",
            row["target_gene"],
            row["target_site_label"],
            row["site_type"],
            row["off_target_index"],
            row["is_negative_control"],
            rep_num,
        )
    else:  # pcsk9_in_vivo / sftpc_in_vivo
        key = ("in_vivo", row["target_gene"], row["tissue"], row["is_negative_control"], rep_num)
    return ena_lookup.get(key)


# ---------------------------------------------------------------
# 3. Emit SQL
# ---------------------------------------------------------------

def sql_escape(val):
    if val is None:
        return "NULL"
    if isinstance(val, bool):
        return "1" if val else "0"
    if isinstance(val, (int, float)):
        return str(val)
    return "'" + str(val).replace("'", "''") + "'"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--off-target", type=Path, required=True)
    ap.add_argument("--pcsk9", type=Path, required=True)
    ap.add_argument("--sftpc", type=Path, required=True)
    ap.add_argument("--ena-tsv", type=Path, required=True)
    ap.add_argument("--dataset-id", default="chen2024_geocas9_lnp")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    rows = []
    rows += scan_dir(args.off_target, "off_target", parse_offtarget)
    rows += scan_dir(args.pcsk9, "pcsk9_in_vivo", parse_pcsk9_sftpc)
    rows += scan_dir(args.sftpc, "sftpc_in_vivo", parse_pcsk9_sftpc)

    ena_rows = load_ena(args.ena_tsv)
    ena_lookup = build_ena_lookup(ena_rows)

    matched, unmatched = 0, 0
    statements = []
    for row in rows:
        ena_match = match_row_to_ena(row, ena_lookup)
        if ena_match:
            matched += 1
            row["sra_run_accession"] = ena_match["run_accession"]
            row["sra_experiment_accession"] = ena_match["experiment_accession"]
            row["library_name"] = ena_match["library_name"]
            row["read_count"] = ena_match.get("read_count") or None
            row["base_count"] = ena_match.get("base_count") or None
        else:
            unmatched += 1
            row["sra_run_accession"] = None
            row["sra_experiment_accession"] = None
            row["library_name"] = None
            row["read_count"] = None
            row["base_count"] = None
            row.setdefault("notes", None)
            row["notes"] = "NO ENA MATCH — verify manually"

        row["source_dataset"] = args.dataset_id

        cols = [
            "source_dataset", "folder_name", "sample_group", "target_gene",
            "target_site_label", "replicate", "tissue", "is_negative_control",
            "site_type", "off_target_index", "r1_path", "r2_path",
            "sra_run_accession", "sra_experiment_accession", "library_name",
            "read_count", "base_count", "notes",
        ]
        vals = [sql_escape(row.get(c)) for c in cols]
        statements.append(
            f"INSERT INTO sequencing_files ({', '.join(cols)}) VALUES ({', '.join(vals)});"
        )

    args.out.write_text("\n".join(statements) + "\n")
    print(f"Wrote {len(statements)} INSERT statements to {args.out}")
    print(f"ENA match rate: {matched} matched / {unmatched} unmatched")
    if unmatched:
        print("Rows without an ENA match still get inserted, flagged in `notes`. Review before trusting SRA linkage.")


if __name__ == "__main__":
    main()