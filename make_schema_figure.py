#!/usr/bin/env python3
"""
make_schema_figure.py

Renders an entity-relationship diagram of the unified LNP database for the
data-descriptor paper. Introspects the live SQLite file (table list, columns,
row counts, and declared foreign keys via PRAGMA foreign_key_list) so the
figure can never drift from the actual database, then emits Graphviz DOT and
renders PNG + PDF + SVG with `dot`.

Design:
  - One record-shaped node per table: a header row (table name + live row
    count) above a list of the columns that matter for the schema (primary
    key, foreign keys, and the handful of payload columns a reader needs to
    see what the table stores). Wide feature/measurement columns are summarised
    as "... N more columns".
  - Nodes are grouped and tinted by domain (provenance / chemistry /
    formulation / assay / structure & reagents).
  - Three edge styles:
      * solid dark  = structural backbone (lipid -> formulation ->
        measurement / experiment, plus per-lipid and per-formulation
        satellite tables)
      * solid grey  = publication links
      * dotted grey = source_dataset provenance tag (every table carries one;
        drawn with constraint=false so it doesn't distort the layout)

Usage:
    python make_schema_figure.py /scratch/em3g20/lnp_data/lnp.db \
        --outdir /iridisfs/home/em3g20/lnp/figures
"""

import argparse
import html
import shutil
import sqlite3
import subprocess
from pathlib import Path

# palette (matches make_paper_figures.py)
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_SOFT = "#52514e"
GREY = "#898781"
LINE = "#c3c2b7"
BLUE = "#2a78d6"
ORANGE = "#eb6834"

DOMAIN_FILL = {
    "provenance": "#fdece3",   # pale orange
    "chemistry": "#e7f0fb",    # pale blue
    "formulation": "#dbe8fa",  # slightly stronger blue
    "assay": "#e6f2e6",        # pale green
    "structure": "#efeef0",    # pale grey
}
# font sizes -- deliberately large: this figure gets shrunk to fit a page
# column in the paper, so text needs to survive that downscaling
TITLE_SIZE = 40
SUBTITLE_SIZE = 20
HEADER_NAME_SIZE = 22
HEADER_COUNT_SIZE = 16
COLUMN_SIZE = 18
TAG_SIZE = 15
MORE_SIZE = 16
LEGEND_TITLE_SIZE = 24
LEGEND_TEXT_SIZE = 17

DOMAIN_LABEL = {
    "provenance": "Provenance",
    "chemistry": "Lipid chemistry",
    "formulation": "Formulations",
    "assay": "Characterisation & bioactivity",
    "structure": "Structure, reagents & splits",
}

DOMAIN_BORDER = {
    "provenance": ORANGE,
    "chemistry": BLUE,
    "formulation": BLUE,
    "assay": "#3a913a",
    "structure": GREY,
}

# which tables belong to which domain, and which columns to show for each.
# order here also drives cluster grouping in the diagram.
TABLES = {
    "provenance": {
        "source_datasets": ["dataset_id", "dataset_name", "source_url", "n_records"],
        "publications": ["publication_id", "doi", "title", "journal", "year"],
    },
    "chemistry": {
        "lipids": ["lipid_id", "canonical_smiles", "inchi_key", "lipid_class",
                   "common_name", "molecular_weight", "logp", "tpsa", "source_dataset"],
        "lipid_structure_files": ["file_id", "lipid_id", "formulation_id", "file_type",
                                  "generated_by", "source_dataset"],
        "lipid_descriptors_agile": ["lipid_id", "expt_hela", "expt_raw", "descriptors_json"],
        "swisslipids_crossref": ["lipid_id", "swisslipids_id", "match_type"],
    },
    "formulation": {
        "formulations": ["formulation_id", "ionizable_lipid_id", "helper_lipid_id",
                         "peg_lipid_id", "sterol_lipid_id", "fifth_component_lipid_id",
                         "publication_id", "ionizable_mol_pct", "peg_mol_pct",
                         "mixing_method", "source_dataset"],
        "formulation_reagents": ["reagent_id", "formulation_id", "lipid_id", "phase",
                                 "reagent_name", "concentration_mM", "source_dataset"],
        "formulation_crossref": ["formulation_id_a", "formulation_id_b", "match_confidence"],
    },
    "assay": {
        "physicochemical_measurements": ["measurement_id", "formulation_id", "size_nm",
                                         "pdi", "zeta_potential_mv",
                                         "encapsulation_efficiency_pct", "is_synthetic",
                                         "source_dataset"],
        "experiments": ["experiment_id", "formulation_id", "publication_id", "cargo_type",
                        "cargo_class", "target_gene", "model_type", "delivery_target",
                        "value_name", "value", "source_dataset"],
        "benchmark_splits": ["experiment_id", "task", "label", "split"],
    },
    "structure": {
        "saxs_datasets": ["saxs_dataset_id", "formulation_id", "experiment_type"],
        "saxs_measurements": ["saxs_dataset_id", "sample_name", "q", "intensity", "error"],
        "sgrna_sequences": ["sgrna_id", "target_sequence", "pam", "target_gene",
                            "publication_id", "source_dataset"],
        "pcr_primers": ["primer_id", "primer_name", "forward_primer", "reverse_primer",
                        "purpose", "publication_id", "source_dataset"],
        "sra_runs": ["run_accession", "bioproject_accession", "read_count",
                     "publication_id", "source_dataset"],
        "sra_run_experiment_link": ["run_accession", "experiment_id"],
    },
}

DOMAIN_OF = {t: dom for dom, tbls in TABLES.items() for t in tbls}


def introspect(db_path):
    conn = sqlite3.connect(db_path)
    c = conn.cursor()
    counts, cols, pks, fks = {}, {}, {}, {}
    for t in DOMAIN_OF:
        counts[t] = c.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]
        info = c.execute(f"PRAGMA table_info({t})").fetchall()
        cols[t] = [r[1] for r in info]
        pks[t] = {r[1] for r in info if r[5]}  # r[5] = pk position (0 = not pk)
        fk_rows = c.execute(f"PRAGMA foreign_key_list({t})").fetchall()
        # (id, seq, table, from, to, on_update, on_delete, match)
        fks[t] = [(r[3], r[2], r[4]) for r in fk_rows]  # (from_col, ref_table, ref_col)
    conn.close()
    return counts, cols, pks, fks


def esc(s):
    return html.escape(str(s), quote=True)


def node_label(table, shown_cols, all_cols, count, pk_set, fk_from_cols, domain):
    border = DOMAIN_BORDER[domain]
    fill = DOMAIN_FILL[domain]
    rows = [
        f'<TR><TD BGCOLOR="{border}" ALIGN="LEFT">'
        f'<FONT COLOR="white" POINT-SIZE="{HEADER_NAME_SIZE}"><B>  {esc(table)}  </B></FONT>'
        f'<FONT COLOR="#f2f2f2" POINT-SIZE="{HEADER_COUNT_SIZE}">  n={count:,}  </FONT></TD></TR>'
    ]
    for col in shown_cols:
        tags = []
        if col in pk_set:
            tags.append("PK")
        if col in fk_from_cols:
            tags.append("FK")
        tag_txt = (
            f'  <FONT COLOR="{INK_SOFT}" POINT-SIZE="{TAG_SIZE}">{" ".join(tags)}</FONT>'
            if tags else ""
        )
        style_open, style_close = ("<B>", "</B>") if "PK" in tags else ("", "")
        rows.append(
            f'<TR><TD ALIGN="LEFT" PORT="{esc(col)}">'
            f'<FONT POINT-SIZE="{COLUMN_SIZE}">{style_open}{esc(col)}{style_close}</FONT>{tag_txt}</TD></TR>'
        )
    extra = len(all_cols) - len(shown_cols)
    if extra > 0:
        rows.append(
            f'<TR><TD ALIGN="LEFT"><FONT COLOR="{GREY}" POINT-SIZE="{MORE_SIZE}">'
            f'&#8230; {extra} more column{"s" if extra != 1 else ""}</FONT></TD></TR>'
        )
    table_html = (
        f'<TABLE BORDER="2" COLOR="{border}" CELLBORDER="0" CELLSPACING="0" '
        f'CELLPADDING="5" BGCOLOR="{fill}">' + "".join(rows) + "</TABLE>"
    )
    return f"<{table_html}>"


def legend_label():
    """A standalone key, rendered as its own boxed table node instead of a
    caption sentence, so it reads at the same size as the diagram itself."""
    def row(swatch, text):
        return f'<TR><TD ALIGN="CENTER">{swatch}</TD><TD ALIGN="LEFT"><FONT POINT-SIZE="{LEGEND_TEXT_SIZE}">{text}</FONT></TD></TR>'

    def line_swatch(color):
        return (f'<TABLE BORDER="0" CELLBORDER="0" CELLSPACING="0"><TR>'
                f'<TD WIDTH="34" HEIGHT="4" BGCOLOR="{color}"></TD></TR></TABLE>')

    def dashed_swatch(color):
        # HTML-table TDs can't take a dashed border/fill style directly, so
        # a dotted line is faked with a row of small squares spaced apart
        cells = "".join(f'<TD WIDTH="5" HEIGHT="5" BGCOLOR="{color}"></TD>' for _ in range(6))
        return f'<TABLE BORDER="0" CELLBORDER="0" CELLSPACING="3"><TR>{cells}</TR></TABLE>'

    def color_swatch(color):
        return (f'<TABLE BORDER="1" COLOR="{color}" CELLBORDER="0" CELLSPACING="0">'
                f'<TR><TD WIDTH="20" HEIGHT="16" BGCOLOR="{color}"></TD></TR></TABLE>')

    rows = [
        f'<TR><TD COLSPAN="2" BGCOLOR="{INK}" ALIGN="LEFT">'
        f'<FONT COLOR="white" POINT-SIZE="{LEGEND_TITLE_SIZE}"><B>  Legend  </B></FONT></TD></TR>',
        f'<TR><TD COLSPAN="2"><FONT POINT-SIZE="6">&nbsp;</FONT></TD></TR>',
        row('<FONT POINT-SIZE="{}"><B>PK</B></FONT>'.format(LEGEND_TEXT_SIZE), "primary key"),
        row('<FONT POINT-SIZE="{}"><B>FK</B></FONT>'.format(LEGEND_TEXT_SIZE), "foreign key"),
        row('<FONT POINT-SIZE="{}">n =</FONT>'.format(LEGEND_TEXT_SIZE), "live row count"),
        f'<TR><TD COLSPAN="2"><FONT POINT-SIZE="8">&nbsp;</FONT></TD></TR>',
        row(line_swatch(INK_SOFT), "structural backbone<BR ALIGN=\"LEFT\"/>(lipid &#8594; formulation &#8594; assay)"),
        row(line_swatch(GREY), "publication_id link"),
        row(dashed_swatch(LINE), "source_dataset provenance tag<BR ALIGN=\"LEFT\"/>(carried by every table)"),
        f'<TR><TD COLSPAN="2"><FONT POINT-SIZE="8">&nbsp;</FONT></TD></TR>',
    ]
    for dom, label in DOMAIN_LABEL.items():
        rows.append(row(color_swatch(DOMAIN_BORDER[dom]), esc(label)))

    table_html = (
        f'<TABLE BORDER="2" COLOR="{INK_SOFT}" CELLBORDER="0" CELLSPACING="6" '
        f'CELLPADDING="4" BGCOLOR="{SURFACE}">' + "".join(rows) + "</TABLE>"
    )
    return f"<{table_html}>"


def build_dot(counts, cols, pks, fks):
    shown = {t: c for dom in TABLES for t, c in TABLES[dom].items()}
    fk_from = {t: {f[0] for f in fks[t]} for t in fks}

    L = []
    L.append("digraph lnp_schema {")
    L.append(f'  bgcolor="{SURFACE}";')
    L.append("  rankdir=LR;")
    L.append("  splines=spline;")
    L.append("  nodesep=0.45;")
    L.append("  ranksep=1.3;")
    L.append("  concentrate=false;")
    L.append('  fontname="Helvetica";')
    L.append(f'  node [shape=plaintext fontname="Helvetica" fontsize={COLUMN_SIZE} fontcolor="{INK}"];')
    L.append(f'  edge [color="{INK_SOFT}" fontname="Helvetica" fontsize=13 arrowsize=1.0 penwidth=1.8];')
    L.append(f'  label=<<FONT POINT-SIZE="{TITLE_SIZE}"><B>Unified LNP database &#8212; schema</B></FONT>'
             f'<BR/><FONT POINT-SIZE="{SUBTITLE_SIZE}" COLOR="{INK_SOFT}">'
             'Entity-relationship diagram, introspected live from the database &#8212; see legend for key</FONT>>')
    L.append("  labelloc=t;")

    # plain nodes, tinted by domain (no cluster boxes -- clustering forces a
    # diagonal staircase layout that wastes most of the canvas)
    for dom, tbls in TABLES.items():
        for t in tbls:
            lbl = node_label(t, shown[t], cols[t], counts[t], pks[t], fk_from[t], dom)
            L.append(f'  "{t}" [label={lbl}];')

    # legend as its own boxed node, not a caption sentence -- placed off to
    # the side (top of the right-most rank) rather than folded into the table grid
    L.append(f'  "legend" [label={legend_label()}];')

    # rank hints: keep the hub tables in one column, and the terminal
    # leaf tables (plus the legend) in another, so the graph reads
    # left-to-right, stays wide, and the legend sits to one side
    L.append('  {rank=same; "lipids"; "publications"; "source_datasets";}')
    L.append('  {rank=same; "benchmark_splits"; "saxs_measurements"; "sra_run_experiment_link"; "legend";}')

    # edge classes. Backbone and publication edges are written parent -> child
    # with dir=back so the arrowhead still lands on the *referenced* (parent)
    # table -- FK semantics preserved -- while layout rank flows left-to-right
    # from the hub tables (source_datasets / publications / lipids) outward to
    # formulations and then the assay tables.
    prov_edges, pub_edges, backbone_edges = [], [], []
    for t, flist in fks.items():
        for from_col, ref_table, ref_col in flist:
            if ref_table not in DOMAIN_OF:
                continue
            child = f'"{t}":"{from_col}"' if from_col in shown[t] else f'"{t}"'
            parent = f'"{ref_table}":"{ref_col}"' if ref_col in shown[ref_table] else f'"{ref_table}"'
            if ref_table == "source_datasets":
                prov_edges.append(f"  {child} -> {parent};")
            elif ref_table == "publications":
                pub_edges.append(f"  {parent} -> {child} [dir=back];")
            else:
                backbone_edges.append(f"  {parent} -> {child} [dir=back];")

    L.append(f'  edge [style=solid color="{INK_SOFT}" penwidth=1.4];')
    L.extend(sorted(set(backbone_edges)))
    L.append(f'  edge [style=solid color="{GREY}" penwidth=0.9];')
    L.extend(sorted(set(pub_edges)))
    L.append(f'  edge [style=dotted color="{LINE}" penwidth=0.8 constraint=false arrowsize=0.5];')
    L.extend(sorted(set(prov_edges)))

    L.append("}")
    return "\n".join(L)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("db_path")
    ap.add_argument("--outdir", default="figures")
    ap.add_argument("--name", default="fig0_database_schema")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    counts, cols, pks, fks = introspect(args.db_path)
    dot = build_dot(counts, cols, pks, fks)
    dot_path = outdir / f"{args.name}.dot"
    dot_path.write_text(dot)
    print(f"  wrote {dot_path}")

    dot_bin = shutil.which("dot")
    if not dot_bin:
        print("  graphviz 'dot' not found on PATH -- DOT written, render it elsewhere.")
        return
    for fmt in ("pdf", "png", "svg"):
        out = outdir / f"{args.name}.{fmt}"
        cmd = [dot_bin, f"-T{fmt}", str(dot_path), "-o", str(out)]
        if fmt == "png":
            cmd.insert(1, "-Gdpi=200")
        subprocess.run(cmd, check=True)
        print(f"  wrote {out}")


if __name__ == "__main__":
    main()
