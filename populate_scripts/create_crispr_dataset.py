"""
Extract LNP formulation codes from the Kim et al. 2025 Adv. Healthcare Mater.
supplementary material (Table S1) and parse them into a tidy CSV.

Update DOCX_PATH / PDF_PATH below to point at your local files, e.g.:
    DOCX_PATH = "/home/em3g20/lnp/adhm202403281-sup-0001-suppmat.docx"
    PDF_PATH  = "/home/em3g20/lnp/adhm202403281-sup-0002-tables1.pdf"
"""

import re
import csv
import docx
import pdfplumber

DOCX_PATH = "/home/em3g20/lnp/adhm202403281-sup-0001-suppmat.docx"
PDF_PATH  = "/home/em3g20/lnp/adhm202403281-sup-0002-tables1.pdf"
OUT_CSV   = "/home/em3g20/lnp/lnp_formulations.csv"

# ---------------------------------------------------------------------------
# 1. Lookup tables from Supplementary Table S1A (code -> component name)
# ---------------------------------------------------------------------------
LIPIDOID = {
    "1": "C13-113-3", "2": "C13-113-4", "3": "C13-112-3", "4": "C13-112-4",
    "5": "DOBAQ", "6": "DODMA", "7": "C12-200", "8": "MC3", "9": "ALC-0315",
    "10": "SM-102", "11": "BP-26127", "12": "DOTAP", "13": "DOTMA",
    "14": "L319", "15": "306Oi10", "16": "Lipid 215", "17": "TAP14",
    "18": "TAP16", "19": "TAP18",
}

HELPER_LIPID = {
    "A": "DOPE", "B": "DOPC", "C": "ALC-0159", "D": "POPC", "E": "4ME", "F": "DSPC",
}

PEG_LIPID = {
    "1": "C14-PEG MW 2K", "2": "C18-PEG MW 2K", "3": "Maleimide-PEG MW 2K",
    "4": "ALC-0159", "5": "C16-PEG MW 2K", "6": "DOPE-PEG-Amine MW 1K",
    "7": "DOPE-PEG-Amine MW 2K", "8": "DSPE-PEG-Biotin",
    "9": "DSPE-PEG-mannose MW 5K", "10": "DSPE-PEG-mannose MW 1M",
}

CARGO = {"p": "pAD123::INR7"}

# ---------------------------------------------------------------------------
# 2. Regex for the formulation code, based on the "Code explanation" figure:
#
#   p 1'12 A 1 - 10 - 30:20:10:1.5 - 3 (3)
#   |  |  |  | |  |     |            |   |
#   |  |  |  | |  |     |            |   +- plasmid weight (ug)
#   |  |  |  | |  |     |            +----- pH
#   |  |  |  | |  |     +------------------ mol% ratios
#   |  |  |  | |  +------------------------ cargo:ionizable-lipid wt ratio
#   |  |  |  | +--------------------------- PEG-lipid code
#   |  |  |  +----------------------------- helper lipid code (letter)
#   |  |  +-------------------------------- cationic lipid code (optional, after ')
#   |  +----------------------------------- ionizable lipid code
#   +-------------------------------------- cargo/plasmid ('p')
#
# When mol% has 4 values -> ionizable:cationic:helper:peg
# When mol% has 3 values -> ionizable:helper:peg  (no cationic lipid used)
# ---------------------------------------------------------------------------
CODE_RE = re.compile(
    r"^p(?P<ionizable>\d+)(?:'(?P<cationic>\d+))?"
    r"(?P<helper>[A-Z])(?P<peg>\d+)"
    r"-(?P<wt_ratio>\d+(?:\.\d+)?)"
    r"-(?P<molpct>[\d.:]+)"
    r"(?:-(?P<ph>\d+(?:\.\d+)?))?"   # pH segment is sometimes omitted
    r"\s*\((?P<plasmid_ug>\d+(?:\.\d+)?)\)$"  # allow stray space before "("
)


def parse_code(code: str) -> dict | None:
    m = CODE_RE.match(code.strip())
    if not m:
        return None
    d = m.groupdict()

    mol_values = [float(x) for x in d["molpct"].split(":")]
    if d["cationic"]:
        # ionizable : cationic : helper : peg
        keys = ["mol_ionizable", "mol_cationic", "mol_helper", "mol_peg"]
    else:
        # ionizable : helper : peg
        keys = ["mol_ionizable", "mol_helper", "mol_peg"]

    if len(mol_values) != len(keys):
        # ratio doesn't match expected count for this variant -> flag it
        mol_map = {f"mol_{i}": v for i, v in enumerate(mol_values)}
    else:
        mol_map = dict(zip(keys, mol_values))

    row = {
        "code": code,
        "cargo": CARGO.get("p", "p"),
        "ionizable_lipid_code": d["ionizable"],
        "ionizable_lipid_name": LIPIDOID.get(d["ionizable"], ""),
        "cationic_lipid_code": d["cationic"] or "",
        "cationic_lipid_name": LIPIDOID.get(d["cationic"], "") if d["cationic"] else "",
        "helper_lipid_code": d["helper"],
        "helper_lipid_name": HELPER_LIPID.get(d["helper"], ""),
        "peg_lipid_code": d["peg"],
        "peg_lipid_name": PEG_LIPID.get(d["peg"], ""),
        "cargo_to_ionizable_wt_ratio": d["wt_ratio"],
        "mol_percent_raw": d["molpct"],
        "pH": d["ph"],
        "plasmid_ug": d["plasmid_ug"],
    }
    row.update(mol_map)
    return row


# ---------------------------------------------------------------------------
# 3. Pull every formulation code out of the docx (table cells + body text)
# ---------------------------------------------------------------------------
def extract_codes_from_docx(path: str) -> list[str]:
    d = docx.Document(path)
    codes = []

    # table cells
    for table in d.tables:
        for row in table.rows:
            for cell in row.cells:
                text = cell.text.strip()
                if text.startswith("p") and re.search(r"\(\d", text):
                    codes.append(text)

    # paragraphs (in case codes appear outside tables, e.g. wrapped from an image caption)
    for para in d.paragraphs:
        text = para.text.strip()
        if text.startswith("p") and re.search(r"\(\d", text):
            codes.append(text)

    return codes


# ---------------------------------------------------------------------------
# 4. Same idea for the PDF (Table S1 as a PDF) using pdfplumber's table extractor
# ---------------------------------------------------------------------------
def extract_codes_from_pdf(path: str) -> list[str]:
    codes = []
    with pdfplumber.open(path) as pdf:
        for page in pdf.pages:
            # try structured tables first
            for table in page.extract_tables() or []:
                for row in table:
                    for cell in row:
                        if cell and cell.strip().startswith("p") and re.search(r"\(\d", cell):
                            codes.append(cell.strip())
            # fall back to raw text (codes are often just newline-separated lists)
            text = page.extract_text() or ""
            for line in text.splitlines():
                line = line.strip()
                if line.startswith("p") and re.search(r"\(\d", line):
                    codes.append(line)
    return codes


def main():
    all_codes = []
    all_codes += extract_codes_from_docx(DOCX_PATH)
    all_codes += extract_codes_from_pdf(PDF_PATH)

    # de-duplicate while keeping order
    seen = set()
    unique_codes = []
    for c in all_codes:
        if c not in seen:
            seen.add(c)
            unique_codes.append(c)

    rows, unparsed = [], []
    for c in unique_codes:
        parsed = parse_code(c)
        if parsed:
            rows.append(parsed)
        else:
            unparsed.append(c)

    fieldnames = [
        "code", "cargo",
        "ionizable_lipid_code", "ionizable_lipid_name",
        "cationic_lipid_code", "cationic_lipid_name",
        "helper_lipid_code", "helper_lipid_name",
        "peg_lipid_code", "peg_lipid_name",
        "cargo_to_ionizable_wt_ratio",
        "mol_ionizable", "mol_cationic", "mol_helper", "mol_peg",
        "mol_percent_raw", "pH", "plasmid_ug",
    ]

    with open(OUT_CSV, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for r in rows:
            writer.writerow(r)

    print(f"Parsed {len(rows)} formulations -> {OUT_CSV}")
    if unparsed:
        print(f"{len(unparsed)} codes did not match the expected pattern, e.g.:")
        for c in unparsed[:10]:
            print("  ", c)


if __name__ == "__main__":
    main()