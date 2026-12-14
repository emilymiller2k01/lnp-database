#!/usr/bin/env python3
"""Single-file conformer store: one multi-record SDF plus a byte-offset index.

WHY
---
The project previously kept one `lipid_<id>.mol` file per lipid. At 619,026
files that was 37% of the Iridis scratch *inode* quota (1,655,697 of a
1,524,000 soft limit, grace expired) -- which is what made the filesystem
refuse writes even with 600 GB of space free. Space was never the constraint;
file count was.

LAYOUT
------
  conformers.sdf       concatenated V2000 MOL blocks, one record per lipid,
                       each record's title line set to "lipid_<id>", followed
                       by a `>  <lipid_id>` data field and the `$$$$`
                       delimiter. Uncompressed, so records stay seekable.
  conformers.sdf.idx   TSV: lipid_id, offset, mol_len, rec_len
                       offset/mol_len address the MOL block itself;
                       rec_len covers the whole SDF record including `$$$$`.

Two inodes instead of 619,026, and lookup stays O(1): seek to offset, read
mol_len bytes.

The record key is the lipid_id, which `lipid_structure_files` already carries,
so `local_path` just points at the SDF and no schema change is needed.

USE
---
    from conformer_store import ConformerStore
    store = ConformerStore()                 # honours $LNP_CONFORMER_SDF
    if 3130 in store:
        mol = store.mol(3130)                # RDKit Mol, or None if unparseable
        block = store.molblock(3130)         # raw MOL text

Build (heavy I/O over 619k files -- submit with sbatch, never on a login node):
    python3 conformer_store.py build --structures-dir DIR --out conformers.sdf
"""
from __future__ import annotations

import argparse
import os
import random
import sys
from pathlib import Path

DEFAULT_SDF = os.environ.get(
    "LNP_CONFORMER_SDF", "/scratch/em3g20/lnp_data/conformers.sdf"
)
_FNAME_PREFIX, _FNAME_SUFFIX = "lipid_", ".mol"
DELIM = b"$$$$\n"


def index_path(sdf_path) -> Path:
    return Path(str(sdf_path) + ".idx")


# --------------------------------------------------------------------- reading
class ConformerStore:
    """Random access to conformers in a consolidated SDF.

    The index is read once on first use (619k rows, ~20 MB of text, well under
    a second) and kept as a dict. The SDF itself is never read whole.
    """

    def __init__(self, sdf_path=None):
        self.sdf_path = Path(sdf_path or DEFAULT_SDF)
        self._idx = None
        self._fh = None

    # -- index ------------------------------------------------------------
    @property
    def index(self) -> dict:
        if self._idx is None:
            ip = index_path(self.sdf_path)
            if not ip.exists():
                raise FileNotFoundError(
                    "conformer index not found: {}\n"
                    "Build it with: python3 conformer_store.py build "
                    "--structures-dir <dir> --out {}".format(ip, self.sdf_path)
                )
            idx = {}
            with open(ip, "r") as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 3:
                        continue
                    lid, off, mlen = int(parts[0]), int(parts[1]), int(parts[2])
                    rlen = int(parts[3]) if len(parts) > 3 else mlen
                    idx[lid] = (off, mlen, rlen)
            self._idx = idx
        return self._idx

    def exists(self) -> bool:
        return self.sdf_path.exists() and index_path(self.sdf_path).exists()

    @property
    def ids(self) -> frozenset:
        return frozenset(self.index)

    def __contains__(self, lipid_id) -> bool:
        return int(lipid_id) in self.index

    def __len__(self) -> int:
        return len(self.index)

    # -- records ----------------------------------------------------------
    def _handle(self):
        if self._fh is None:
            self._fh = open(self.sdf_path, "rb")
        return self._fh

    def molblock(self, lipid_id):
        """Raw MOL block text for this lipid, or None if absent."""
        ent = self.index.get(int(lipid_id))
        if ent is None:
            return None
        off, mlen, _ = ent
        fh = self._handle()
        fh.seek(off)
        return fh.read(mlen).decode("utf-8", "replace")

    def record(self, lipid_id):
        """Whole SDF record including the data field and `$$$$`."""
        ent = self.index.get(int(lipid_id))
        if ent is None:
            return None
        off, _, rlen = ent
        fh = self._handle()
        fh.seek(off)
        return fh.read(rlen).decode("utf-8", "replace")

    def mol(self, lipid_id, remove_hs=False):
        """RDKit Mol with its conformer, or None."""
        from rdkit import Chem

        block = self.molblock(lipid_id)
        if block is None:
            return None
        return Chem.MolFromMolBlock(block, removeHs=remove_hs, sanitize=True)

    def close(self):
        if self._fh is not None:
            self._fh.close()
            self._fh = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def existing_ids(loose_dir=None, sdf_path=None, quiet=False):
    """Every lipid_id we already have a conformer for -- the resume question.

    The answer is the union of two places, because after consolidation the
    conformers live in the SDF while any run still in flight writes loose
    files into a staging directory. Callers that asked only "does
    lipid_<id>.mol exist?" would regenerate all 619k conformers once the
    directory is gone; this function is the single place that knows better.

    A missing directory or a missing store contributes nothing rather than
    raising, so this is safe to call before either exists.
    """
    ids = set()
    if loose_dir is not None:
        loose_dir = Path(loose_dir)
        if loose_dir.is_dir():
            with os.scandir(loose_dir) as it:
                for e in it:
                    lid = _lipid_id_from_name(e.name)
                    if lid is not None:
                        ids.add(lid)
            if not quiet:
                print("  {:,} loose .mol file(s) in {}".format(len(ids), loose_dir))
    store = ConformerStore(sdf_path)
    if store.exists():
        n_before = len(ids)
        ids |= set(store.index)
        if not quiet:
            print("  {:,} record(s) in {} ({:,} not already on disk)".format(
                len(store), store.sdf_path, len(ids) - n_before))
    elif not quiet:
        print("  no conformer store at {}".format(store.sdf_path))
    return ids


# --------------------------------------------------------------------- writing
def _lipid_id_from_name(name):
    if not (name.startswith(_FNAME_PREFIX) and name.endswith(_FNAME_SUFFIX)):
        return None
    try:
        return int(name[len(_FNAME_PREFIX):-len(_FNAME_SUFFIX)])
    except ValueError:
        return None


def _record_bytes(lipid_id, mol_text):
    """Build one SDF record. Returns (record_bytes, mol_block_len).

    The MOL block is preserved verbatim apart from the title line, which the
    generator left blank and which is set to `lipid_<id>` so a record is
    identifiable from the SDF alone.
    """
    body = mol_text.split("\n", 1)[1] if "\n" in mol_text else ""
    block = "lipid_{}\n{}".format(lipid_id, body)
    if not block.endswith("\n"):
        block += "\n"
    bb = block.encode("utf-8")
    tail = ">  <lipid_id>\n{}\n\n".format(lipid_id).encode("utf-8")
    return bb + tail + DELIM, len(bb)


def build(structures_dir, out_sdf, verify_sample=5000, verify_all=False,
          progress_every=50000, seed=42):
    """Concatenate every lipid_<id>.mol in structures_dir into one SDF.

    Reads the directory rather than the database, so files present on disk but
    never registered are still captured; the counts are reported either way.
    Writes <out_sdf> and <out_sdf>.idx. Never deletes anything.
    """
    structures_dir = Path(structures_dir)
    out_sdf = Path(out_sdf)
    if out_sdf.exists():
        sys.exit("refusing to overwrite existing {}".format(out_sdf))
    out_sdf.parent.mkdir(parents=True, exist_ok=True)

    print("scanning {} ...".format(structures_dir), flush=True)
    ids = []
    skipped_names = 0
    with os.scandir(structures_dir) as it:
        for e in it:
            lid = _lipid_id_from_name(e.name)
            if lid is None:
                skipped_names += 1
                continue
            ids.append(lid)
    ids.sort()
    print("found {:,} conformer files ({:,} names did not match "
          "lipid_<id>.mol)".format(len(ids), skipped_names), flush=True)
    if not ids:
        sys.exit("nothing to consolidate")

    entries = []
    n_read_fail = 0
    offset = 0
    tmp_sdf = Path(str(out_sdf) + ".partial")
    with open(tmp_sdf, "wb") as out:
        for n, lid in enumerate(ids, 1):
            src = structures_dir / "{}{}{}".format(_FNAME_PREFIX, lid, _FNAME_SUFFIX)
            try:
                text = src.read_text(errors="replace")
            except OSError as exc:
                print("  [read fail] {}: {}".format(src, exc))
                n_read_fail += 1
                continue
            rec, mlen = _record_bytes(lid, text)
            out.write(rec)
            entries.append((lid, offset, mlen, len(rec)))
            offset += len(rec)
            if progress_every and n % progress_every == 0:
                print("  {:,}/{:,} written ({:.2f} GB)".format(
                    n, len(ids), offset / 1e9), flush=True)
    tmp_sdf.rename(out_sdf)

    ip = index_path(out_sdf)
    with open(ip, "w") as fh:
        fh.write("# conformer index for {}\n".format(out_sdf.name))
        fh.write("# records\t{}\n".format(len(entries)))
        fh.write("# lipid_id\toffset\tmol_len\trec_len\n")
        for lid, off, mlen, rlen in entries:
            fh.write("{}\t{}\t{}\t{}\n".format(lid, off, mlen, rlen))

    size_gb = out_sdf.stat().st_size / 1e9
    print("\nwrote {}  ({:.2f} GB, {:,} records)".format(out_sdf, size_gb, len(entries)))
    print("wrote {}  ({:.1f} MB)".format(ip, ip.stat().st_size / 1e6))
    if n_read_fail:
        print("WARNING: {} source files could not be read".format(n_read_fail))

    ok = _verify(structures_dir, out_sdf, [e[0] for e in entries],
                 verify_sample, verify_all, seed)
    print("\n" + {True: "VERIFICATION PASSED",
                  False: "VERIFICATION FAILED",
                  None: "VERIFICATION SKIPPED (no RDKit) -- nothing was checked"}[ok])
    print("\nInode effect: {:,} files -> 2 (saves {:,} inodes once {} is "
          "removed).".format(len(ids), len(ids) - 2, structures_dir))
    print("The source directory has NOT been touched. Remove it only after "
          "reading the verification above.")
    return 0 if ok else 1   # a skipped verification (None) is NOT a pass


def _verify(structures_dir, out_sdf, ids, sample_n, verify_all, seed):
    """Re-read records from the store and compare against the source files."""
    try:
        from rdkit import Chem, RDLogger
        RDLogger.DisableLog("rdApp.*")
    except ImportError:
        print("\nRDKit unavailable: structural verification skipped.")
        return None

    store = ConformerStore(out_sdf)
    print("\nindex reloaded: {:,} records".format(len(store)))
    missing = [i for i in ids if i not in store]
    if missing:
        print("FAIL: {} written ids absent from the index (e.g. {})".format(
            len(missing), missing[:5]))
        return False

    if verify_all:
        targets = list(ids)
    else:
        targets = random.Random(seed).sample(list(ids), min(sample_n, len(ids)))
    print("structurally verifying {:,} records ({}) ...".format(
        len(targets), "all" if verify_all else "sample"), flush=True)

    bad = []
    for n, lid in enumerate(targets, 1):
        src = structures_dir / "{}{}{}".format(_FNAME_PREFIX, lid, _FNAME_SUFFIX)
        a = Chem.MolFromMolFile(str(src), removeHs=False, sanitize=False)
        b = Chem.MolFromMolBlock(store.molblock(lid), removeHs=False,
                                 sanitize=False)
        if a is None or b is None:
            # unparseable in BOTH is a faithful copy of a bad input, not a
            # consolidation error
            if (a is None) != (b is None):
                bad.append((lid, "parse mismatch"))
            continue
        if a.GetNumAtoms() != b.GetNumAtoms():
            bad.append((lid, "atom count {} != {}".format(
                a.GetNumAtoms(), b.GetNumAtoms())))
            continue
        ca, cb = a.GetConformer(), b.GetConformer()
        worst = 0.0
        for i in range(a.GetNumAtoms()):
            pa, pb = ca.GetAtomPosition(i), cb.GetAtomPosition(i)
            worst = max(worst, abs(pa.x - pb.x), abs(pa.y - pb.y),
                        abs(pa.z - pb.z))
        if worst > 1e-4:
            bad.append((lid, "coordinate drift {:.2e} A".format(worst)))
        if n % 20000 == 0:
            print("  {:,}/{:,}".format(n, len(targets)), flush=True)

    if bad:
        print("FAIL: {} record(s) differ from source:".format(len(bad)))
        for lid, why in bad[:20]:
            print("  lipid_{}: {}".format(lid, why))
        return False
    print("all {:,} verified records match their source file "
          "(atom counts and coordinates identical)".format(len(targets)))
    return True


def append(sdf_path, items, progress_every=1000):
    """Fold new conformers into an existing store.

    `items` is an iterable of (lipid_id, mol_text). Appends to the SDF and the
    index, so newly generated loose .mol files can be absorbed without
    rebuilding. Skips lipid_ids already present.
    """
    sdf_path = Path(sdf_path)
    store = ConformerStore(sdf_path)
    present = set(store.index) if store.exists() else set()
    offset = sdf_path.stat().st_size if sdf_path.exists() else 0
    added, skipped = 0, 0
    with open(sdf_path, "ab") as out, open(index_path(sdf_path), "a") as idx:
        for lid, text in items:
            lid = int(lid)
            if lid in present:
                skipped += 1
                continue
            rec, mlen = _record_bytes(lid, text)
            out.write(rec)
            idx.write("{}\t{}\t{}\t{}\n".format(lid, offset, mlen, len(rec)))
            offset += len(rec)
            present.add(lid)
            added += 1
            if progress_every and added % progress_every == 0:
                print("  appended {:,}".format(added), flush=True)
    print("appended {:,} record(s), skipped {:,} already present".format(
        added, skipped))
    return added


def append_from_dir(sdf_path, staging_dir, delete=False):
    """Absorb every lipid_<id>.mol in staging_dir into the store."""
    staging_dir = Path(staging_dir)
    paths = sorted(staging_dir.glob("{}*{}".format(_FNAME_PREFIX, _FNAME_SUFFIX)))
    print("{:,} staged file(s) in {}".format(len(paths), staging_dir))

    def gen():
        for p in paths:
            lid = _lipid_id_from_name(p.name)
            if lid is not None:
                yield lid, p.read_text(errors="replace")

    n = append(sdf_path, gen())
    if delete and n:
        store = ConformerStore(sdf_path)
        removed = 0
        for p in paths:
            lid = _lipid_id_from_name(p.name)
            if lid is not None and lid in store:
                p.unlink()
                removed += 1
        print("removed {:,} staged file(s) now held in the store".format(removed))
    return n


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    b = sub.add_parser("build", help="consolidate a directory of .mol files")
    b.add_argument("--structures-dir", required=True)
    b.add_argument("--out", default=DEFAULT_SDF)
    b.add_argument("--verify-sample", type=int, default=5000)
    b.add_argument("--verify-all", action="store_true")

    a = sub.add_parser("append", help="absorb staged .mol files into the store")
    a.add_argument("--staging-dir", required=True)
    a.add_argument("--sdf", default=DEFAULT_SDF)
    a.add_argument("--delete", action="store_true",
                   help="delete staged files once they are in the store")

    s = sub.add_parser("stat", help="report on an existing store")
    s.add_argument("--sdf", default=DEFAULT_SDF)
    s.add_argument("--lipid-id", type=int, help="print one record")

    args = ap.parse_args()
    if args.cmd == "build":
        return build(args.structures_dir, args.out,
                     verify_sample=args.verify_sample,
                     verify_all=args.verify_all)
    if args.cmd == "append":
        append_from_dir(args.sdf, args.staging_dir, delete=args.delete)
        return 0
    store = ConformerStore(args.sdf)
    if not store.exists():
        sys.exit("no store at {}".format(store.sdf_path))
    print("sdf   : {} ({:.2f} GB)".format(
        store.sdf_path, store.sdf_path.stat().st_size / 1e9))
    print("index : {}".format(index_path(store.sdf_path)))
    print("records: {:,}".format(len(store)))
    if args.lipid_id is not None:
        rec = store.record(args.lipid_id)
        print(rec if rec else "lipid_id {} not in store".format(args.lipid_id))
    return 0


if __name__ == "__main__":
    sys.exit(main())
