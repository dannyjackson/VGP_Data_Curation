#!/usr/bin/env python3
"""
vgp_snapshot.py -- build a versioned snapshot of the VGP ordinal list and a
change report against the previous snapshot.

For every species in the sheet it resolves, via the NCBI Datasets CLI:
  * every GCA and GCF version of the main-haplotype assembly
  * the latest current GCA and latest current GCF
  * which GCA version the latest GCF was built from (paired accession)
and selects latest GCF (preferred) or latest GCA (fallback), flagging any case
where a GCA was released after the latest GCF.

Usage (on biowulf):
  source myconda; mamba activate ncbi_datasets
  python vgp_snapshot.py \
      --sheet "VGP Ordinal List - VGP Phase 1+.csv" \
      --outdir /data/VGP_Phase1_v2/reference_lists/snapshots \
      [--overrides overrides.tsv] [--api-key $NCBI_API_KEY]

  # offline / re-run from a saved NCBI report:
  python vgp_snapshot.py --sheet ... --outdir ... --ncbi-jsonl ncbi_reports.jsonl

Outputs in <outdir>/<YYYY-MM-DD>/:
  sheet.csv                     copy of the downloaded sheet (+ sheet.sha256)
  ncbi_reports.jsonl            raw Datasets output (reproducible re-runs)
  assembly_versions.tsv         every GCA/GCF version seen, one row each
  genome_versions.tsv           one row per species: latest GCA/GCF, selection, flags
  species_latest_accessions.csv Species,Accession_GCF,Accession_GCA (feeds download_vgp_array.sh)
  changes.tsv                   differences vs the most recent earlier snapshot
  to_download.csv               species_latest_accessions.csv rows that are new or changed
"""
import argparse, csv, datetime as dt, hashlib, json, os, re, shutil, subprocess, sys
from collections import defaultdict

# ---- sheet columns (matched case/whitespace-insensitively) ----
COL_SCI      = "Scientific Name"
COL_TAXID    = "NCBI taxon ID"
COL_ASM_ID   = "Assembly ID main haplotype"
COL_MAIN     = "Accession # for main haplotype"
COL_REFSEQ   = "RefSeq annotation main haplotype"
COL_OTHER    = "Accession #s other high-quality haplotypes"
COL_ALT      = "Accession #s alternate haplotypes"
COL_SEXCHR   = "Sex chromosomes main haploptype"
COL_ANNOT    = "Annotation status"
COL_LINEAGE  = "Lineage"
SHEET_COLS = [COL_LINEAGE, COL_TAXID, COL_ASM_ID, COL_MAIN, COL_REFSEQ, COL_OTHER, COL_ALT, COL_SEXCHR, COL_ANNOT]

LEVEL = {"Contig": 1, "Scaffold": 2, "Chromosome": 3, "Complete Genome": 4}
ACC_RE = re.compile(r"\b(GC[AF])_(\d{9})(?:\.(\d+))?")

def norm(s):
    return re.sub(r"\s+", " ", (s or "").strip()).lower()

def species_key(sci):
    s = sci.strip().replace(" ", "_")
    s = re.sub(r"[^A-Za-z0-9_]+", "_", s)
    return re.sub(r"_+", "_", s).strip("_")

def parse_accs(cell):
    """All GCA/GCF accessions in a cell -> list of (prefix, id, version|None)."""
    return [(p, i, int(v) if v else None) for p, i, v in ACC_RE.findall(cell or "")]

def read_sheet(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        r = csv.reader(f)
        header = next(r)
        idx = {norm(h): k for k, h in enumerate(header)}
        missing = [c for c in SHEET_COLS + [COL_SCI] if norm(c) not in idx]
        if missing:
            sys.exit(f"Sheet is missing expected columns: {missing}\nColumns: {header}")
        rows = []
        for line in r:
            get = lambda c: line[idx[norm(c)]].strip() if idx[norm(c)] < len(line) else ""
            if not get(COL_SCI):
                continue
            rows.append({c: get(c) for c in SHEET_COLS + [COL_SCI]})
        return rows

# ---- NCBI ----
def fetch_reports(accessions, out_jsonl, api_key=None):
    """One bulk Datasets call; returns list of report dicts and saves raw JSONL."""
    inp = out_jsonl + ".input.txt"
    with open(inp, "w") as f:
        f.write("\n".join(sorted(accessions)) + "\n")
    cmd = ["datasets", "summary", "genome", "accession", "--inputfile", inp,
           "--assembly-version", "all", "--as-json-lines"]
    if api_key:
        cmd += ["--api-key", api_key]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 and not res.stdout:
        sys.exit(f"datasets failed:\n{res.stderr}")
    if res.stderr.strip():
        print(res.stderr.strip(), file=sys.stderr)
    with open(out_jsonl, "w") as f:
        f.write(res.stdout)
    return load_jsonl(out_jsonl)

def load_jsonl(path):
    with open(path) as f:
        return [json.loads(l) for l in f if l.strip()]

def index_reports(reports):
    """(prefix,id) -> {version: info}"""
    lin = defaultdict(dict)
    for rep in reports:
        m = ACC_RE.match(rep.get("accession", ""))
        if not m or not m.group(3):
            continue
        ai = rep.get("assembly_info", {}) or {}
        pa = rep.get("paired_accession") or (ai.get("paired_assembly") or {}).get("accession", "")
        lin[(m.group(1), m.group(2))][int(m.group(3))] = {
            "accession": rep["accession"],
            "status": ai.get("assembly_status", ""),
            "release_date": ai.get("release_date", ""),
            "assembly_name": ai.get("assembly_name", ""),
            "assembly_level": ai.get("assembly_level", ""),
            "paired": pa,
            "annotation": (rep.get("annotation_info") or {}).get("name", ""),
            "annotation_date": (rep.get("annotation_info") or {}).get("release_date", ""),
        }
    return lin

def latest(versions):
    """Highest current version; else highest of any status. Returns (ver, info) or (None, {})."""
    if not versions:
        return None, {}
    cur = [v for v, i in versions.items() if i["status"] == "current"]
    v = max(cur) if cur else max(versions)
    return v, versions[v]

# ---- resolve one species ----
def resolve(row, lin, overrides):
    sp = species_key(row[COL_SCI])
    main = [a for a in parse_accs(row[COL_MAIN]) if a[0] == "GCA"] or parse_accs(row[COL_MAIN])
    sheet_rs = parse_accs(row[COL_REFSEQ])
    other_ids = {a[1] for a in parse_accs(row[COL_OTHER]) + parse_accs(row[COL_ALT])}
    flags, out = [], {"Species": sp}
    for c in SHEET_COLS:
        out["sheet:" + c] = row[c]

    if not main:
        flags.append("NO_GCA_IN_SHEET")
        out.update(latest_gca="", latest_gca_date="", latest_gcf="", latest_gcf_date="",
                   gcf_built_from="", selected="", selected_source="")
    else:
        _, mid, mver = main[0]
        gca_v, gca = latest(lin.get(("GCA", mid), {}))
        gcf_v, gcf = latest(lin.get(("GCF", mid), {}))
        if gca_v is None and gcf_v is None:
            flags.append("NOT_FOUND_IN_NCBI")
        if mver and gca_v and mver < gca_v:
            flags.append(f"SHEET_GCA_OUTDATED(sheet=.{mver},ncbi=.{gca_v})")
        if gca.get("status") and gca["status"] != "current":
            flags.append("GCA_NOT_CURRENT")
        if gcf.get("status") and gcf["status"] != "current":
            flags.append("GCF_NOT_CURRENT")

        # Is there a GCA newer than what the latest GCF was built from?
        if gcf_v and gca_v:
            pm = ACC_RE.match(gcf.get("paired", ""))
            built_from = int(pm.group(3)) if pm and pm.group(3) else None
            newer_by_version = built_from is not None and gca_v > built_from
            newer_by_date = bool(gca["release_date"] and gcf["release_date"]
                                 and gca["release_date"] > gcf["release_date"])
            if newer_by_version or newer_by_date:
                why = "version" if newer_by_version else "date"
                flags.append(f"GCA_NEWER_THAN_GCF(by_{why})")

        # Sheet's RefSeq column
        for p, rid, rver in sheet_rs:
            if p == "GCA":
                flags.append("GENBANK_ANNOTATION_ONLY")
            elif rid != mid:
                where = "OTHER_HAP" if rid in other_ids else "DIFFERENT_ASSEMBLY"
                flags.append(f"SHEET_REFSEQ_ON_{where}(GCF_{rid}.{rver})")
            elif rver and gcf_v and rver < gcf_v:
                flags.append(f"SHEET_GCF_OUTDATED(sheet=.{rver},ncbi=.{gcf_v})")

        # A RefSeq copy of an older, scaffold-level GCA is not wanted if a
        # chromosome-level GCA exists (Phase 1.1: Molossus, Myotis, Phascolarctos, ...)
        gcf_ok = bool(gcf_v) and gcf["status"] == "current"
        if gcf_ok and gca_v and LEVEL.get(gca.get("assembly_level"), 0) > LEVEL.get(gcf.get("assembly_level"), 0):
            flags.append(f"GCF_LOWER_LEVEL({gcf.get('assembly_level')}<{gca.get('assembly_level')})")
            gcf_ok = False
        sel, src = (gcf["accession"], "GCF") if gcf_ok else \
                   (gca.get("accession", ""), "GCA" if gca_v else "")
        out.update(latest_gca=gca.get("accession", ""), latest_gca_date=gca.get("release_date", ""),
                   latest_gcf=gcf.get("accession", ""), latest_gcf_date=gcf.get("release_date", ""),
                   gcf_built_from=gcf.get("paired", ""), selected=sel, selected_source=src)

    if sp in overrides:
        acc, why = overrides[sp]
        if acc in ("GCA", "GCF"):           # "always use the latest GCA/GCF"
            acc = out.get("latest_" + acc.lower(), "")
        else:                               # pinned accession: warn if NCBI has moved on
            m = ACC_RE.match(acc)
            if m and m.group(3):
                v, _ = latest(lin.get((m.group(1), m.group(2)), {}))
                if v and v > int(m.group(3)):
                    flags.append(f"OVERRIDE_OUTDATED(ncbi=.{v})")
        flags.append(f"OVERRIDE({why})")
        out.update(selected=acc, selected_source="override")
    out["flags"] = ";".join(flags)
    return out

# ---- snapshots / diff ----
FIELDS = ["Species"] + ["sheet:" + c for c in SHEET_COLS] + [
    "latest_gca", "latest_gca_date", "latest_gcf", "latest_gcf_date",
    "gcf_built_from", "selected", "selected_source", "flags"]

def write_tsv(path, rows, fields):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", extrasaction="ignore")
        w.writeheader(); w.writerows(rows)

def read_tsv(path):
    with open(path, newline="") as f:
        return {r["Species"]: r for r in csv.DictReader(f, delimiter="\t")}

def previous_snapshot(outdir, today):
    dirs = sorted(d for d in os.listdir(outdir)
                  if re.fullmatch(r"\d{4}-\d{2}-\d{2}", d) and d < today
                  and os.path.exists(os.path.join(outdir, d, "genome_versions.tsv")))
    return os.path.join(outdir, dirs[-1]) if dirs else None

def diff(prev, cur):
    out = []
    for sp in sorted(set(prev) | set(cur)):
        if sp not in prev:
            out.append(dict(Species=sp, change="SPECIES_ADDED", field="", old="", new=cur[sp]["selected"]))
            continue
        if sp not in cur:
            out.append(dict(Species=sp, change="SPECIES_REMOVED", field="", old=prev[sp]["selected"], new=""))
            continue
        for f in FIELDS[1:]:
            a, b = prev[sp].get(f, ""), cur[sp].get(f, "")
            if a == b:
                continue
            kind = ("SHEET_EDIT" if f.startswith("sheet:") else
                    "SELECTED_CHANGED" if f == "selected" else
                    "NEW_GCA_VERSION" if f == "latest_gca" else
                    "NEW_GCF_VERSION" if f == "latest_gcf" else
                    "FLAGS_CHANGED" if f == "flags" else
                    "GCF_SOURCE_CHANGED" if f == "gcf_built_from" else
                    "RELEASE_DATE_CHANGED" if f.endswith("_date") else "OTHER")
            out.append(dict(Species=sp, change=kind, field=f, old=a, new=b))
    return out

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--date", default=dt.date.today().isoformat())
    ap.add_argument("--overrides", help="TSV: Species<TAB>Accession|GCA|GCF<TAB>Reason")
    ap.add_argument("--ncbi-jsonl", help="use saved Datasets JSONL instead of querying NCBI")
    ap.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"))
    a = ap.parse_args()

    snap = os.path.join(a.outdir, a.date)
    os.makedirs(snap, exist_ok=True)
    shutil.copyfile(a.sheet, os.path.join(snap, "sheet.csv"))
    with open(a.sheet, "rb") as f, open(os.path.join(snap, "sheet.sha256"), "w") as g:
        g.write(hashlib.sha256(f.read()).hexdigest() + "\n")

    rows = read_sheet(a.sheet)
    overrides = {}
    if a.overrides:
        with open(a.overrides) as f:
            for l in f:
                if l.strip() and not l.startswith("#"):
                    sp, acc, *why = l.rstrip("\n").split("\t")
                    overrides[sp] = (acc, (why[0] if why else "").replace(";", ","))

    # every lineage id we need: GCA + GCF for the main hap and for the sheet's RefSeq column
    ids = set()
    for r in rows:
        for _, i, _ in parse_accs(r[COL_MAIN]) + parse_accs(r[COL_REFSEQ]):
            ids.add(i)
    query = {f"{p}_{i}.1" for i in ids for p in ("GCA", "GCF")}
    jsonl = os.path.join(snap, "ncbi_reports.jsonl")
    if a.ncbi_jsonl:
        if os.path.abspath(a.ncbi_jsonl) != os.path.abspath(jsonl):
            shutil.copyfile(a.ncbi_jsonl, jsonl)
        reports = load_jsonl(jsonl)
    else:
        reports = fetch_reports(query, jsonl, a.api_key)
    lin = index_reports(reports)

    # versioned list of every assembly seen
    av = [dict(lineage=f"{p}_{i}", version=v, **info)
          for (p, i), vs in sorted(lin.items()) for v, info in sorted(vs.items())]
    write_tsv(os.path.join(snap, "assembly_versions.tsv"), av,
              ["lineage", "version", "accession", "status", "release_date", "assembly_name",
               "assembly_level", "paired", "annotation", "annotation_date"])

    cur = [resolve(r, lin, overrides) for r in rows]
    write_tsv(os.path.join(snap, "genome_versions.tsv"), cur, FIELDS)
    with open(os.path.join(snap, "species_latest_accessions.csv"), "w") as f:
        f.write("Species,Accession_GCF,Accession_GCA\n")
        for r in cur:
            if r["selected_source"] == "override":
                gcf, gca = (r["selected"], "") if r["selected"].startswith("GCF") else ("", r["selected"])
            else:
                gcf, gca = r["latest_gcf"] if r["selected_source"] == "GCF" else "", r["latest_gca"]
            if gcf or gca:
                f.write(f"{r['Species']},{gcf},{gca}\n")

    prev = previous_snapshot(a.outdir, a.date)
    changes = diff(read_tsv(os.path.join(prev, "genome_versions.tsv")), {r["Species"]: r for r in cur}) if prev else \
              [dict(Species=r["Species"], change="SPECIES_ADDED", field="", old="", new=r["selected"]) for r in cur]
    write_tsv(os.path.join(snap, "changes.tsv"), changes, ["Species", "change", "field", "old", "new"])

    # incremental download list: same format, only species whose selection is new
    todo = {c["Species"] for c in changes if c["change"] in ("SPECIES_ADDED", "SELECTED_CHANGED")}
    with open(os.path.join(snap, "species_latest_accessions.csv")) as f, \
         open(os.path.join(snap, "to_download.csv"), "w") as g:
        for k, line in enumerate(f):
            if k == 0 or line.split(",", 1)[0] in todo:
                g.write(line)

    # summary
    from collections import Counter
    fc = Counter(f.split("(")[0] for r in cur for f in r["flags"].split(";") if f)
    print(f"Snapshot: {snap}  (previous: {prev or 'none'})")
    print(f"Species: {len(cur)}  selected GCF: {sum(r['selected_source']=='GCF' for r in cur)}  "
          f"GCA: {sum(r['selected_source']=='GCA' for r in cur)}  none: {sum(not r['selected'] for r in cur)}")
    for k, v in fc.most_common():
        print(f"  {v:5d}  {k}")
    print("Changes:", dict(Counter(c["change"] for c in changes)))

if __name__ == "__main__":
    main()
