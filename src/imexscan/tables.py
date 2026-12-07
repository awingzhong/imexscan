"""Table-level steps: merge per-genome summaries, expand genes, extract pHVR."""

import csv
import os
from collections import defaultdict

from .dif import open_maybe_gz
from .extract import SUMMARY_HEADER
from .markers import gene_name

GENE_HEADER = ["Bac_Contig", "Prophage_Name", "Prophage_Type",
               "Gene_Start", "Gene_End", "Strand",
               "Hallmarks", "Gene_ID", "Protein_Sequences"]

PHVR_LYSIS = {"endolysin-P5", "endolysin-peptidase", "Lys-Holin3TM", "Lys-HolinGpk", "Lys-h6",
              "Lys-hypoHolin", "Lys-P6"}
PHVR_STRUCT = {"P2", "P9", "P12"}
PHVR_ANCHOR = {"dif-DJR": {"P15"}, "int-DJR": {"Integrase"}}


def _phvr_inovirus(genes):
    zot = [i for i, g in enumerate(genes) if g["_hs"] & {"Zot"}]
    xaft = [i for i, g in enumerate(genes) if g["_hs"] & {"XafT"}]
    if not zot or not xaft:
        return None
    i, j = min(((i, j) for i in zot for j in xaft),
               key=lambda p: abs(genes[p[0]]["Gene_Start"] - genes[p[1]]["Gene_Start"]))
    lo, hi = sorted((i, j))
    return [g for k, g in enumerate(genes)
            if lo < k < hi and not g["_hs"] & {"Zot", "XafT"}]


def _phvr_djr(genes, anchor_names):
    anchors = [i for i, g in enumerate(genes) if g["_hs"] & anchor_names]
    lyses = [i for i, g in enumerate(genes) if g["_hs"] & PHVR_LYSIS]
    n = len(genes)
    best, best_key = None, None
    for ia in anchors:
        for il in lyses:
            if ia == il:
                continue
            for a, b in ((ia, il), (il, ia)):
                arc = []
                k = (a + 1) % n
                while k != b:
                    arc.append(genes[k])
                    k = (k + 1) % n
                if not arc:
                    continue
                hs = [g["_hs"] for g in arc]
                key = (any(h & PHVR_STRUCT for h in hs),
                       any(h & PHVR_LYSIS for h in hs),
                       any(h & anchor_names for h in hs),
                       len(arc))
                if best_key is None or key < best_key:
                    best, best_key = arc, key
    return best


def merge_summary(rows, table_dir, prefix="imexscan"):
    out = os.path.join(table_dir, f"{prefix}_summary.tsv")
    with open(out, "w") as fh:
        fh.write("\t".join(SUMMARY_HEADER) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print(f"{prefix}_summary.tsv: {len(rows)} prophages")


def _contig_map(fna):
    cmap, i = {}, 0
    with open_maybe_gz(fna) as fh:
        for line in fh:
            if line.startswith(">"):
                i += 1
                hdr = line[1:].split()[0]
                cmap[str(i)] = hdr
                cmap[f"seq{i}"] = hdr
                cmap[f"sequence{i}"] = hdr
    return cmap


def _load_prodigal(strain, fna, prodigal_dir):
    gff_path = os.path.join(prodigal_dir, f"{strain}.gff")
    faa_path = os.path.join(prodigal_dir, f"{strain}.faa")
    cmap = _contig_map(fna) if fna and os.path.exists(fna) else {}
    prot = {}
    if os.path.exists(gff_path):
        with open(gff_path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                parts = line.split("\t")
                if len(parts) < 9 or parts[2] != "CDS":
                    continue
                contig = cmap.get(parts[0], parts[0])
                start, end = int(parts[3]), int(parts[4])
                strand = parts[6]
                attrs = dict(p.split("=", 1) for p in parts[8].split(";") if "=" in p)
                pid = attrs.get("ID", "")
                if pid:
                    prot[pid] = [contig, start, end, strand, ""]
    if os.path.exists(faa_path):
        curid, cur = None, []
        with open(faa_path) as fh:
            for line in fh:
                if line.startswith(">"):
                    if curid and curid in prot:
                        prot[curid][4] = "".join(cur)
                    curid = line[1:].split()[0]
                    cur = []
                else:
                    cur.append(line.strip())
            if curid and curid in prot:
                prot[curid][4] = "".join(cur)
    return prot


def _load_markers(strain, marker_index):
    marks = defaultdict(list)
    for f in marker_index.get(strain, []):
        with open(f) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                cols = line.split()
                if len(cols) < 4:
                    continue
                marks[cols[0]].append(cols[3])
    return marks


def expand_genes(table_dir, prodigal_dir, dom_dir, manifest, prefix="imexscan"):
    summary = os.path.join(table_dir, f"{prefix}_summary.tsv")
    out_tsv = os.path.join(table_dir, f"{prefix}_gene_annotation.tsv")

    marker_index = defaultdict(list)
    for f in os.listdir(dom_dir):
        if f.endswith(".domtbl"):
            marker_index[f.rsplit(".", 2)[0]].append(os.path.join(dom_dir, f))

    groups = defaultdict(list)
    with open(summary) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            groups[row["strain"]].append(row)

    out_rows, gene_map = [], {}
    for strain, rows in groups.items():
        fna = manifest.get(strain, "")
        prot = _load_prodigal(strain, fna, prodigal_dir)
        marks = _load_markers(strain, marker_index)

        for row in rows:
            name, ptype = row["prophage"], row["type"]
            contig, start, end = row["contig"], int(row["start"]), int(row["end"])
            genes = [(pid, v) for pid, v in prot.items()
                     if v[0] == contig and v[1] <= end and v[2] >= start]
            genes.sort(key=lambda pv: pv[1][1])
            for pid, (c, gs, ge, strand, seq) in genes:
                hs = sorted({gene_name(m) for m in marks.get(pid, [])})
                row_data = [contig, name, ptype,
                            gs, ge, "+" if strand in ("1", "+") else "-",
                            "/".join(hs), pid, seq]
                if pid in gene_map:
                    out_rows[gene_map[pid]] = row_data
                else:
                    gene_map[pid] = len(out_rows)
                    out_rows.append(row_data)

    with open(out_tsv, "w") as fh:
        fh.write("\t".join(GENE_HEADER) + "\n")
        for r in out_rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print(f"{prefix}_gene_annotation.tsv: {len(out_rows)} genes")


def _backfill_flag(path, col, yes_set, key="prophage"):
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fieldnames = list(reader.fieldnames)
        if col not in fieldnames:
            fieldnames.append(col)
        rows = []
        for r in reader:
            r[col] = "yes" if r[key] in yes_set else "no"
            rows.append(r)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _backfill_gene_phvr(gene_ann, hvr_accs):
    with open(gene_ann) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fieldnames = list(reader.fieldnames)
        if "in_pHVR" not in fieldnames:
            fieldnames.append("in_pHVR")
        rows = []
        for r in reader:
            r["in_pHVR"] = "yes" if r["Gene_ID"] in hvr_accs else "no"
            rows.append(r)
    with open(gene_ann, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def extract_phvr(table_dir, prefix="imexscan"):
    summary = os.path.join(table_dir, f"{prefix}_summary.tsv")
    gene_ann = os.path.join(table_dir, f"{prefix}_gene_annotation.tsv")
    out_faa = os.path.join(table_dir, f"{prefix}_pHVR.faa")

    by_pro = defaultdict(list)
    with open(gene_ann) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            g = dict(r)
            g["Gene_Start"] = int(g["Gene_Start"])
            g["Gene_End"] = int(g["Gene_End"])
            g["_hs"] = set(g["Hallmarks"].split("/")) if g["Hallmarks"] else set()
            by_pro[g["Prophage_Name"]].append(g)
    for pro in by_pro:
        by_pro[pro].sort(key=lambda g: g["Gene_Start"])

    hvr_accs, faa_rows, has_hvr = set(), [], set()
    for pro, genes in by_pro.items():
        ptype = genes[0].get("Prophage_Type", "inovirus")
        if ptype == "inovirus":
            hvrs = _phvr_inovirus(genes)
        elif ptype in PHVR_ANCHOR:
            hvrs = _phvr_djr(genes, PHVR_ANCHOR[ptype])
        else:
            hvrs = None
        if not hvrs:
            continue
        has_hvr.add(pro)
        for g in hvrs:
            hvr_accs.add(g["Gene_ID"])
            faa_rows.append((g["Gene_ID"], g["Protein_Sequences"]))

    with open(out_faa, "w") as fh:
        for acc, seq in faa_rows:
            fh.write(f">{acc}\n{seq}\n")
    _backfill_flag(summary, "has_pHVR", has_hvr)
    _backfill_gene_phvr(gene_ann, hvr_accs)

    print(f"{prefix}_pHVR.faa: {len(faa_rows)} proteins from {len(has_hvr)} prophages")


ANNOTATION_HEADER = ["VFDB", "CARD", "DefenseFinder"]
ANNOTATION_KEY = {"VFDB": "vfdb", "CARD": "card", "DefenseFinder": "defense"}


def annotate_phvr(gene_ann, ann_map):
    if not ann_map:
        return
    with open(gene_ann) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fieldnames = list(reader.fieldnames)
        for col in ANNOTATION_HEADER:
            if col not in fieldnames:
                fieldnames.append(col)
        rows = []
        for r in reader:
            ann = ann_map.get(r["Gene_ID"], {})
            for col in ANNOTATION_HEADER:
                r[col] = ann.get(ANNOTATION_KEY[col], "")
            rows.append(r)
    with open(gene_ann, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def detect_tandem_arrays(summary_path, out_tsv, gap=200):
    """Detect tandem arrays (adjacent prophages within `gap` bp) from a summary table."""
    by_contig = defaultdict(list)
    with open(summary_path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            by_contig[r["contig"]].append(r)

    arrays = []
    for contig in by_contig:
        gs = sorted(by_contig[contig], key=lambda r: int(r["start"]))
        run = []
        for r in gs:
            if run and int(r["start"]) - int(run[-1]["end"]) <= gap:
                run.append(r)
            else:
                if len(run) >= 2:
                    arrays.append(run)
                run = [r]
        if len(run) >= 2:
            arrays.append(run)

    arrays.sort(key=lambda a: -len(a))
    maxu = max((len(a) for a in arrays), default=0)
    header = ["Contig", "Tandem_Arrays", "#Units"] + [str(i) for i in range(1, maxu + 1)]
    out_rows = []
    for arr in arrays:
        lo, hi = arr[0]["start"], arr[-1]["end"]
        subs = [a.get("subtype") or a["type"] for a in arr]
        out_rows.append([f'{arr[0]["contig"]}_{lo}-{hi}', "&".join(subs), len(subs)] + subs)

    with open(out_tsv, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(header)
        w.writerows(out_rows)
    _backfill_flag(summary_path, "in_tandem", {a["prophage"] for arr in arrays for a in arr})
    print(f"{len(arrays)} tandem arrays -> {out_tsv}")
    return len(arrays)
