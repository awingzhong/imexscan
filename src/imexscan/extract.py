"""Extract filamentous prophages for one genome: cluster marker genes,
split clusters at dif-like sites, pick attL/attR boundaries, write sequences."""

import csv
import glob
import os
from collections import defaultdict

from .dif import open_maybe_gz
from .markers import MARKER_KIND, INOVIRUS_SIGNAL, DJR_CAPSID, DJR_INT_SIGNAL, DJR_KINDS, gene_name

GAP = 10000
MAX_DIF_DIST = 20000
FLANK = 5000

SUMMARY_HEADER = ["strain", "prophage", "type", "is_IMEX", "contig", "start", "end", "length",
                  "boundary", "quality", "markers", "subtype",
                  "attL_S", "attL_E", "attL_type", "attL_seq",
                  "attR_S", "attR_E", "attR_type", "attR_seq",
                  "gene_S", "gene_S_start", "gene_S_end",
                  "gene_E", "gene_E_start", "gene_E_end"]

GENE_SPAN = {
    "inovirus": (("RstR", "RstA"), ("XafT", "Zot")),
    "dif-DJR": (("P16",), ("P15",)),
    "int-DJR": (("Repressor", "Excisionase"), ("Integrase", "endolysin")),
}


def read_fasta(path):
    seqs, cur, curid = {}, [], None
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if curid is not None:
                    seqs[curid] = "".join(cur)
                curid = line[1:].split()[0]
                cur = []
            else:
                cur.append(line.strip())
    if curid is not None:
        seqs[curid] = "".join(cur)
    return seqs


def load_dif(dif_dir, strain):
    path = os.path.join(dif_dir, f"{strain}.dif.csv")
    dif = defaultdict(list)
    if not os.path.exists(path):
        return dif
    with open(path) as fh:
        for row in csv.DictReader(fh):
            c = row["Sequence_ID"].split()[0]
            s, e, t = int(row["Start_Position"]), int(row["End_Position"]), row["Type_of_DIF-like_att"]
            dif[c].append((s, e, t, row["Match_Sequence"], row["Match_Type"]))
    for c in dif:
        dif[c].sort()
    return dif


def load_contig_map(fna):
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


def load_proteins(fna, prodigal_dir, stem):
    gff_path = os.path.join(prodigal_dir, f"{stem}.gff")
    cmap = load_contig_map(fna)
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
                    prot[pid] = (contig, start, end, strand)
    return prot


def load_markers(dom_dir, strain):
    marks = defaultdict(list)
    for f in glob.glob(os.path.join(dom_dir, f"{strain}.*.domtbl")):
        with open(f) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                cols = line.split()
                if len(cols) < 4:
                    continue
                marks[cols[0]].append(cols[3])
    return marks


def classify_cluster(genes, kinds, min_hallmark, include_int=False):
    if DJR_CAPSID in kinds:
        djr_genes = sum(1 for g in genes
                        if {MARKER_KIND.get(m, "unknown") for m in g[3]} & DJR_KINDS)
        if djr_genes < min_hallmark:
            return None
        if kinds & DJR_INT_SIGNAL:
            return "int-DJR" if include_int else None
        return "dif-DJR"
    n_inov = len(kinds & INOVIRUS_SIGNAL)
    return "inovirus" if n_inov >= min_hallmark else None


def classify_subtype(ptype, kinds):
    if ptype == "dif-DJR":
        return "dif-type DJR"
    if ptype == "int-DJR":
        return "int-type DJR"
    if "ctx" in kinds:
        return "CTX+"
    if "xaft" in kinds:
        return "CTX-I"
    if "g2p" in kinds or "g5p" in kinds:
        return "other inovirus"
    return "CTX-II"


def find_bounds(contig, core_start, core_end, dif):
    difs = dif.get(contig, [])
    left = [d for d in difs if d[0] <= core_start and d[2] == "full-length"] or \
           [d for d in difs if d[0] <= core_start]
    right = [d for d in difs if d[1] >= core_end and d[2] == "full-length"] or \
            [d for d in difs if d[1] >= core_end]
    attL = max(left, key=lambda d: d[0]) if left else None
    attR = min(right, key=lambda d: d[1]) if right else None
    l = attL[0] if attL else None
    r = attR[1] if attR else None
    if l is not None and core_start - l > MAX_DIF_DIST:
        l, attL = None, None
    if r is not None and r - core_end > MAX_DIF_DIST:
        r, attR = None, None
    if l is not None and r is not None:
        return l, r, "both", attL, attR
    if l is not None:
        return l, core_end + FLANK, "left", attL, None
    if r is not None:
        return core_start - FLANK, r, "right", None, attR
    return core_start - FLANK, core_end + FLANK, "none", None, None


ATT_FLANK = 3000
ATT_KMIN = 14
ATT_KMAX = 40
ATT_ARM = 130


def refine_att(site, difs, core_edge, side):
    """Pick the longest full-length dif match within one att-repeat arm."""
    if site[2] == "att-core":
        return site
    idx = 0 if side == "start" else 1
    pos = site[idx]
    cands = [d for d in difs if d[2] == "full-length"
             and (d[0] <= core_edge if side == "start" else d[1] >= core_edge)
             and abs(d[idx] - pos) <= ATT_ARM]
    if not cands:
        return site
    return max(cands, key=lambda d: (d[1] - d[0], -abs(d[idx] - pos)))


def find_att_core(seq, core_start, core_end):
    """Locate integrase-type attL/attR as a short direct repeat flanking the core.

    Integrase prophages (int-DJR) integrate via attP/attB recombination, which
    duplicates the att core into two direct repeats (attL/attR) bracketing the
    provirus. Returns (start, end, attL, attR) with attL/attR as
    (s, e, "att-core", seq), or None when no confident repeat is found.
    """
    L = len(seq)
    ls, le = max(0, core_start - 1 - ATT_FLANK), core_start - 1
    rs, re = core_end, min(L, core_end + ATT_FLANK)
    left, right = seq[ls:le], seq[rs:re]
    if not left or not right:
        return None
    best = None
    for k in range(ATT_KMAX, ATT_KMIN - 1, -1):
        right_pos = {}
        for j in range(len(right) - k + 1):
            right_pos.setdefault(right[j:j + k], j)
        for i in range(len(left) - k, -1, -1):
            j = right_pos.get(left[i:i + k])
            if j is None:
                continue
            left_gap = len(left) - (i + k)
            right_gap = j
            score = (k, -(left_gap + right_gap), -max(left_gap, right_gap))
            if best is None or score > best[0]:
                best = (score, k, ls + i, ls + i + k, rs + j, rs + j + k)
    if best is None:
        return None
    _, k, aLs, aLe, aRs, aRe = best
    att_seq = seq[aLs:aLe]
    attL = (aLs + 1, aLe, "att-core", att_seq)
    attR = (aRs + 1, aRe, "att-core", att_seq)
    return aLs + 1, aRe, attL, attR


def merge_dif_sites(difs, window=100, accessory=200):
    fwd = [d for d in difs if d[2] == "full-length" and d[4] == "Forward"]
    # RC full-length hits right next to a Forward core are inverted accessory
    # Xer sites inside the att region, not prophage junctions.
    sites = sorted(d for d in difs if d[2] == "full-length"
                   and (d[4] == "Forward"
                        or not any(abs(d[0] - f[0]) <= accessory for f in fwd)))
    for d in sorted(d for d in difs if d[2] != "full-length"):
        if not any(abs(s[0] - d[0]) <= window for s in sites):
            sites.append(d)
    return sorted(sites)


def split_by_difs(cl, sites):
    if len(sites) < 2:
        return [(cl, None, None)]
    pieces = []
    for i in range(len(sites) - 1):
        lo, hi = sites[i][0], sites[i + 1][1]
        sub = [g for g in cl if g[1] >= lo and g[0] <= hi]
        if sub:
            pieces.append((sub, sites[i], sites[i + 1]))
    pre = [g for g in cl if g[1] < sites[0][0]]
    if pre:
        pieces.append((pre, None, sites[0]))
    post = [g for g in cl if g[0] > sites[-1][1]]
    if post:
        pieces.append((post, sites[-1], None))
    pieces.sort(key=lambda p: min(g[0] for g in p[0]))
    return pieces if pieces else [(cl, None, None)]


def quality(length, boundary):
    if length < 5000:
        return "fragment"
    if boundary in ("left", "right", "none"):
        return "incomplete"
    return "complete"


def _gene_names(gene):
    return {gene_name(m) for m in gene[3]}


def _pick_gene(genes, names):
    for n in names:
        for g in genes:
            if n in _gene_names(g):
                return g
    return None


UNIT_ANCHORS = {"dif-DJR": ("P2",), "int-DJR": ("Integrase",)}


def _anchors(genes, names):
    return [g for g in genes if _gene_names(g) & set(names)]


def _unit_count(genes, ptype):
    if ptype == "inovirus":
        return max(1, min(len(_anchors(genes, ("Ace",))), len(_anchors(genes, ("Zot",)))))
    return max(1, len(_anchors(genes, UNIT_ANCHORS[ptype])))


def _best_gap(genes, left_end, right_start):
    names = {id(g): _gene_names(g) for g in genes}
    best = None
    for a, b in zip(genes, genes[1:]):
        if a[1] < left_end or b[0] > right_start:
            continue
        left = set().union(*(names[id(g)] for g in genes if g[0] <= a[0]))
        right = set().union(*(names[id(g)] for g in genes if g[0] >= b[0]))
        score = (len(left) + len(right), b[0] - a[1])
        if best is None or score > best[0]:
            best = (score, (a[1] + b[0]) // 2)
    return best[1] if best else (left_end + right_start) // 2


def split_units(genes, ptype):
    k = _unit_count(genes, ptype)
    if k < 2:
        return [(genes, None, None)]
    anchors = _anchors(genes, ("Ace",) if ptype == "inovirus" else UNIT_ANCHORS[ptype])
    anchors.sort(key=lambda g: g[0])
    k = min(k, len(anchors))
    if k < 2:
        return [(genes, None, None)]
    splits = sorted({_best_gap(genes, anchors[i][1], anchors[i + 1][0]) for i in range(k - 1)})
    units, lo = [], None
    for hi in splits + [None]:
        sub = [g for g in genes if g[0] >= (lo if lo is not None else -1)
               and (hi is None or g[0] < hi)]
        if sub:
            units.append((sub, lo, hi))
        lo = hi
    return units if len(units) >= 2 else [(genes, None, None)]


def unit_bounds(c, seq, cs, ce, ptype, dif, attL, attR):
    if attL is not None and attR is not None:
        return attL[0], attR[1], attL, attR
    if ptype == "int-DJR":
        found = find_att_core(seq, cs, ce)
        if found:
            return found
        return cs, ce, None, None
    start, end, _, aLs, aRs = find_bounds(c, cs, ce, dif)
    return start, end, aLs, aRs


def snap_intergenic(coord, genes, window=1000):
    """Move a split coordinate out of a CDS into a nearby intergenic gap."""
    if not any(s <= coord <= e for s, e, _ in genes):
        return coord
    best, best_key = coord, None
    for (_, e1, st1), (s2, _, st2) in zip(genes, genes[1:]):
        if e1 >= s2:
            continue
        mid = (e1 + s2) // 2
        dist = abs(mid - coord)
        if dist > window:
            continue
        key = (0 if st1 != st2 else 1, -(s2 - e1), dist)
        if best_key is None or key < best_key:
            best, best_key = mid, key
    return best


def extract_genome(stem, fna, prodigal_dir, dom_dir, dif_dir, results_root, min_hallmark, include_int=False):
    seqs = read_fasta(fna)
    dif = load_dif(dif_dir, stem)
    prot = load_proteins(fna, prodigal_dir, stem)
    marks = load_markers(dom_dir, stem)

    by_contig = defaultdict(list)
    for pid, mlist in marks.items():
        if pid in prot:
            c, s, e, st = prot[pid]
            by_contig[c].append((s, e, pid, mlist))
    gene_rows = defaultdict(list)
    for c, s, e, st in prot.values():
        gene_rows[c].append((s, e, st))
    for c in gene_rows:
        gene_rows[c].sort()

    prophages = []
    for c, genes in by_contig.items():
        genes.sort()
        clusters = [[genes[0]]]
        for g_ in genes[1:]:
            if g_[0] - clusters[-1][-1][1] <= GAP:
                clusters[-1].append(g_)
            else:
                clusters.append([g_])
        for cl in clusters:
            lo0, hi0 = cl[0][0] - 1000, cl[-1][1] + 1000
            nearby = [d for d in dif.get(c, []) if d[0] <= hi0 and d[1] >= lo0]
            sites = merge_dif_sites(nearby)
            pieces = split_by_difs(cl, sites)
            for sub, attL, attR in pieces:
                all_names = [m for g_ in sub for m in g_[3]]
                kinds = {MARKER_KIND.get(m, "unknown") for m in all_names}
                ptype = classify_cluster(sub, kinds, min_hallmark, include_int)
                if ptype is None:
                    continue
                units = split_units(sub, ptype)
                split = len(units) > 1
                for unit, lo, hi in units:
                    if split:
                        ukinds = {MARKER_KIND.get(m, "unknown") for g_ in unit for m in g_[3]}
                        uptype = classify_cluster(unit, ukinds, min_hallmark, include_int)
                        if uptype is None:
                            continue
                    else:
                        ukinds, uptype = kinds, ptype
                    subtype = classify_subtype(uptype, ukinds)
                    cs = min(g_[0] for g_ in unit)
                    ce = max(g_[1] for g_ in unit)
                    start, end, aLs, aRs = unit_bounds(
                        c, seqs.get(c, ""), cs, ce, uptype, dif,
                        attL if lo is None else None, attR if hi is None else None)
                    if lo is not None:
                        start, aLs = snap_intergenic(lo, gene_rows[c]), None
                    if hi is not None:
                        end, aRs = snap_intergenic(hi, gene_rows[c]), None
                    if aLs is not None:
                        aLs = refine_att(aLs, dif.get(c, []), cs, "start")
                        start = aLs[0]
                    if aRs is not None:
                        aRs = refine_att(aRs, dif.get(c, []), ce, "end")
                        end = aRs[1]
                    bc = "both" if aLs and aRs else "left" if aLs else "right" if aRs else "none"
                    start = max(1, start)
                    end = min(len(seqs.get(c, "")), end)
                    if end <= start:
                        continue
                    prophages.append((c, uptype, start, end, bc, unit, aLs, aRs, subtype))

    prophages.sort(key=lambda x: (x[0], x[2]))
    totals = defaultdict(int)
    for p in prophages:
        totals["inovirus" if p[1] == "inovirus" else "djr"] += 1
    rows = []
    cnt = defaultdict(int)
    for c, ptype, start, end, bc, cl, attL, attR, subtype in prophages:
        length = end - start + 1
        prefix = "inovirus" if ptype == "inovirus" else "djr"
        cnt[prefix] += 1
        suffix = "" if totals[prefix] == 1 else "abcdefghijklmnopqrstuvwxyz"[cnt[prefix] - 1]
        name = f"{prefix}{stem}{suffix}"
        q = quality(length, bc)
        seq = seqs[c][start - 1:end]
        out_sub = os.path.join(results_root, prefix)
        os.makedirs(out_sub, exist_ok=True)
        with open(os.path.join(out_sub, f"{name}.fasta"), "w") as fh:
            fh.write(f">{name} {c}:{start}-{end} len={length} type={ptype} boundary={bc} quality={q}\n")
            fh.write(seq + "\n")
        msum = ",".join(sorted({gene_name(m) for g_ in cl for m in g_[3]}))
        cl_sorted = sorted(cl, key=lambda g: g[0])
        start_names, end_names = GENE_SPAN.get(ptype, GENE_SPAN["inovirus"])
        gS = _pick_gene(cl, start_names) or cl_sorted[0]
        gE = _pick_gene(cl, end_names) or gS
        geneS = "/".join(sorted(_gene_names(gS)))
        geneE = "/".join(sorted(_gene_names(gE)))
        is_imex = "yes" if ptype != "int-DJR" else "no"
        aL = attL if attL else ("N/A", "N/A", "N/A", "N/A")
        aR = attR if attR else ("N/A", "N/A", "N/A", "N/A")
        rows.append([stem, name, ptype, is_imex, c, start, end, length, bc, q, msum, subtype,
                     aL[0], aL[1], aL[2], aL[3], aR[0], aR[1], aR[2], aR[3],
                     geneS, gS[0], gS[1], geneE, gE[0], gE[1]])
    return rows
