"""End-to-end orchestration: prodigal -> dif scan + hmmsearch -> extraction -> tables."""

import datetime
import glob
import gzip
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed

from . import __version__
from . import annotation as annotation_mod
from . import dif as dif_mod
from . import extract as extract_mod
from . import tables as tables_mod

GENOME_EXTS = (".fa", ".fasta", ".fna")
_HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_HMM_DIRS = [
    os.path.join(_HERE, "data", "Vibrio_Inovirus"),
    os.path.join(_HERE, "data", "Vibrio_DJR"),
]
PRODIGAL_ATTEMPTS = 3


def find_genomes(genome_dir):
    found = []
    for f in sorted(os.listdir(genome_dir)):
        base = f[:-3] if f.endswith(".gz") else f
        for ext in GENOME_EXTS:
            if base.endswith(ext):
                found.append((base[: -len(ext)], os.path.join(genome_dir, f)))
                break
    seen = {}
    for stem, path in found:
        if stem in seen:
            raise SystemExit(f"Error: duplicated genome name '{stem}': {seen[stem]} and {path}")
        seen[stem] = path
    return found


def _plain_fasta(path, workdir):
    if not path.endswith(".gz"):
        return path
    out = os.path.join(workdir, os.path.basename(path)[:-3])
    with gzip.open(path, "rb") as src, open(out, "wb") as dst:
        shutil.copyfileobj(src, dst)
    return out


def _prefix_faa(raw, out, stem):
    with open(raw) as fi, open(out, "w") as fo:
        for line in fi:
            if line.startswith(">"):
                i = line.rfind("ID=")
                if i != -1:
                    pid = line[i + 3:].split(";", 1)[0]
                    line = re.sub(r"^>\S+", f">{stem}_{pid}", line, count=1)
                    line = re.sub(r"ID=[^;]+", f"ID={stem}_{pid}", line, count=1)
            fo.write(line)


def _prefix_gff(raw, out, stem):
    with open(raw) as fi, open(out, "w") as fo:
        for line in fi:
            if not line.startswith("#"):
                line = line.replace("ID=", f"ID={stem}_", 1)
            fo.write(line)


def run_prodigal(binary, fna, stem, prodigal_dir):
    faa = os.path.join(prodigal_dir, f"{stem}.faa")
    gff = os.path.join(prodigal_dir, f"{stem}.gff")
    if os.path.exists(faa) and os.path.exists(gff):
        return False
    with tempfile.TemporaryDirectory() as tmp:
        plain = _plain_fasta(fna, tmp)
        raw_faa, raw_gff = os.path.join(tmp, "raw.faa"), os.path.join(tmp, "raw.gff")
        for attempt in range(1, PRODIGAL_ATTEMPTS + 1):
            for p in (raw_faa, raw_gff):
                if os.path.exists(p):
                    os.remove(p)
            proc = subprocess.run(
                [binary, "-i", plain, "-a", raw_faa, "-f", "gff", "-o", raw_gff, "-p", "meta", "-q"],
                capture_output=True, text=True)
            if proc.returncode == 0:
                break
            # prodigal on macOS/arm64 occasionally segfaults after writing truncated output
            print(f"[warn] prodigal exited {proc.returncode} for {stem}, "
                  f"retrying ({attempt}/{PRODIGAL_ATTEMPTS})", file=sys.stderr, flush=True)
        else:
            raise RuntimeError(f"prodigal failed (exit {proc.returncode}): "
                               f"{proc.stderr.strip()[-300:]}")
        _prefix_faa(raw_faa, faa, stem)
        _prefix_gff(raw_gff, gff, stem)
    return True


def run_dif(fna, stem, dif_dir):
    out = os.path.join(dif_dir, f"{stem}.dif.csv")
    if os.path.exists(out):
        return False
    dif_mod.write_csv(dif_mod.scan(fna), out)
    return True


def run_hmmsearch(binary, faa, stem, dom_dir, hmm_files, evalue):
    for hmm in hmm_files:
        name = os.path.splitext(os.path.basename(hmm))[0]
        out = os.path.join(dom_dir, f"{stem}.{name}.domtbl")
        if os.path.exists(out):
            continue
        proc = subprocess.run([binary, "--domtblout", out, "-E", str(evalue), hmm, faa],
                              capture_output=True, text=True)
        if proc.returncode != 0:
            if os.path.exists(out):
                os.remove(out)
            print(f"[warn] hmmsearch failed for {stem} / {name}",
                  file=sys.stderr, flush=True)


def _process_genome(job):
    stem, fna = job["genome"]
    prodigal_dir, dom_dir, dif_dir, results_root = job["dirs"]
    try:
        run_prodigal(job["prodigal"], fna, stem, prodigal_dir)
        if not job["skip_dif"]:
            run_dif(fna, stem, dif_dir)
        faa = os.path.join(prodigal_dir, f"{stem}.faa")
        if os.path.exists(faa):
            run_hmmsearch(job["hmmsearch"], faa, stem, dom_dir,
                          job["hmm_files"], job["evalue"])
        rows = extract_mod.extract_genome(stem, fna, prodigal_dir, dom_dir,
                                          dif_dir, results_root, job["min_hallmark"],
                                          job["include_int"])
        return stem, rows, None
    except Exception as exc:
        return stem, [], f"{type(exc).__name__}: {exc}"


def run(input_dir, out_dir, threads=4, hmm_dirs=None, min_hallmark=4, evalue="1e-5",
        skip_dif=False, include_int=False, prodigal="prodigal", hmmsearch="hmmsearch",
        prefix="imexscan", db_dir=None, diamond="diamond",
        skip_phvr_annotation=False):
    genomes = find_genomes(input_dir)
    if not genomes:
        raise SystemExit(f"Error: no genome files (*.fa/*.fasta/*.fna[.gz]) in {input_dir}")

    hmm_dirs = hmm_dirs or DEFAULT_HMM_DIRS
    hmm_files = []
    for d in hmm_dirs:
        files = sorted(glob.glob(os.path.join(d, "*.hmm")))
        if not files:
            raise SystemExit(f"Error: no .hmm files in {d}")
        hmm_files.extend(files)

    tmp_dir = os.path.join(out_dir, "tmp")
    prodigal_dir = os.path.join(tmp_dir, "prodigal")
    dom_dir = os.path.join(tmp_dir, "dom")
    dif_dir = os.path.join(tmp_dir, "dif")
    results_root = os.path.join(out_dir, "sequences")
    for d in (prodigal_dir, dom_dir, dif_dir, results_root):
        os.makedirs(d, exist_ok=True)

    table_prefix = prefix

    start_time = datetime.datetime.now()
    logf = open(os.path.join(out_dir, "run.log"), "w")
    logf.write("IMEXscan run log\n")
    logf.write(f"version: {__version__}\n")
    logf.write(f"start: {start_time:%Y-%m-%d %H:%M:%S}\n")
    logf.write(f"input: {input_dir}\n")
    logf.write(f"output: {out_dir}\n")
    logf.write(f"genomes: {len(genomes)}\n")
    logf.write(f"threads: {threads}\n")
    logf.write(f"marker HMMs: {len(hmm_files)}\n")
    logf.write(f"min_hallmark: {min_hallmark}\n")
    logf.write(f"evalue: {evalue}\n")
    logf.write(f"include_int: {include_int}\n\n")

    jobs = [{"genome": g, "dirs": (prodigal_dir, dom_dir, dif_dir, results_root),
             "hmm_files": hmm_files, "evalue": evalue, "min_hallmark": min_hallmark,
             "include_int": include_int,
             "skip_dif": skip_dif, "prodigal": prodigal, "hmmsearch": hmmsearch}
            for g in genomes]

    print(f"IMEXscan: {len(genomes)} genomes, {threads} parallel workers, "
          f"{len(hmm_files)} marker HMMs")
    by_stem, n_fail = {}, 0
    with ProcessPoolExecutor(max_workers=threads) as pool:
        futures = [pool.submit(_process_genome, j) for j in jobs]
        for i, fut in enumerate(as_completed(futures), 1):
            stem, rows, err = fut.result()
            by_stem[stem] = rows
            if err:
                n_fail += 1
                msg = f"[{i}/{len(jobs)}] {stem}: FAILED ({err})"
                print(msg, file=sys.stderr, flush=True)
                logf.write(msg + "\n")
            else:
                n_imex = sum(1 for r in rows if r[3] == "yes")
                msg = f"[{i}/{len(jobs)}] {stem}: {n_imex} IMEX"
                if include_int and n_imex < len(rows):
                    msg += f" (+{len(rows) - n_imex} int-DJR)"
                print(msg, flush=True)
                logf.write(msg + "\n")

    rows = [r for stem, _ in genomes for r in by_stem.get(stem, [])]

    print("Merging tables ...")
    tables_mod.merge_summary(rows, out_dir, table_prefix)
    tables_mod.detect_tandem_arrays(os.path.join(out_dir, f"{table_prefix}_summary.tsv"),
                                    os.path.join(out_dir, f"{table_prefix}_tandem_arrays.tsv"))
    tables_mod.expand_genes(out_dir, prodigal_dir, dom_dir, dict(genomes), table_prefix)
    tables_mod.extract_phvr(out_dir, table_prefix)

    if not skip_phvr_annotation:
        _run_phvr_annotation(out_dir, table_prefix, db_dir, diamond, hmmsearch)

    end_time = datetime.datetime.now()
    n_imex_total = sum(1 for r in rows if r[3] == "yes")
    logf.write(f"\n--- summary ---\n")
    logf.write(f"IMEX: {n_imex_total}\n")
    if include_int:
        logf.write(f"int-DJR (non-IMEX): {len(rows) - n_imex_total}\n")
    logf.write(f"failed genomes: {n_fail}\n")
    logf.write(f"end: {end_time:%Y-%m-%d %H:%M:%S}\n")
    logf.write(f"duration: {(end_time - start_time).total_seconds():.1f}s\n")
    logf.close()

    if n_fail:
        print(f"WARNING: {n_fail} genome(s) failed; see messages above", file=sys.stderr)
    print(f"Done. {n_imex_total} IMEX -> {out_dir}")


def _run_phvr_annotation(out_dir, table_prefix, db_dir, diamond, hmmsearch):
    phvr_faa = os.path.join(out_dir, f"{table_prefix}_pHVR.faa")
    gene_ann = os.path.join(out_dir, f"{table_prefix}_gene_annotation.tsv")
    if not os.path.exists(phvr_faa) or os.path.getsize(phvr_faa) == 0:
        print("pHVR annotation: no pHVR proteins found, skipped")
        return
    db_dir = db_dir or annotation_mod.DEFAULT_DB_DIR
    if not annotation_mod.db_ready(db_dir):
        print("pHVR annotation: DB not found, skipped "
              "(run 'imexscan install-db' first)", file=sys.stderr)
        return
    if shutil.which(diamond) is None:
        print("pHVR annotation: 'diamond' not found, skipped "
              "(install diamond or pass --diamond PATH)", file=sys.stderr)
        return
    ann = annotation_mod.annotate(db_dir, phvr_faa, diamond=diamond, hmmsearch=hmmsearch)
    tables_mod.annotate_phvr(gene_ann, ann)
    print(f"pHVR annotation: {len(ann)} pHVR protein(s) annotated "
          f"(VFDB/CARD/DefenseFinder)")
