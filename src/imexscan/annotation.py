"""pHVR annotation: homology search of pHVR proteins against VFDB / CARD / DefenseFinder."""

import gzip
import os
import re
import shutil
import subprocess
import tarfile
import urllib.request

VFDB_URL = "https://www.mgc.ac.cn/VFs/Down/VFDB_setA_pro.fas.gz"
CARD_URL = "https://card.mcmaster.ca/latest/data"
DEFENSE_URL = "https://github.com/mdmparis/defense-finder-models/archive/refs/heads/master.tar.gz"
DEFAULT_DB_DIR = os.path.expanduser("~/.cache/imexscan/db")


def db_ready(db_dir):
    return (os.path.exists(os.path.join(db_dir, "vfdb.dmnd"))
            or os.path.exists(os.path.join(db_dir, "card.dmnd"))
            or os.path.exists(os.path.join(db_dir, "defensefinder.hmm")))


def _log(msg):
    print(msg, flush=True)


def _download(url, dest):
    if os.path.exists(dest):
        _log(f"  (cached) {os.path.basename(dest)}")
        return
    _log(f"  downloading {url}")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req) as resp, open(dest, "wb") as fh:
        shutil.copyfileobj(resp, fh)


def _run(cmd):
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"command failed: {' '.join(cmd)}\n{proc.stderr.strip()[-400:]}")


def _vfdb_label(header):
    m = re.search(r"\[([^\]\(]+)", header)
    if m:
        return m.group(1).strip()
    return header.split("(")[0].lstrip(">")


def _card_label(header):
    toks = header.split("|")
    aro = next((t for t in toks if t.startswith("ARO:")), "")
    name = toks[toks.index(aro) + 1].split()[0] if aro and aro in toks else ""
    return f"{aro} {name}".strip() if aro else header.split()[0].lstrip(">")


def install_db(db_dir, diamond="diamond", hmmsearch="hmmsearch", hmmpress="hmmpress"):
    for d in (db_dir, os.path.join(db_dir, "tmp")):
        os.makedirs(d, exist_ok=True)
    tmp = os.path.join(db_dir, "tmp")

    _log("== VFDB (setA) ==")
    vfdb_gz = os.path.join(tmp, "vfdb_setA_pro.fas.gz")
    vfdb_fa = os.path.join(db_dir, "vfdb_setA_pro.fas")
    _download(VFDB_URL, vfdb_gz)
    if not os.path.exists(vfdb_fa):
        with gzip.open(vfdb_gz, "rb") as fi, open(vfdb_fa, "wb") as fo:
            shutil.copyfileobj(fi, fo)
    _run([diamond, "makedb", "--in", vfdb_fa, "-d", os.path.join(db_dir, "vfdb")])

    _log("== CARD (protein homolog) ==")
    card_bz2 = os.path.join(tmp, "card_data.tar.bz2")
    card_fa = os.path.join(db_dir, "card_homolog.fasta")
    _download(CARD_URL, card_bz2)
    if not os.path.exists(card_fa):
        with tarfile.open(card_bz2, "r:bz2") as tf:
            member = next((m for m in tf.getmembers()
                           if m.name.endswith("protein_fasta_protein_homolog_model.fasta")), None)
            if member is None:
                raise RuntimeError("protein homolog fasta not found in CARD tarball")
            with tf.extractfile(member) as fi, open(card_fa, "wb") as fo:
                shutil.copyfileobj(fi, fo)
    _run([diamond, "makedb", "--in", card_fa, "-d", os.path.join(db_dir, "card")])

    _log("== DefenseFinder (HMMs) ==")
    def_tgz = os.path.join(tmp, "defensefinder.tar.gz")
    def_hmm = os.path.join(db_dir, "defensefinder.hmm")
    _download(DEFENSE_URL, def_tgz)
    if not os.path.exists(def_hmm):
        with tarfile.open(def_tgz, "r:gz") as tf:
            tf.extractall(tmp)
        hmms = sorted(f for f in _iter_files(tmp)
                      if f.endswith(".hmm") and "Profiles_removed" not in f
                      and not os.path.basename(f).startswith("._"))
        if not hmms:
            raise RuntimeError("no .hmm files found in DefenseFinder tarball")
        with open(def_hmm, "wb") as fo:
            for f in hmms:
                with open(f, "rb") as fi:
                    fo.write(fi.read())
        _log(f"  {len(hmms)} HMMs concatenated")
    for suffix in (".h3f", ".h3i", ".h3m", ".h3p"):
        if not os.path.exists(def_hmm + suffix):
            _run([hmmpress, def_hmm])
            break
    _log("Done.")


def _iter_files(root):
    for dirpath, _, names in os.walk(root):
        for n in names:
            yield os.path.join(dirpath, n)


def _diamond_search(diamond, db, query, out, evalue="1e-5"):
    _run([diamond, "blastp", "-d", db, "-q", query, "-o", out,
          "--outfmt", "6", "qseqid", "sseqid", "pident", "evalue", "bitscore", "stitle",
          "--max-target-seqs", "1", "--evalue", evalue, "--query-cover", "50",
          "--tmpdir", os.path.dirname(out)])


def _hmm_search(hmmsearch, hmmdb, query, out, evalue="1e-5"):
    _run([hmmsearch, "--domtblout", out, "--noali", "-E", evalue, hmmdb, query])


def annotate(db_dir, phvr_faa, diamond="diamond", hmmsearch="hmmsearch"):
    if not os.path.exists(phvr_faa):
        return {}
    vfdb_db = os.path.join(db_dir, "vfdb")
    card_db = os.path.join(db_dir, "card")
    def_hmm = os.path.join(db_dir, "defensefinder.hmm")
    tmp = os.path.join(db_dir, "tmp")
    os.makedirs(tmp, exist_ok=True)

    ann = {}
    if os.path.exists(vfdb_db + ".dmnd"):
        out = os.path.join(tmp, "vfdb_hits.tsv")
        _diamond_search(diamond, vfdb_db, phvr_faa, out)
        for line in open(out):
            c = line.rstrip("\n").split("\t")
            if len(c) >= 2:
                ann.setdefault(c[0], {})["vfdb"] = _vfdb_label(c[5] if len(c) > 5 else c[1])
    if os.path.exists(card_db + ".dmnd"):
        out = os.path.join(tmp, "card_hits.tsv")
        _diamond_search(diamond, card_db, phvr_faa, out)
        for line in open(out):
            c = line.rstrip("\n").split("\t")
            if len(c) >= 2:
                ann.setdefault(c[0], {})["card"] = _card_label(c[5] if len(c) > 5 else c[1])
    if os.path.exists(def_hmm):
        out = os.path.join(tmp, "defense_hits.domtbl")
        _hmm_search(hmmsearch, def_hmm, phvr_faa, out)
        hits = {}
        for line in open(out):
            if line.startswith("#"):
                continue
            c = line.split()
            if len(c) < 4:
                continue
            q, hmm = c[0], c[3]
            hits.setdefault(q, []).append(hmm)
        for q, hmms in hits.items():
            ann.setdefault(q, {})["defense"] = ",".join(sorted(set(hmms))[:3])
    return ann
