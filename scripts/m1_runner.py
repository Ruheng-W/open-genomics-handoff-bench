"""Module 1 Benchmark Harness (v1.1.3): Multi-Replicon Prokaryotic Gene-Calling & Homology Propagation.

Implements PROTOCOL_v1.1.3.md strictly:
- Non-blind dry-run mode (--mode dryrun) rehearses the exact blind-branch code paths on TWO non-blind
  excluded-ledger genomes: GCF_000006945.2 (S. enterica LT2) and GCF_000240185.1 (K. pneumoniae HS11286,
  carrying 6 small plasmids including NC_016839.1 from README Limitation 4, and exercising cross-genome
  acc|id leave-one-genome-out DB_{-g} search).
- Blind mode (--mode blind --approved-protocol-sha256 <hex>) refuses to run unless the supplied SHA-256
  matches PROTOCOL_v1.1.3.md verbatim.
- Strict GFF3-ID feature aggregation, pipeline provenance capture, neutral treatment of predictions on
  excluded CDSs (pseudo/partial/transl_except) in primary scoring (raw unmasked as sensitivity), F1=0.0
  on nonempty strata with TP=0 or n_pred=0 (never NaN), three-input plasmid isolation arm (single plasmid,
  all plasmids without chromosome, full assembly), deterministic dinucleotide-shuffled & native intergenic
  negative controls (standalone + spiked), separated invariance checks, PARALLAX blastp retention &
  full-H_ref censor_risk with strand+frame-exact whole vs 10kb-tiled tblastn 2x2 paired discordant tables,
  max_target_seqs=250 with cap logging, provenance-validated per-genome checkpointing, timeouts, and allow_nan=False.
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import json
import math
import os
import platform
import random
import re
import shutil
import subprocess
import sys
import time
import urllib.request
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

BENCH_ROOT = Path(__file__).resolve().parents[1]
MANIFEST_PATH = BENCH_ROOT / "manifests" / "cohort_spec_v1.1.3.json"
PROTOCOL_PATH = BENCH_ROOT / "PROTOCOL_v1.1.3.md"

COMP_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")
CODON_TABLE_11 = {
    a + b + c: aa
    for (a, b, c), aa in zip(
        [(x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"],
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    )
}
PARALLAX_MAX_TARGET_SEQS = 250
SUBPROCESS_TIMEOUT_S = 1800


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_valid_ckpt(path: Path, expected_provenance: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """Load a checkpoint ONLY when JSON is valid and _checkpoint_provenance matches exactly."""
    if not path.is_file():
        return None
    try:
        obj = json.loads(path.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, OSError):
        return None
    if not isinstance(obj, dict) or obj.get("_checkpoint_provenance") != expected_provenance:
        return None
    out = dict(obj)
    out.pop("_checkpoint_provenance", None)
    return out


def save_ckpt(path: Path, obj: Dict[str, Any], provenance: Dict[str, Any]) -> None:
    """Atomically persist a provenance-stamped checkpoint."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(
        json.dumps(dict(obj, _checkpoint_provenance=provenance), indent=2, allow_nan=False),
        encoding="utf-8",
    )
    os.replace(tmp, path)


def revcomp(seq: str) -> str:
    return seq.translate(COMP_TABLE)[::-1]


def translate_cds_11(dna: str) -> str:
    s = dna.upper()
    out = []
    for i in range(0, len(s) - 2, 3):
        aa = CODON_TABLE_11.get(s[i : i + 3], "X")
        if aa == "*":
            if i + 3 >= len(s):
                break
            out.append("*")
        else:
            out.append(aa)
    if out and s[:3] in ("GTG", "TTG", "CTG", "ATT", "ATC", "ATA"):
        out[0] = "M"
    return "".join(out)


def gc_pct(seq: str) -> float:
    s = seq.upper()
    acgt = sum(s.count(b) for b in "ACGT")
    if acgt == 0:
        return 0.0
    return 100.0 * (s.count("G") + s.count("C")) / acgt


def read_fasta(path: Path) -> Tuple[List[str], Dict[str, str], Dict[str, str]]:
    order: List[str] = []
    seqs: Dict[str, str] = {}
    headers: Dict[str, str] = {}
    cur: Optional[str] = None
    buf: List[str] = []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf).upper()
                hdr = line[1:].strip()
                cur = hdr.split()[0]
                order.append(cur)
                headers[cur] = hdr
                buf = []
            else:
                buf.append(line.strip())
        if cur is not None:
            seqs[cur] = "".join(buf).upper()
    return order, seqs, headers


def write_fasta(path: Path, records: Sequence[Tuple[str, str]]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")


def dinuc_shuffle_exact(seq: str, seed: int) -> str:
    """Altschul-Erickson exact dinucleotide-preserving Eulerian shuffle (fully deterministic across PYTHONHASHSEED)."""
    s = re.sub(r"[^ACGT]", "A", seq.upper())
    n = len(s)
    if n <= 2:
        return s
    rng = random.Random(seed)
    edges: Dict[str, List[str]] = {b: [] for b in "ACGT"}
    for i in range(n - 1):
        edges[s[i]].append(s[i + 1])
    last_base = s[-1]
    present = [b for b in "ACGT" if edges[b]]  # Ordered list, NEVER unordered set
    for _ in range(1000):
        last_edge: Dict[str, str] = {}
        ok = True
        for b in present:
            if b == last_base:
                continue
            last_edge[b] = rng.choice(edges[b])
        for b in present:
            cur = b
            seen: Set[str] = set()
            while cur != last_base:
                if cur in seen or cur not in last_edge:
                    ok = False
                    break
                seen.add(cur)
                cur = last_edge[cur]
            if not ok:
                break
        if ok:
            break
    else:
        lst = list(s)
        rng.shuffle(lst)
        return "".join(lst)

    adj: Dict[str, List[str]] = {}
    for b in "ACGT":
        es = list(edges[b])
        if b in last_edge:
            es.remove(last_edge[b])
            rng.shuffle(es)
            es.append(last_edge[b])
        else:
            rng.shuffle(es)
        adj[b] = es

    idx_ptr = {b: 0 for b in "ACGT"}
    out = [s[0]]
    cur = s[0]
    for _ in range(n - 1):
        nxt = adj[cur][idx_ptr[cur]]
        idx_ptr[cur] += 1
        out.append(nxt)
        cur = nxt
    res = "".join(out)
    assert len(res) == n
    return res


def download_ncbi_assembly(acc: str, dest_dir: Path, dl_log: List[Dict[str, Any]]) -> Dict[str, object]:
    """Download RefSeq FASTA, GFF3, protein FAA, and sequence/assembly reports via NCBI Datasets v2."""
    acc_dir = dest_dir / acc
    fna = acc_dir / "genomic.fna"
    gff = acc_dir / "genomic.gff"
    faa = acc_dir / "protein.faa"
    rep = acc_dir / "assembly_report.json"
    url = (
        f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/download"
        "?include_annotation_type=GENOME_FASTA,GENOME_GFF,PROT_FASTA,SEQUENCE_REPORT"
    )
    if not (fna.is_file() and gff.is_file() and faa.is_file() and rep.is_file()):
        acc_dir.mkdir(parents=True, exist_ok=True)
        zip_path = acc_dir / f"{acc}.zip"
        if shutil.which("curl"):
            subprocess.run(
                ["curl", "-fsSL", "--retry", "3", "-A", "open-genomics-handoff-bench/1.1.3", "-o", str(zip_path), url],
                check=True,
                timeout=300,
            )
        else:
            req = urllib.request.Request(url, headers={"User-Agent": "open-genomics-handoff-bench/1.1.3"})
            with urllib.request.urlopen(req, timeout=180) as resp, open(zip_path, "wb") as fh:
                shutil.copyfileobj(resp, fh)
        z_bytes = zip_path.stat().st_size
        with zipfile.ZipFile(zip_path, "r") as zf:
            for member in zf.namelist():
                low = member.lower()
                if low.endswith("_genomic.fna"):
                    fna.write_bytes(zf.read(member))
                elif low.endswith("genomic.gff"):
                    gff.write_bytes(zf.read(member))
                elif low.endswith("protein.faa"):
                    faa.write_bytes(zf.read(member))
                elif low.endswith("sequence_report.jsonl"):
                    (acc_dir / "sequence_report.jsonl").write_bytes(zf.read(member))
                elif low.endswith("assembly_data_report.jsonl"):
                    rep.write_bytes(zf.read(member))
        zip_path.unlink(missing_ok=True)
        dl_log.append({"accession": acc, "url": url, "zip_bytes": int(z_bytes), "cached": False})
    else:
        dl_log.append({"accession": acc, "url": url, "zip_bytes": 0, "cached": True})

    if not (fna.is_file() and gff.is_file() and faa.is_file()):
        raise RuntimeError(f"Incomplete NCBI download for {acc}")
    return {
        "accession": acc,
        "fna": str(fna),
        "gff": str(gff),
        "faa": str(faa),
        "report": str(rep),
        "sha256_fna": sha256_file(fna),
        "sha256_gff": sha256_file(gff),
    }


def parse_pgap_gff3_strict(
    gff_path: Path,
    contig_lens: Dict[str, int],
) -> Tuple[
    List[Dict[str, object]],
    Dict[str, int],
    Dict[str, List[Tuple[int, int]]],
    List[Tuple[str, int, int, str, int]],
    Dict[str, Any],
]:
    """Strict GFF3-ID RefSeq/PGAP CDS parser per PROTOCOL_v1.1.3.md (never per-row).

    Returns:
      (valid_cds_list, exclusion_counts, all_annotated_intervals_by_contig, excluded_cds_coords, annotation_provenance)
    """
    parent_types: Dict[str, str] = {}
    parent_pseudo: Set[str] = set()
    cds_groups: Dict[str, List[Tuple[str, int, int, str, str, Dict[str, str]]]] = collections.defaultdict(list)
    annotated_intervals: Dict[str, List[Tuple[int, int]]] = collections.defaultdict(list)
    header_meta: Dict[str, str] = {}
    gff_sources: collections.Counter[str] = collections.Counter()

    def parse_attrs(raw: str) -> Dict[str, str]:
        d: Dict[str, str] = {}
        for item in raw.split(";"):
            if "=" in item:
                k, v = item.split("=", 1)
                d[k] = v
        return d

    with open(gff_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line:
                continue
            if line.startswith("#!"):
                parts = line[2:].strip().split(None, 1)
                if len(parts) == 2 and parts[0] in ("processor", "annotation-source", "genome-build", "genome-build-accession"):
                    header_meta[parts[0]] = parts[1].strip()
                continue
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            contig, src, ftype, start_s, end_s, _, strand, phase, attr_s = cols
            if contig not in contig_lens:
                continue
            attrs = parse_attrs(attr_s)
            fid = attrs.get("ID", "")
            start, end = int(start_s), int(end_s)
            if ftype in ("gene", "pseudogene", "CDS", "rRNA", "tRNA", "ncRNA", "tmRNA", "misc_RNA"):
                annotated_intervals[contig].append((start, end))
            if fid:
                parent_types[fid] = ftype
                if ftype == "pseudogene" or attrs.get("pseudo", "").lower() == "true":
                    parent_pseudo.add(fid)
            if ftype == "CDS":
                gff_sources[src] += 1
                key = fid if fid else f"row:{contig}:{start}:{end}:{strand}"
                cds_groups[key].append((contig, start, end, strand, phase, attrs))

    excl: collections.Counter[str] = collections.Counter()
    valid: List[Dict[str, object]] = []
    excluded_cds: List[Tuple[str, int, int, str, int]] = []
    seen_coords: Set[Tuple[str, int, int, str]] = set()
    prot_prefix_counts: collections.Counter[str] = collections.Counter()

    def record_excluded(rows_list: Sequence[Tuple[str, int, int, str, str, Dict[str, str]]]) -> None:
        for rc, rb, re_p, rst, _, _ in rows_list:
            if rst in ("+", "-"):
                excluded_cds.append((rc, rb, re_p, rst, re_p if rst == "+" else rb))

    for fid, rows in cds_groups.items():
        if len(rows) > 1:
            excl["multipart_or_origin_crossing"] += 1
            record_excluded(rows)
            continue
        contig, start, end, strand, phase, attrs = rows[0]
        par = attrs.get("Parent", "")
        if attrs.get("pseudo", "").lower() == "true" or par in parent_pseudo or parent_types.get(par) == "pseudogene":
            excl["pseudo_or_parent_pseudogene"] += 1
            record_excluded(rows)
            continue
        if attrs.get("partial", "").lower() == "true" or "start_range" in attrs or "end_range" in attrs:
            excl["partial_or_range"] += 1
            record_excluded(rows)
            continue
        if "transl_except" in attrs or "exception" in attrs:
            excl["transl_except_or_exception"] += 1
            record_excluded(rows)
            continue
        tt = attrs.get("transl_table", "11")
        if tt != "11":
            excl[f"transl_table_{tt}"] += 1
            record_excluded(rows)
            continue
        if phase not in ("0", "."):
            excl["nonzero_phase"] += 1
            record_excluded(rows)
            continue
        if strand not in ("+", "-") or start < 1 or end > contig_lens[contig] or (end - start + 1) % 3 != 0:
            excl["malformed_or_non_mod3"] += 1
            record_excluded(rows)
            continue
        coord = (contig, start, end, strand)
        if coord in seen_coords:
            excl["duplicate_coord"] += 1
            continue
        seen_coords.add(coord)
        prot_id = attrs.get("protein_id", attrs.get("Name", fid))
        pfx = prot_id.split("_", 1)[0] + "_" if "_" in prot_id else "other"
        prot_prefix_counts[pfx] += 1
        valid.append({
            "id": fid,
            "protein_id": prot_id,
            "contig": contig,
            "start": start,
            "end": end,
            "strand": strand,
            "stop_pos": end if strand == "+" else start,
        })

    provenance = {
        "gff_headers": header_meta,
        "cds_sources": dict(gff_sources),
        "protein_id_prefixes": dict(prot_prefix_counts),
        "n_excluded_cds_intervals": len(excluded_cds),
    }
    return valid, dict(excl), annotated_intervals, excluded_cds, provenance


def classify_replicons(
    order: Sequence[str],
    seqs: Dict[str, str],
    headers: Dict[str, str],
    seq_report_jsonl: Path,
) -> Tuple[str, Dict[str, Dict[str, object]]]:
    """Deterministic replicon classification & single GC anchor (longest annotated chromosome)."""
    role_from_report: Dict[str, str] = {}
    if seq_report_jsonl.is_file():
        for line in seq_report_jsonl.read_text(encoding="utf-8", errors="replace").splitlines():
            if not line.strip():
                continue
            obj = json.loads(line)
            ref_acc = obj.get("refseqAccession") or obj.get("genbankAccession")
            mol = (obj.get("assignedMoleculeLocationType") or obj.get("role") or "").lower()
            if ref_acc:
                role_from_report[ref_acc] = mol

    chrom_cands: List[Tuple[int, str]] = []
    for c in order:
        mol = role_from_report.get(c, "")
        hdr_l = headers[c].lower()
        is_chr = ("chromosome" in mol) or ("chromosome" in hdr_l and "plasmid" not in hdr_l)
        if is_chr:
            chrom_cands.append((len(seqs[c]), c))
    if not chrom_cands:
        chrom_cands = [(len(seqs[c]), c) for c in order]
    chrom_cands.sort(key=lambda t: (-t[0], t[1]))
    primary_chr = chrom_cands[0][1]
    anchor_gc = gc_pct(seqs[primary_chr])

    info: Dict[str, Dict[str, object]] = {}
    for c in order:
        L = len(seqs[c])
        gc = gc_pct(seqs[c])
        dgc = gc - anchor_gc
        mol = role_from_report.get(c, "")
        hdr_l = headers[c].lower()
        is_chr = (c == primary_chr) or ("chromosome" in mol) or ("chromosome" in hdr_l and "plasmid" not in hdr_l)
        if c == primary_chr:
            rclass = "primary_chr"
        elif is_chr:
            rclass = "secondary_chr"
        elif L >= 200_000:
            rclass = "large_plasmid"
        else:
            rclass = "small_plasmid"
        info[c] = {
            "length": L,
            "gc_pct": round(gc, 4),
            "delta_gc_pp": round(dgc, 4),
            "abs_delta_gc_ge3": bool(abs(dgc) >= 3.0),
            "replicon_class": rclass,
            "is_accessory_plasmid": rclass in ("large_plasmid", "small_plasmid"),
        }
    return primary_chr, info


def extract_native_intergenic_ge1kb(
    order: Sequence[str],
    seqs: Dict[str, str],
    annotated_intervals: Dict[str, List[Tuple[int, int]]],
    min_len: int = 1000,
) -> List[Tuple[str, str]]:
    """Extract true native unannotated intervals >= min_len bp in deterministic contig order."""
    out: List[Tuple[str, str]] = []
    for contig in order:
        seq = seqs[contig]
        L = len(seq)
        ivs = sorted(annotated_intervals.get(contig, []))
        merged: List[Tuple[int, int]] = []
        for s, e in ivs:
            if merged and s <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        cur = 1
        idx = 0
        for s, e in merged:
            if s - cur >= min_len:
                out.append((f"intergenic_{contig}_{idx}_{cur}_{s-1}", seq[cur - 1 : s - 1]))
                idx += 1
            cur = max(cur, e + 1)
        if L - cur + 1 >= min_len:
            out.append((f"intergenic_{contig}_{idx}_{cur}_{L}", seq[cur - 1 : L]))
    return out


def run_scansion_cli(
    scansion_bin: Path,
    fasta_path: Path,
    out_gff: Path,
    model_mode: str,
    threads: int = 2,
    timeout_s: int = SUBPROCESS_TIMEOUT_S,
) -> Tuple[List[Tuple[str, int, int, str]], float]:
    cmd = [str(scansion_bin), "predict", str(fasta_path), "-o", str(out_gff), "-t", str(threads)]
    if model_mode == "ab-initio":
        cmd.extend(["--model", "ab-initio"])
    t0 = time.perf_counter()
    res = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout_s)
    dt = time.perf_counter() - t0
    if res.returncode != 0:
        raise RuntimeError(f"scansion failed ({model_mode}): {res.stderr[-400:]}")
    preds: List[Tuple[str, int, int, str]] = []
    if out_gff.is_file():
        for ln in out_gff.read_text(encoding="utf-8", errors="replace").splitlines():
            if not ln or ln.startswith("#"):
                continue
            f = ln.split("\t")
            if len(f) >= 9 and f[2] == "CDS":
                preds.append((f[0], int(f[3]), int(f[4]), f[6]))
    return preds, dt


def run_pyrodigal_calls(
    order: Sequence[str],
    seqs: Dict[str, str],
    meta: bool,
) -> Tuple[List[Tuple[str, int, int, str]], float]:
    import pyrodigal

    t0 = time.perf_counter()
    gf = pyrodigal.GeneFinder(meta=meta)
    if not meta:
        gf.train(*[seqs[c].encode("ascii") for c in order])
    preds: List[Tuple[str, int, int, str]] = []
    for c in order:
        for gene in gf.find_genes(seqs[c].encode("ascii")):
            preds.append((c, int(gene.begin), int(gene.end), "+" if gene.strand == 1 else "-"))
    return preds, time.perf_counter() - t0


def score_strict_1to1(
    refs: Sequence[Dict[str, object]],
    preds: Sequence[Tuple[str, int, int, str]],
    allowed_contigs: Set[str],
    excluded_cds: Sequence[Tuple[str, int, int, str, int]] = (),
) -> Optional[Dict[str, object]]:
    """Strict 1-to-1 (contig, strand, endpoint) matching with zero reuse.

    - Returns None for genuinely empty strata (n_ref == 0).
    - Primary metrics treat unmatched predictions overlapping excluded CDSs (>=50% same-strand overlap or
      matching excluded stop coordinate) as neutral (neither TP nor FP); raw unmasked counts are retained
      as explicit sensitivity.
    - When n_ref > 0 and (tp == 0 or n_pred_eff == 0), F1 = 0.0 (NEVER NaN).
    """
    ref_sub = [r for r in refs if r["contig"] in allowed_contigs]
    n_ref = len(ref_sub)
    if n_ref == 0:
        return None

    pred_sub = [p for p in preds if p[0] in allowed_contigs]
    pred_uniq = sorted(set(pred_sub))

    # Build excluded-CDS index on allowed_contigs
    excl_by_cs: Dict[Tuple[str, str], List[Tuple[int, int, int]]] = collections.defaultdict(list)
    for ec, eb, ee, est, estop in excluded_cds:
        if ec in allowed_contigs:
            excl_by_cs[(ec, est)].append((eb, ee, estop))

    def hits_excluded(c: str, b: int, e: int, st: str) -> bool:
        stop_p = e if st == "+" else b
        plen = max(1, e - b + 1)
        for eb, ee, estop in excl_by_cs.get((c, st), ()):
            if stop_p == estop:
                return True
            ov = min(e, ee) - max(b, eb) + 1
            if ov >= 0.5 * plen:
                return True
        return False

    # Exact-stop 1-to-1 matching
    pred_by_stop: Dict[Tuple[str, str, int], List[int]] = collections.defaultdict(list)
    for pi, (c, b, e, st) in enumerate(pred_uniq):
        stop_p = e if st == "+" else b
        pred_by_stop[(c, st, stop_p)].append(pi)

    used_stop: Set[int] = set()
    tp_stop = 0
    matched_stop_ids: Set[str] = set()
    for r in ref_sub:
        key = (str(r["contig"]), str(r["strand"]), int(r["stop_pos"]))
        for pi in pred_by_stop.get(key, ()):
            if pi not in used_stop:
                used_stop.add(pi)
                tp_stop += 1
                matched_stop_ids.add(str(r["id"]))
                break

    n_neutral_stop = sum(
        1 for pi, (c, b, e, st) in enumerate(pred_uniq) if pi not in used_stop and hits_excluded(c, b, e, st)
    )

    # Exact start+stop 1-to-1 matching
    pred_exact_set = set(pred_uniq)
    used_exact: Set[Tuple[str, int, int, str]] = set()
    tp_exact = 0
    for r in ref_sub:
        coord = (str(r["contig"]), int(r["start"]), int(r["end"]), str(r["strand"]))
        if coord in pred_exact_set and coord not in used_exact:
            used_exact.add(coord)
            tp_exact += 1

    n_neutral_exact = sum(
        1 for p in pred_uniq if p not in used_exact and hits_excluded(p[0], p[1], p[2], p[3])
    )

    n_pred_raw = len(pred_uniq)

    def metrics(tp: int, n_pred_eff: int) -> Dict[str, Any]:
        rec = tp / n_ref
        prec = (tp / n_pred_eff) if n_pred_eff > 0 else 0.0
        f1 = (2.0 * prec * rec / (prec + rec)) if (prec + rec) > 0.0 else 0.0
        return {"tp": int(tp), "n_pred_eff": int(n_pred_eff), "recall": float(rec), "precision": float(prec), "f1": float(f1)}

    return {
        "n_ref": n_ref,
        "n_pred_raw": n_pred_raw,
        "n_pred_neutral_excluded_stop": n_neutral_stop,
        "n_pred_neutral_excluded_gene": n_neutral_exact,
        "exact_stop": metrics(tp_stop, n_pred_raw - n_neutral_stop),
        "exact_stop_raw_sensitivity": metrics(tp_stop, n_pred_raw),
        "exact_gene": metrics(tp_exact, n_pred_raw - n_neutral_exact),
        "exact_gene_raw_sensitivity": metrics(tp_exact, n_pred_raw),
        "matched_stop_ref_ids": sorted(matched_stop_ids),
    }


def evaluate_invariance_genome(
    scansion_bin: Path,
    order: Sequence[str],
    seqs: Dict[str, str],
    rep_info: Dict[str, Dict[str, object]],
    base_preds: Sequence[Tuple[str, int, int, str]],
    work_dir: Path,
    model_mode: str,
    threads: int,
) -> Dict[str, object]:
    """Separate order-only, plasmid-RC-only, and combined perturbations on canonical call multisets."""
    base_set = collections.Counter(base_preds)

    def map_back(preds: Sequence[Tuple[str, int, int, str]], rc_set: Set[str]) -> collections.Counter:
        mapped = []
        for c, b, e, st in preds:
            if c in rc_set:
                L = len(seqs[c])
                mapped.append((c, L - e + 1, L - b + 1, "-" if st == "+" else "+"))
            else:
                mapped.append((c, b, e, st))
        return collections.Counter(mapped)

    def jaccard(c1: collections.Counter, c2: collections.Counter) -> float:
        inter = sum((c1 & c2).values())
        union = sum((c1 | c2).values())
        return inter / union if union > 0 else 1.0

    plasmid_contigs = {c for c, inf in rep_info.items() if inf["is_accessory_plasmid"]}
    rev_order = list(reversed(order))

    out: Dict[str, object] = {}
    for tag, ord_use, rc_use in [
        ("order_only", rev_order, set()),
        ("plasmid_rc_only", list(order), plasmid_contigs),
        ("combined_order_and_rc", rev_order, plasmid_contigs),
    ]:
        fa = work_dir / f"inv_{model_mode}_{tag}.fna"
        gff = work_dir / f"inv_{model_mode}_{tag}.gff3"
        write_fasta(fa, [(c, revcomp(seqs[c]) if c in rc_use else seqs[c]) for c in ord_use])
        p_pert, _ = run_scansion_cli(scansion_bin, fa, gff, model_mode=model_mode, threads=threads)
        mapped = map_back(p_pert, rc_use)
        out[tag] = {
            "exact_multiset_equal": mapped == base_set,
            "jaccard": jaccard(base_set, mapped),
            "n_base": sum(base_set.values()),
            "n_pert": sum(mapped.values()),
            "n_symmetric_diff": sum(((base_set - mapped) + (mapped - base_set)).values()),
        }
    return out


def run_parallax_fast_blastp(
    query_faa: Path,
    target_db_dir: Path,
    out_tsv: Path,
    evalue: float = 1e-3,
    max_target_seqs: int = PARALLAX_MAX_TARGET_SEQS,
) -> Tuple[Dict[str, List[Tuple[str, float, float, float]]], int]:
    """Run PARALLAX v0.21.0 --fast blastp and return (hits_by_query, n_queries_at_cap)."""
    from parallax import fast_cpu as fc

    fc.fast_search(
        query_faa,
        target_db_dir,
        out_tsv=out_tsv,
        mode="blastp",
        evalue=evalue,
        max_target_seqs=max_target_seqs,
        outfmt="6 qseqid sseqid pident evalue bitscore",
        quiet=True,
    )
    hits: Dict[str, List[Tuple[str, float, float, float]]] = collections.defaultdict(list)
    if out_tsv.is_file():
        for ln in out_tsv.read_text(encoding="utf-8", errors="replace").splitlines():
            f = ln.split("\t")
            if len(f) >= 5:
                hits[f[0]].append((f[1], float(f[2]), float(f[3]), float(f[4])))
    at_cap = sum(1 for v in hits.values() if len(v) >= max_target_seqs)
    return hits, at_cap


def run_parallax_fast_tblastn_overlap(
    target_faa: Path,
    genome_fna: Path,
    out_tsv: Path,
    evalue: float = 1e-3,
    max_target_seqs: int = PARALLAX_MAX_TARGET_SEQS,
) -> Tuple[List[Tuple[str, str, int, int, float, float]], int]:
    """Run PARALLAX v0.21.0 --fast tblastn and return (rows, n_queries_at_cap)."""
    from parallax import fast_cpu as fc

    fc.fast_tblastn(
        target_faa,
        genome_fna,
        out_tsv=out_tsv,
        evalue=evalue,
        max_target_seqs=max_target_seqs,
        outfmt="6 qseqid sseqid sstart send evalue bitscore",
        quiet=True,
    )
    rows: List[Tuple[str, str, int, int, float, float]] = []
    q_counts: collections.Counter[str] = collections.Counter()
    if out_tsv.is_file():
        for ln in out_tsv.read_text(encoding="utf-8", errors="replace").splitlines():
            f = ln.split("\t")
            if len(f) >= 6:
                rows.append((f[0], f[1], int(f[2]), int(f[3]), float(f[4]), float(f[5])))
                q_counts[f[0]] += 1
    at_cap = sum(1 for cnt in q_counts.values() if cnt >= max_target_seqs)
    return rows, at_cap


def check_panbiota_contract(sample_fna: Path, sample_faa: Path, work_dir: Path, threads: int) -> Dict[str, object]:
    """Audit panbiota 0.3.0 wrapper interfaces (pb.annotate, pb.index_proteins)."""
    out: Dict[str, object] = {}
    try:
        import panbiota as pb

        out["panbiota_version"] = getattr(pb, "__version__", "unknown")
        order, seqs, _ = read_fasta(sample_fna)
        mini_fna = work_dir / "pb_mini.fna"
        write_fasta(mini_fna, [(order[0], seqs[order[0]][:50_000])])
        try:
            pb.annotate(
                mini_fna,
                output_gff3=work_dir / "pb_mini.gff3",
                output_proteins=work_dir / "pb_mini.faa",
                threads=threads,
            )
            out["pb_annotate"] = {"status": "ok"}
        except Exception as exc:
            out["pb_annotate"] = {"status": "error", "error_type": type(exc).__name__, "message": str(exc)[:300]}

        mini_faa = work_dir / "pb_targets.faa"
        t_ord, t_seqs, _ = read_fasta(sample_faa)
        write_fasta(mini_faa, [(k, t_seqs[k]) for k in t_ord[:10]])
        try:
            pb.index_proteins(mini_faa, work_dir / "pb_idx")
            out["pb_index_proteins"] = {"status": "ok"}
        except Exception as exc:
            out["pb_index_proteins"] = {
                "status": "error",
                "error_type": type(exc).__name__,
                "message": str(exc)[:300],
                "known_upstream_issue": "openevidence/panbiota#15",
            }
    except Exception as exc:
        out["import_error"] = f"{type(exc).__name__}: {exc}"
    return out


def _evaluate_tblastn_2x2(
    missed_ids: Set[str],
    ref_by_id: Dict[str, Dict[str, object]],
    h_ref: Dict[str, Dict[str, object]],
    all_href_pair_cnt: collections.Counter[Tuple[str, str]],
    w_rows: Sequence[Tuple[str, str, int, int, float, float]],
    t_rows: Sequence[Tuple[str, str, int, int, float, float]],
) -> Dict[str, Any]:
    """Compute strand+frame-exact recovery and full 2x2 paired discordant tables across all strata."""
    # Pre-index hits by (query_prot, contig) for fast exact lookup
    w_by_qc: Dict[Tuple[str, str], List[Tuple[int, int]]] = collections.defaultdict(list)
    for qid, hc, hs, he, _, _ in w_rows:
        w_by_qc[(qid, hc)].append((hs, he))
    t_by_qc: Dict[Tuple[str, str], List[Tuple[int, int]]] = collections.defaultdict(list)
    for qid, hc, hs, he, _, _ in t_rows:
        t_by_qc[(qid, hc)].append((hs, he))

    def is_recovered(rid: str, idx_map: Dict[Tuple[str, str], List[Tuple[int, int]]]) -> bool:
        r = ref_by_id[rid]
        bt = str(h_ref[rid]["best_target"])
        rc, rb, re_p, rst = str(r["contig"]), int(r["start"]), int(r["end"]), str(r["strand"])
        rlen = re_p - rb + 1
        for hs, he in idx_map.get((bt, rc), ()):
            h_strand = "+" if hs <= he else "-"
            if h_strand != rst:
                continue
            # Exact reading-frame check relative to the 5' start coordinate of the reference CDS
            if rst == "+" and ((hs - rb) % 3) != 0:
                continue
            if rst == "-" and ((re_p - hs) % 3) != 0:
                continue
            lo, hi = (hs, he) if hs <= he else (he, hs)
            ov = min(hi, re_p) - max(lo, rb) + 1
            if ov >= 0.5 * rlen:
                return True
        return False

    strata_names = [
        "all",
        "accessory_plasmid",
        "chromosome",
        "censor_risk",
        "non_censored",
        "accessory_non_censored",
        "accessory_censor_risk",
        "chromosome_non_censored",
        "chromosome_censor_risk",
    ]
    tables: Dict[str, Dict[str, int]] = {
        nm: {"n_missed": 0, "both": 0, "tiled_only": 0, "whole_only": 0, "neither": 0, "whole_total": 0, "tiled_total": 0}
        for nm in strata_names
    }

    for rid in sorted(missed_ids):
        r = ref_by_id[rid]
        bt = str(h_ref[rid]["best_target"])
        rc = str(r["contig"])
        is_acc = bool(h_ref[rid]["is_accessory"])
        # Full-H_ref censor_risk: >=2 H_ref loci on the SAME replicon share best_target (called OR missed!)
        is_cr = all_href_pair_cnt[(bt, rc)] > 1
        w_ok = is_recovered(rid, w_by_qc)
        t_ok = is_recovered(rid, t_by_qc)

        tags = [
            "all",
            "accessory_plasmid" if is_acc else "chromosome",
            "censor_risk" if is_cr else "non_censored",
            f"{'accessory' if is_acc else 'chromosome'}_{'censor_risk' if is_cr else 'non_censored'}",
        ]
        for tg in tags:
            row = tables[tg]
            row["n_missed"] += 1
            if w_ok:
                row["whole_total"] += 1
            if t_ok:
                row["tiled_total"] += 1
            if w_ok and t_ok:
                row["both"] += 1
            elif t_ok and not w_ok:
                row["tiled_only"] += 1
            elif w_ok and not t_ok:
                row["whole_only"] += 1
            else:
                row["neither"] += 1

    return tables


def evaluate_single_genome(
    acc: str,
    dl_info: Dict[str, object],
    scansion_bin: Path,
    work_dir: Path,
    target_db_dir: Optional[Path],
    target_faa: Optional[Path],
    seed_shuffle: int,
    run_invariance: bool,
    threads: int,
) -> Dict[str, object]:
    """Full Module 1 evaluation of one assembly."""
    fna = Path(str(dl_info["fna"]))
    gff = Path(str(dl_info["gff"]))
    seq_rep = fna.parent / "sequence_report.jsonl"
    order, seqs, headers = read_fasta(fna)
    contig_lens = {c: len(seqs[c]) for c in order}
    primary_chr, rep_info = classify_replicons(order, seqs, headers, seq_rep)
    refs, excl_counts, ann_ivs, excluded_cds, ann_prov = parse_pgap_gff3_strict(gff, contig_lens)

    gwork = work_dir / acc
    gwork.mkdir(parents=True, exist_ok=True)

    # 1. Full-assembly gene callers
    callers: Dict[str, Tuple[List[Tuple[str, int, int, str]], float]] = {}
    for mode in ("universal", "ab-initio"):
        preds, dt = run_scansion_cli(scansion_bin, fna, gwork / f"scansion_{mode}.gff3", model_mode=mode, threads=threads)
        callers[f"scansion_{mode}"] = (preds, dt)
    p_single, dt_ps = run_pyrodigal_calls(order, seqs, meta=False)
    p_meta, dt_pm = run_pyrodigal_calls(order, seqs, meta=True)
    callers["pyrodigal_single"] = (p_single, dt_ps)
    callers["pyrodigal_meta"] = (p_meta, dt_pm)

    strata_contigs: Dict[str, Set[str]] = {
        "all": set(order),
        "primary_chr": {c for c, x in rep_info.items() if x["replicon_class"] == "primary_chr"},
        "secondary_chr": {c for c, x in rep_info.items() if x["replicon_class"] == "secondary_chr"},
        "large_plasmid": {c for c, x in rep_info.items() if x["replicon_class"] == "large_plasmid"},
        "small_plasmid": {c for c, x in rep_info.items() if x["replicon_class"] == "small_plasmid"},
        "plasmid_all": {c for c, x in rep_info.items() if x["is_accessory_plasmid"]},
        "plasmid_dgc_ge3": {c for c, x in rep_info.items() if x["is_accessory_plasmid"] and x["abs_delta_gc_ge3"]},
        "plasmid_dgc_lt3": {c for c, x in rep_info.items() if x["is_accessory_plasmid"] and not x["abs_delta_gc_ge3"]},
    }

    caller_scores: Dict[str, object] = {}
    for cname, (preds, dt) in callers.items():
        st_scores: Dict[str, Any] = {}
        for sname, cset in strata_contigs.items():
            if not cset:
                st_scores[sname] = None
            else:
                sc = score_strict_1to1(refs, preds, cset, excluded_cds=excluded_cds)
                st_scores[sname] = None if sc is None else {k: v for k, v in sc.items() if k != "matched_stop_ref_ids"}
        caller_scores[cname] = {"wall_s": round(dt, 3), "strata": st_scores}

    # 2. Three-input plasmid isolation arm (single_plasmid_standalone vs all_plasmids_no_chr vs full_assembly)
    plasmid_contigs = [c for c in order if rep_info[c]["is_accessory_plasmid"]]
    plasmid_isolation: Dict[str, Any] = {"n_accessory_plasmids": len(plasmid_contigs), "modes": {}}
    if plasmid_contigs:
        for mode in ("universal", "ab-initio"):
            per_plasmid: Dict[str, Any] = {}
            single_all_preds: List[Tuple[str, int, int, str]] = []
            for pc in plasmid_contigs:
                p_fa = gwork / f"single_{mode}_{pc}.fna"
                write_fasta(p_fa, [(pc, seqs[pc])])
                p_preds, p_dt = run_scansion_cli(scansion_bin, p_fa, gwork / f"single_{mode}_{pc}.gff3", model_mode=mode, threads=threads)
                single_all_preds.extend(p_preds)
                sc_single = score_strict_1to1(refs, p_preds, {pc}, excluded_cds=excluded_cds)
                sc_joint = score_strict_1to1(refs, callers[f"scansion_{mode}"][0], {pc}, excluded_cds=excluded_cds)
                per_plasmid[pc] = {
                    "length": int(rep_info[pc]["length"]),
                    "delta_gc_pp": float(rep_info[pc]["delta_gc_pp"]),
                    "zero_predicted_calls": len(p_preds) == 0,
                    "wall_s": round(p_dt, 3),
                    "single_plasmid": None if sc_single is None else {k: v for k, v in sc_single.items() if k != "matched_stop_ref_ids"},
                    "full_assembly": None if sc_joint is None else {k: v for k, v in sc_joint.items() if k != "matched_stop_ref_ids"},
                }
            # All plasmids concatenated WITHOUT chromosome
            if len(plasmid_contigs) >= 2:
                ap_fa = gwork / f"all_plasmids_{mode}.fna"
                write_fasta(ap_fa, [(pc, seqs[pc]) for pc in plasmid_contigs])
                ap_preds, ap_dt = run_scansion_cli(
                    scansion_bin, ap_fa, gwork / f"all_plasmids_{mode}.gff3", model_mode=mode, threads=threads
                )
                sc_ap = score_strict_1to1(refs, ap_preds, set(plasmid_contigs), excluded_cds=excluded_cds)
                all_pl_no_chr = {
                    "same_as_single_plasmid": False,
                    "zero_predicted_calls": len(ap_preds) == 0,
                    "wall_s": round(ap_dt, 3),
                    "plasmid_all": None if sc_ap is None else {k: v for k, v in sc_ap.items() if k != "matched_stop_ref_ids"},
                }
            else:
                only_pc = plasmid_contigs[0]
                all_pl_no_chr = {
                    "same_as_single_plasmid": True,
                    "zero_predicted_calls": per_plasmid[only_pc]["zero_predicted_calls"],
                    "wall_s": per_plasmid[only_pc]["wall_s"],
                    "plasmid_all": per_plasmid[only_pc]["single_plasmid"],
                }
            sc_single_agg = score_strict_1to1(refs, single_all_preds, set(plasmid_contigs), excluded_cds=excluded_cds)
            plasmid_isolation["modes"][f"scansion_{mode}"] = {
                "n_single_plasmid_zero_predicted_calls": sum(1 for x in per_plasmid.values() if x["zero_predicted_calls"]),
                "per_plasmid": per_plasmid,
                "single_plasmid_pooled": None if sc_single_agg is None else {k: v for k, v in sc_single_agg.items() if k != "matched_stop_ref_ids"},
                "all_plasmids_no_chr": all_pl_no_chr,
            }

    # 3. Negative controls: standalone AND spiked into host assembly
    shuf_src_contig = next((c for c in order if rep_info[c]["is_accessory_plasmid"]), primary_chr)
    shuf_src_seq = seqs[shuf_src_contig][: min(50_000, len(seqs[shuf_src_contig]))]
    shuf_seq = dinuc_shuffle_exact(shuf_src_seq, seed=seed_shuffle)
    shuf_name = f"CTRL_DINUC_SHUF_{acc}"
    intergenic_recs = extract_native_intergenic_ge1kb(order, seqs, ann_ivs, min_len=1000)[:20]
    intergenic_bp = sum(len(s) for _, s in intergenic_recs)

    neg_controls: Dict[str, object] = {
        "dinuc_shuffle_bp": len(shuf_seq),
        "native_intergenic_count": len(intergenic_recs),
        "native_intergenic_bp": intergenic_bp,
    }
    standalone_fa = gwork / "neg_standalone.fna"
    spiked_fa = gwork / "neg_spiked.fna"
    neg_recs = [(shuf_name, shuf_seq)] + intergenic_recs
    write_fasta(standalone_fa, neg_recs)
    write_fasta(spiked_fa, [(c, seqs[c]) for c in order] + neg_recs)
    intergenic_names = {k for k, _ in intergenic_recs}

    for mode in ("universal", "ab-initio"):
        p_st, _ = run_scansion_cli(scansion_bin, standalone_fa, gwork / f"neg_st_{mode}.gff3", model_mode=mode, threads=threads)
        p_sp, _ = run_scansion_cli(scansion_bin, spiked_fa, gwork / f"neg_sp_{mode}.gff3", model_mode=mode, threads=threads)
        sh_st = sum(1 for p in p_st if p[0] == shuf_name)
        sh_sp = sum(1 for p in p_sp if p[0] == shuf_name)
        ig_st = sum(1 for p in p_st if p[0] in intergenic_names)
        ig_sp = sum(1 for p in p_sp if p[0] in intergenic_names)
        neg_controls[f"scansion_{mode}"] = {
            "standalone_shuf_calls": sh_st,
            "standalone_shuf_calls_per_mb": round(sh_st * 1e6 / max(1, len(shuf_seq)), 2),
            "spiked_shuf_calls": sh_sp,
            "spiked_shuf_calls_per_mb": round(sh_sp * 1e6 / max(1, len(shuf_seq)), 2),
            "standalone_intergenic_calls": ig_st,
            "spiked_intergenic_calls": ig_sp,
            "spiked_intergenic_calls_per_mb": round(ig_sp * 1e6 / max(1, intergenic_bp), 2) if intergenic_bp else None,
        }
    sp_ord = list(order) + [k for k, _ in neg_recs]
    sp_seqs = dict(seqs)
    for k, s in neg_recs:
        sp_seqs[k] = s
    p_pr_sp, _ = run_pyrodigal_calls(sp_ord, sp_seqs, meta=False)
    sh_pr = sum(1 for p in p_pr_sp if p[0] == shuf_name)
    ig_pr = sum(1 for p in p_pr_sp if p[0] in intergenic_names)
    neg_controls["pyrodigal_single_spiked"] = {
        "standalone_note": "pyrodigal_single_requires_host_training_spiked_only",
        "spiked_shuf_calls": sh_pr,
        "spiked_shuf_calls_per_mb": round(sh_pr * 1e6 / max(1, len(shuf_seq)), 2),
        "spiked_intergenic_calls": ig_pr,
        "spiked_intergenic_calls_per_mb": round(ig_pr * 1e6 / max(1, intergenic_bp), 2) if intergenic_bp else None,
    }

    # 4. Invariance checks
    invariance = None
    if run_invariance:
        invariance = {
            mode: evaluate_invariance_genome(
                scansion_bin, order, seqs, rep_info, callers[f"scansion_{mode}"][0], gwork, mode, threads=threads
            )
            for mode in ("universal", "ab-initio")
        }

    # 5. Downstream PARALLAX propagation audit
    propagation = None
    if target_db_dir is not None and target_faa is not None:
        ref_faa = gwork / "pgap_ref.faa"
        ref_recs = []
        ref_by_id: Dict[str, Dict[str, object]] = {}
        for r in refs:
            c, b, e, st = str(r["contig"]), int(r["start"]), int(r["end"]), str(r["strand"])
            dna = seqs[c][b - 1 : e]
            if st == "-":
                dna = revcomp(dna)
            pep = translate_cds_11(dna)
            if len(pep) >= 20:
                rid = str(r["id"])
                ref_recs.append((rid, pep))
                ref_by_id[rid] = r
        write_fasta(ref_faa, ref_recs)
        ref_hits, ref_at_cap = run_parallax_fast_blastp(ref_faa, target_db_dir, gwork / "ref_blastp.tsv")

        h_ref: Dict[str, Dict[str, object]] = {}
        for rid, hlist in ref_hits.items():
            best = min(hlist, key=lambda t: (t[2], -t[3], t[0]))
            pid = best[1]
            ibin = "lt35" if pid < 35.0 else ("35_60" if pid < 60.0 else "ge60")
            h_ref[rid] = {
                "best_target": best[0],
                "all_targets": {t[0] for t in hlist},
                "pident": pid,
                "id_bin": ibin,
                "replicon_class": rep_info[str(ref_by_id[rid]["contig"])]["replicon_class"],
                "is_accessory": bool(rep_info[str(ref_by_id[rid]["contig"])]["is_accessory_plasmid"]),
            }

        # Reversed-protein decoy hit rate
        decoy_faa = gwork / "pgap_decoy_rev.faa"
        write_fasta(decoy_faa, [(f"rev_{rid}", pep[::-1]) for rid, pep in ref_recs])
        decoy_hits, decoy_at_cap = run_parallax_fast_blastp(decoy_faa, target_db_dir, gwork / "decoy_blastp.tsv")
        decoy_rate = len(decoy_hits) / max(1, len(ref_recs))

        caller_prop: Dict[str, object] = {}
        missed_by_caller: Dict[str, Set[str]] = {}
        for cname in ("scansion_universal", "scansion_ab-initio", "pyrodigal_single"):
            preds = sorted(set(callers[cname][0]))
            pred_faa = gwork / f"{cname}.faa"
            p_recs = []
            stop_to_pids: Dict[Tuple[str, str, int], List[str]] = collections.defaultdict(list)
            for idx_p, (c, b, e, st) in enumerate(preds):
                dna = seqs[c][b - 1 : e]
                if st == "-":
                    dna = revcomp(dna)
                pep = translate_cds_11(dna)
                if len(pep) >= 20:
                    pid_s = f"p{idx_p}"
                    p_recs.append((pid_s, pep))
                    stop_pos = e if st == "+" else b
                    stop_to_pids[(c, st, stop_pos)].append(pid_s)
            write_fasta(pred_faa, p_recs)
            c_hits, c_at_cap = run_parallax_fast_blastp(pred_faa, target_db_dir, gwork / f"{cname}_blastp.tsv")

            buckets: Dict[str, Dict[str, int]] = collections.defaultdict(
                lambda: {"n_href": 0, "matched_stop": 0, "retained_hit": 0, "lost_unmatched_cds": 0, "lost_matched_cds": 0}
            )
            unmatched_href_ids: List[str] = []
            for rid, hinfo in h_ref.items():
                r = ref_by_id[rid]
                key = (str(r["contig"]), str(r["strand"]), int(r["stop_pos"]))
                cands = stop_to_pids.get(key, [])
                matched = len(cands) > 0
                retained = False
                if matched:
                    for pid_s in cands:
                        tset = {t[0] for t in c_hits.get(pid_s, [])}
                        if tset & hinfo["all_targets"]:
                            retained = True
                            break
                else:
                    unmatched_href_ids.append(rid)

                tags = ["all", "accessory_plasmid" if hinfo["is_accessory"] else "chromosome", f"bin_{hinfo['id_bin']}"]
                for tg in tags:
                    bkt = buckets[tg]
                    bkt["n_href"] += 1
                    if matched:
                        bkt["matched_stop"] += 1
                        if retained:
                            bkt["retained_hit"] += 1
                        else:
                            bkt["lost_matched_cds"] += 1
                    else:
                        bkt["lost_unmatched_cds"] += 1

            missed_by_caller[cname] = set(unmatched_href_ids)
            caller_prop[cname] = {
                "blastp_queries_at_cap": c_at_cap,
                "buckets": dict(buckets),
                "n_unmatched_href": len(unmatched_href_ids),
                "unmatched_href_ids_sample": unmatched_href_ids[:20],
            }

        # Whole-replicon vs 10kb overlapping-tile PARALLAX tblastn (union of missed scansion_universal + ab-initio)
        all_href_pair_cnt = collections.Counter(
            (str(h_ref[rid]["best_target"]), str(ref_by_id[rid]["contig"])) for rid in h_ref
        )
        union_missed = missed_by_caller["scansion_universal"] | missed_by_caller["scansion_ab-initio"]
        tblastn_out: Dict[str, Any] = {
            "max_target_seqs": PARALLAX_MAX_TARGET_SEQS,
            "censor_risk_definition": "all_href_loci_on_same_replicon_sharing_best_target_gt_1",
            "recovery_criterion": "exact_strand_and_reading_frame_and_ge50pct_ref_overlap",
            "whole_queries_at_cap": 0,
            "tiled_queries_at_cap": 0,
            "callers": {},
        }
        if union_missed:
            needed_targets = {str(h_ref[rid]["best_target"]) for rid in union_missed}
            t_ord, t_seqs, _ = read_fasta(target_faa)
            sub_tfaa = gwork / "missed_targets.faa"
            write_fasta(sub_tfaa, [(k, t_seqs[k]) for k in t_ord if k in needed_targets])

            w_rows, w_cap = run_parallax_fast_tblastn_overlap(sub_tfaa, fna, gwork / "tblastn_whole.tsv")
            tile_fa = gwork / "genome_tiles10k.fna"
            tile_recs = []
            tile_meta: Dict[str, Tuple[str, int]] = {}
            for c in order:
                s = seqs[c]
                L = len(s)
                if L <= 10_000:
                    tname = f"{c}__0"
                    tile_recs.append((tname, s))
                    tile_meta[tname] = (c, 0)
                else:
                    for off in range(0, L, 5_000):
                        tname = f"{c}__{off}"
                        tile_recs.append((tname, s[off : min(L, off + 10_000)]))
                        tile_meta[tname] = (c, off)
                        if off + 10_000 >= L:
                            break
            write_fasta(tile_fa, tile_recs)
            t_rows_raw, t_cap = run_parallax_fast_tblastn_overlap(sub_tfaa, tile_fa, gwork / "tblastn_tiled.tsv")
            t_rows = []
            for qid, tname, ss, se, ev, bs in t_rows_raw:
                orig_c, off = tile_meta[tname]
                t_rows.append((qid, orig_c, ss + off, se + off, ev, bs))

            tblastn_out["whole_queries_at_cap"] = w_cap
            tblastn_out["tiled_queries_at_cap"] = t_cap
            for cname in ("scansion_universal", "scansion_ab-initio"):
                tblastn_out["callers"][cname] = _evaluate_tblastn_2x2(
                    missed_by_caller[cname], ref_by_id, h_ref, all_href_pair_cnt, w_rows, t_rows
                )

        propagation = {
            "max_target_seqs": PARALLAX_MAX_TARGET_SEQS,
            "ref_blastp_queries_at_cap": ref_at_cap,
            "decoy_blastp_queries_at_cap": decoy_at_cap,
            "n_pgap_translated_ge20aa": len(ref_recs),
            "n_href_total": len(h_ref),
            "n_href_accessory": sum(1 for v in h_ref.values() if v["is_accessory"]),
            "decoy_reversed_hits": len(decoy_hits),
            "decoy_reversed_hit_rate": round(decoy_rate, 6),
            "callers": caller_prop,
            "tblastn_translated_recovery": tblastn_out,
        }

    return {
        "accession": acc,
        "status": "ok",
        "sha256_fna": dl_info["sha256_fna"],
        "sha256_gff": dl_info["sha256_gff"],
        "annotation_provenance": ann_prov,
        "primary_chr": primary_chr,
        "replicons": rep_info,
        "pgap_valid_cds": len(refs),
        "pgap_exclusions": excl_counts,
        "callers": caller_scores,
        "plasmid_isolation": plasmid_isolation,
        "negative_controls": neg_controls,
        "invariance": invariance,
        "propagation": propagation,
    }


def _run_cohort(
    genomes: Sequence[Dict[str, Any]],
    inv_accs: Set[str],
    base_seed: int,
    scansion_bin: Path,
    dl_dir: Path,
    run_dir: Path,
    ckpt_dir: Path,
    threads: int,
    dl_log: List[Dict[str, Any]],
    ckpt_provenance: Dict[str, Any],
) -> Tuple[List[Dict[str, Any]], Dict[str, object]]:
    from parallax import fast_cpu as fc

    dls: Dict[str, Dict[str, object]] = {}
    proteomes: Dict[str, List[Tuple[str, str]]] = {}
    dl_errors: Dict[str, str] = {}

    for g in genomes:
        acc = g["accession"]
        try:
            dls[acc] = download_ncbi_assembly(acc, dl_dir, dl_log)
            ord_p, seqs_p, _ = read_fasta(Path(str(dls[acc]["faa"])))
            proteomes[acc] = [(f"{acc}|{k}", seqs_p[k]) for k in ord_p if len(seqs_p[k]) >= 20]
        except Exception as exc:
            dl_errors[acc] = f"{type(exc).__name__}: {exc}"

    results: List[Dict[str, Any]] = []
    ckpt_dir.mkdir(parents=True, exist_ok=True)
    for idx, g in enumerate(genomes):
        acc = g["accession"]
        ckpt_path = ckpt_dir / f"{acc}.json"
        cached_obj = load_valid_ckpt(ckpt_path, ckpt_provenance)
        if cached_obj is not None:
            results.append(cached_obj)
            continue
        if acc in dl_errors:
            rec: Dict[str, Any] = {"accession": acc, "status": "unscorable", "error": dl_errors[acc]}
            save_ckpt(ckpt_path, rec, ckpt_provenance)
            results.append(rec)
            continue

        db_faa = run_dir / f"db_minus_{acc}.faa"
        db_dir = run_dir / f"db_minus_{acc}"
        try:
            other_recs = [rec for k_acc, recs in proteomes.items() if k_acc != acc for rec in recs]
            write_fasta(db_faa, other_recs)
            fc.makedb_aa_only(db_faa, db_dir, quiet=True)
            res_g = evaluate_single_genome(
                acc,
                dls[acc],
                scansion_bin,
                run_dir,
                target_db_dir=db_dir,
                target_faa=db_faa,
                seed_shuffle=base_seed + idx,
                run_invariance=(acc in inv_accs),
                threads=threads,
            )
            res_g["target_db_n_proteins"] = len(other_recs)
            res_g["target_db_source_genomes"] = sorted(k_acc for k_acc in proteomes if k_acc != acc)
        except Exception as exc:
            res_g = {"accession": acc, "status": "unscorable", "error": f"{type(exc).__name__}: {exc}"}
        finally:
            shutil.rmtree(db_dir, ignore_errors=True)
            db_faa.unlink(missing_ok=True)
        save_ckpt(ckpt_path, res_g, ckpt_provenance)
        results.append(res_g)

    first_ok = next((g["accession"] for g in genomes if g["accession"] in dls), None)
    pb_audit = (
        check_panbiota_contract(Path(str(dls[first_ok]["fna"])), Path(str(dls[first_ok]["faa"])), run_dir, threads=threads)
        if first_ok
        else {"status": "skipped_no_genome"}
    )
    return results, pb_audit


def main() -> None:
    ap = argparse.ArgumentParser(description="Module 1 prokaryotic handoff runner (v1.1.3).")
    ap.add_argument("--mode", choices=("dryrun", "blind"), required=True)
    ap.add_argument(
        "--approved-protocol-sha256",
        type=str,
        default="",
        help="Required for --mode blind: must match SHA-256 of frozen PROTOCOL_v1.1.3.md.",
    )
    ap.add_argument("--threads", type=int, default=2, help="Threads for SCANSION/PANBIOTA (default 2 for low-impact runs).")
    ap.add_argument("--work-dir", type=Path, required=True)
    ap.add_argument("--out-json", type=Path, required=True)
    args = ap.parse_args()

    spec = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    proto_sha = sha256_file(PROTOCOL_PATH) if PROTOCOL_PATH.is_file() else ""
    if args.mode == "blind":
        if not args.approved_protocol_sha256 or args.approved_protocol_sha256.strip().lower() != proto_sha.lower():
            raise SystemExit(
                f"REFUSED: --mode blind requires --approved-protocol-sha256 matching PROTOCOL_v1.1.3.md ({proto_sha})."
            )

    scansion_bin = Path(sys.executable).parent / "scansion"
    if not scansion_bin.is_file():
        raise SystemExit(f"scansion CLI not found at {scansion_bin}")

    dl_dir = args.work_dir / "downloads"
    run_dir = args.work_dir / "runs"
    ckpt_dir = args.work_dir / "checkpoints"
    dl_dir.mkdir(parents=True, exist_ok=True)
    run_dir.mkdir(parents=True, exist_ok=True)
    ckpt_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.perf_counter()
    dl_log: List[Dict[str, Any]] = []
    base_seed = int(spec["deterministic_seeds"]["module1_dinuc_shuffle_base"])
    script_hashes = {
        "m1_runner.py": sha256_file(Path(__file__).resolve()),
        "cohort_spec_v1.1.3.json": sha256_file(MANIFEST_PATH),
    }
    ckpt_provenance = {"protocol_sha256": proto_sha, "script_hashes": script_hashes, "mode": args.mode}

    if args.mode == "dryrun":
        genomes = list(spec["module1_nonblind_dryrun_controls"])
        inv_accs = {genomes[0]["accession"]}
        mode_tag = "dryrun_nonblind_2genome_rehearsal"
    else:
        genomes = list(spec["module1_blind_genomes"])
        inv_accs = set(spec["module1_rules"]["invariance_accessions"])
        mode_tag = "blind_holdout_v1.1.3"

    results, pb_audit = _run_cohort(
        genomes, inv_accs, base_seed, scansion_bin, dl_dir, run_dir, ckpt_dir, args.threads, dl_log, ckpt_provenance
    )

    payload = {
        "mode": mode_tag,
        "protocol_version": spec["protocol_version"],
        "protocol_sha256": proto_sha,
        "script_hashes": script_hashes,
        "threads": args.threads,
        "timeout_s": SUBPROCESS_TIMEOUT_S,
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "platform": platform.platform(),
        "python": sys.version.split()[0],
        "download_log": dl_log,
        "panbiota_contract": pb_audit,
        "genomes": results,
    }
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print(f"Module 1 ({args.mode}) complete in {payload['elapsed_s']}s -> {args.out_json}", flush=True)


if __name__ == "__main__":
    main()
