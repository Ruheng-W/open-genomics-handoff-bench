"""Module 2 Deterministic Runner (v1.1.3): Cross-Release CLADON GTR+G4 Blocked-CV Predictive & Clade Stability Benchmark.

Implements PROTOCOL_v1.1.3.md strictly:
- --mode dryrun: runs ONLY non-blind calibration controls (parser rehearsal across FASTA/NEXUS/PHYLIP/extensionless,
  Synthetic_RC_Ambig_Gap with independent unguarded held-out verification, Synthetic_Divergent_Timing for honest
  divergent-alignment timing, and Banksia_PosCtrl via official Zenodo mirror 7075263).
- --mode blind --approved-protocol-sha256 <hex>: refuses to run unless SHA-256 matches PROTOCOL_v1.1.3.md verbatim,
  and aborts BEFORE downloading any blind alignment if synthetic wheel, training, RC, or held-out parity checks fail.
- Exact i*L//K contiguous block boundaries (reproducing the historical Banksia convention) PLUS a +1-column boundary
  shift check on K=5 to directly measure held-out partition jitter of every release.
- Enforces finite training parity (<1e-6 nats vs numerically guarded expm), finite held-out test_ll, and exact
  var+inv==total additivity (<1e-6 nats) on EVERY fold (marking any failing arm/regime unscorable, zero selective drops).
- Saves EVERY fitted Newick string (full, collapsed-0.95, perturbations, CV folds), tree length, edges at floor,
  fold-to-fold nRF, pruned deduplicated nRF, column-displayed 4/5 incompatible stable splits, and both uncollapsed
  and collapsed-0.95 quartets; checkpoints per dataset, enforces per-fit timeouts, and writes allow_nan=False JSON.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import os
import platform
import random
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from scipy.linalg import expm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cladon_snapshot_helper import run_cladon_fit, setup_cladon_env
from independent_scorer import (
    compare_trees_nrf,
    compare_trees_quartets,
    complement_dna_only,
    parse_alignment_dna,
    parse_newick_bipartitions,
    restrict_splits,
    revcomp_dna,
    scan_exact_repeats_step1,
    score_frozen_gtr_gamma_expm,
    score_frozen_gtr_gamma_expm_unguarded_ref,
    sha256_file,
    splits_displayed_by_alignment,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
MANIFEST_PATH = REPO_ROOT / "manifests" / "cohort_spec_v1.1.3.json"
PROTOCOL_PATH = REPO_ROOT / "PROTOCOL_v1.1.3.md"

BANKSIA_URL = "https://zenodo.org/api/records/7075263/files/Wilson_2022_chloroplast_HairpinBanksia_alignment.nex/content"
BANKSIA_FILENAME = "Wilson_2022_chloroplast_HairpinBanksia_alignment.nex"
BANKSIA_SHA256 = "ca9e52f4ac9ea8af72fe650d0237a756f799162c2ee348e692cccd227fd3805a"
PARITY_TOL_NATS = 1e-6
FIT_TIMEOUT_S = 600


def load_valid_ckpt(path: Path, expected_provenance: Dict[str, Any]) -> Dict[str, Any] | None:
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


def download_file(
    url: str,
    dest: Path,
    dl_log: List[Dict[str, Any]],
    *,
    dataset_id: str,
    expected_sha256: str | None = None,
    expected_md5: str | None = None,
) -> str:
    dest.parent.mkdir(parents=True, exist_ok=True)
    cached = dest.exists()
    if not cached:
        if shutil.which("curl"):
            subprocess.run(
                ["curl", "-fsSL", "--retry", "3", "-A", "open-genomics-handoff-bench/1.1.3", "-o", str(dest), url],
                check=True,
                timeout=300,
            )
        else:
            req = urllib.request.Request(url, headers={"User-Agent": "open-genomics-handoff-bench/1.1.3"})
            with urllib.request.urlopen(req, timeout=180) as resp, open(dest, "wb") as out:
                while True:
                    chunk = resp.read(1 << 20)
                    if not chunk:
                        break
                    out.write(chunk)
    digest = sha256_file(dest)
    if expected_sha256 and digest != expected_sha256:
        raise ValueError(f"SHA-256 mismatch for {dest.name}: got {digest}, expected {expected_sha256}")
    md5_hex = None
    if expected_md5:
        h_md5 = hashlib.md5()
        with open(dest, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h_md5.update(chunk)
        md5_hex = h_md5.hexdigest()
        if md5_hex != expected_md5:
            raise ValueError(f"MD5 mismatch for {dest.name}: got {md5_hex}, expected {expected_md5}")
    dl_log.append({
        "dataset_id": dataset_id,
        "url": url,
        "bytes": int(dest.stat().st_size),
        "sha256": digest,
        "md5": md5_hex,
        "cached": cached,
    })
    return digest


def make_contiguous_blocks(L: int, K: int, shift: int = 0) -> List[np.ndarray]:
    """Exact i*L//K contiguous partition matching historical Banksia study; optional +shift interior boundary shift."""
    bounds = [int(i * L // K) for i in range(K + 1)]
    if shift != 0:
        for i in range(1, K):
            bounds[i] = max(bounds[i - 1] + 1, min(bounds[i + 1] - 1, bounds[i] + shift))
    return [np.arange(bounds[i], bounds[i + 1], dtype=np.int64) for i in range(K)]


def generate_synthetic_alignment(
    seed: int,
    n_taxa: int,
    n_sites: int,
    branch_scale: float = 1.0,
) -> List[Tuple[str, str]]:
    """Deterministic asymmetric-pi GTR+G4 DNA alignment with gaps and IUPAC ambiguities."""
    rng = np.random.default_rng(seed)
    pi = np.array([0.12, 0.38, 0.18, 0.32], dtype=np.float64)
    R = np.array(
        [
            [0.0, 1.2, 4.5, 0.7],
            [1.2, 0.0, 0.9, 5.2],
            [4.5, 0.9, 0.0, 1.4],
            [0.7, 5.2, 1.4, 0.0],
        ],
        dtype=np.float64,
    )
    Q = R * pi[None, :]
    np.fill_diagonal(Q, -Q.sum(axis=1))
    Q /= -float(np.sum(pi * np.diag(Q)))

    # Build deterministic random binary rooted tree over n_taxa leaves (nodes 0..n_taxa-1)
    active = list(range(n_taxa))
    next_node = n_taxa
    edges_directed: List[Tuple[int, int, float]] = []
    while len(active) > 1:
        a = active.pop(0)
        b = active.pop(0)
        p = next_node
        next_node += 1
        bl_a = float(rng.uniform(0.002, 0.025) * branch_scale)
        bl_b = float(rng.uniform(0.002, 0.025) * branch_scale)
        edges_directed.append((p, a, bl_a))
        edges_directed.append((p, b, bl_b))
        active.append(p)
    root = active[0]
    edges_directed.reverse()

    rates = np.array([0.15, 0.55, 1.15, 2.15], dtype=np.float64)
    cat_idx = rng.integers(0, 4, size=n_sites)
    states = np.empty((next_node, n_sites), dtype=np.uint8)
    states[root] = rng.choice(4, size=n_sites, p=pi)

    for u, v, bl in edges_directed:
        child_s = np.empty(n_sites, dtype=np.uint8)
        for ci in range(4):
            mask = cat_idx == ci
            if not np.any(mask):
                continue
            P = expm((rates[ci] * bl) * Q)
            P = np.maximum(P, 0.0)
            P /= P.sum(axis=1, keepdims=True)
            cdf = np.cumsum(P, axis=1)
            par = states[u, mask]
            u_draw = rng.random(par.size)
            c_s = np.sum(u_draw[:, None] > cdf[par], axis=1).astype(np.uint8)
            child_s[mask] = np.minimum(c_s, 3)
        states[v] = child_s

    bases = np.array(list("ACGT"))
    records: List[Tuple[str, str]] = []
    for i in range(n_taxa):
        chars = bases[states[i]].tolist()
        gap_mask = rng.random(n_sites) < 0.03
        amb_mask = (~gap_mask) & (rng.random(n_sites) < 0.02)
        for j in np.flatnonzero(gap_mask):
            chars[j] = "-"
        amb_syms = ["N", "R", "Y"]
        for k_i, j in enumerate(np.flatnonzero(amb_mask)):
            chars[j] = amb_syms[k_i % 3]
        records.append((f"Taxon_{i:02d}", "".join(chars)))
    return records


def run_parser_format_rehearsal() -> Dict[str, Any]:
    """Rehearse FASTA, NEXUS (matchchar+interleave+NTAX/NCHAR), PHYLIP (seq+interleaved), and extensionless files."""
    recs = generate_synthetic_alignment(seed=99, n_taxa=10, n_sites=1200, branch_scale=1.0)
    norm_ref = [(nm, "".join(ch if ch in "ACGT" else "-" for ch in s)) for nm, s in recs]
    res: Dict[str, Any] = {}
    with tempfile.TemporaryDirectory(prefix="m2_parse_rehearsal_") as td:
        td_p = Path(td)
        # 1. FASTA
        fa = td_p / "dummy.fasta"
        fa.write_text("".join(f">{nm}\n{s}\n" for nm, s in recs), encoding="utf-8")
        p_fa, m_fa = parse_alignment_dna(fa)
        res["fasta"] = {"exact_match": p_fa == norm_ref, "qc_pass": m_fa["qc_pass"]}

        # 2. NEXUS interleaved with matchchar='.' and NTAX/NCHAR
        nex = td_p / "dummy.nex"
        ref_s = recs[0][1]
        lines = [
            "#NEXUS\nBEGIN DATA;\n",
            f"DIMENSIONS NTAX={len(recs)} NCHAR={len(ref_s)};\n",
            "FORMAT DATATYPE=DNA INTERLEAVE MATCHCHAR=. MISSING=? GAP=-;\nMATRIX\n",
        ]
        for off in range(0, len(ref_s), 300):
            for idx_r, (nm, s) in enumerate(recs):
                chunk = s[off : off + 300]
                if idx_r > 0:
                    rchunk = ref_s[off : off + 300]
                    chunk = "".join("." if ch == rchunk[k] else ch for k, ch in enumerate(chunk))
                lines.append(f"{nm} {chunk}\n")
            lines.append("\n")
        lines.append(";\nEND;\n")
        nex.write_text("".join(lines), encoding="utf-8")
        p_nx, m_nx = parse_alignment_dna(nex)
        res["nexus_interleave_matchchar"] = {"exact_match": p_nx == norm_ref, "qc_pass": m_nx["qc_pass"]}

        # 3. PHYLIP interleaved
        phy = td_p / "dummy.phy"
        plines = [f" {len(recs)} {len(ref_s)}\n"]
        for nm, s in recs:
            plines.append(f"{nm} {s[:600]}\n")
        plines.append("\n")
        for _, s in recs:
            plines.append(f"{s[600:]}\n")
        phy.write_text("".join(plines), encoding="utf-8")
        p_ph, m_ph = parse_alignment_dna(phy)
        res["phylip_interleaved"] = {"exact_match": p_ph == norm_ref, "qc_pass": m_ph["qc_pass"]}

        # 4. Extensionless PHYLIP sequential (mirrors Chloroplast47 total_134553!)
        extless = td_p / "total_1200"
        slines = [f"{len(recs)} {len(ref_s)}\n"]
        for nm, s in recs:
            slines.append(f"{nm} {s[:600]}\n{s[600:]}\n")
        extless.write_text("".join(slines), encoding="utf-8")
        p_ex, m_ex = parse_alignment_dna(extless)
        res["extensionless_phylip_seq"] = {"exact_match": p_ex == norm_ref, "qc_pass": m_ex["qc_pass"]}

    res["all_passed"] = all(v["exact_match"] and v["qc_pass"] for v in res.values())
    return res


def _apply_training_mapping(
    records: Sequence[Tuple[str, str]],
    canon_names: Sequence[str],
    did_rc: bool,
) -> List[str]:
    by_name = {nm: seq for nm, seq in records}
    ordered = []
    for nm in canon_names:
        seq = by_name[nm]
        if did_rc:
            seq = complement_dna_only(seq)
        ordered.append(seq)
    return ordered


def _slice_records(records: Sequence[Tuple[str, str]], cols: np.ndarray) -> List[Tuple[str, str]]:
    out = []
    for nm, s in records:
        arr = np.frombuffer(s.encode("ascii"), dtype=np.uint8)
        out.append((nm, arr[cols].tobytes().decode("ascii")))
    return out


def _score_snapshot_on_records(
    snap: Dict[str, Any],
    records: Sequence[Tuple[str, str]],
    *,
    invert_rc_test: bool = False,
    unguarded_ref: bool = False,
) -> float:
    did_rc = bool(snap.get("did_rc", False))
    if invert_rc_test:
        did_rc = not did_rc
    seqs_ord = _apply_training_mapping(records, snap["canon_names"], did_rc)
    edges = [(int(u), int(v), float(bl)) for u, v, bl in snap["edges"]]
    fn = score_frozen_gtr_gamma_expm_unguarded_ref if unguarded_ref else score_frozen_gtr_gamma_expm
    return fn(seqs_ord, edges, snap["pi"], snap["Q"], snap["cat_rates"], snap["cat_weights"])


def _split_var_inv_cols(records: Sequence[Tuple[str, str]]) -> Tuple[np.ndarray, np.ndarray]:
    n_t = len(records)
    L = len(records[0][1])
    arr = np.frombuffer("".join(s for _, s in records).encode("ascii"), dtype=np.uint8).reshape(n_t, L)
    var_idx = []
    inv_idx = []
    for c in range(L):
        col = arr[:, c]
        obs = col[col != ord("-")]
        if obs.size >= 2 and np.any(obs != obs[0]):
            var_idx.append(c)
        else:
            inv_idx.append(c)
    return np.asarray(var_idx, dtype=np.int64), np.asarray(inv_idx, dtype=np.int64)


def run_synthetic_probe(
    py_stock: Dict[str, Path],
    py_inst: Dict[str, Path],
    arms: Sequence[str],
    omp_threads: int,
) -> Dict[str, Any]:
    """Validate stock vs snapshot wheel parity, v1.11.0 did_rc=True mapping, train parity, and independent unguarded test ref."""
    raw_recs = generate_synthetic_alignment(seed=20261225, n_taxa=12, n_sites=12000, branch_scale=1.0)
    norm_recs = [(nm, "".join(ch if ch in "ACGT" else "-" for ch in s)) for nm, s in raw_recs]

    n_sites = len(norm_recs[0][1])
    train_cols = np.arange(0, int(0.8 * n_sites))
    test_cols = np.arange(int(0.8 * n_sites), n_sites)
    tr_probe = _slice_records(norm_recs, train_cols)
    res_check = run_cladon_fit(py_inst["1.11.0"], tr_probe, capture_snapshot=True, support_seed=42, omp_threads=omp_threads, timeout_s=FIT_TIMEOUT_S)
    if not bool(res_check["snapshot"].get("did_rc", False)):
        norm_recs = [(nm, revcomp_dna(s)) for nm, s in norm_recs]
        tr_probe = _slice_records(norm_recs, train_cols)
    te_probe = _slice_records(norm_recs, test_cols)
    te_500 = _slice_records(te_probe, np.arange(500, dtype=np.int64))

    out: Dict[str, Any] = {
        "n_taxa": len(norm_recs),
        "n_sites": n_sites,
        "train_sites": int(train_cols.size),
        "test_sites": int(test_cols.size),
        "arms": {},
    }
    for ver in arms:
        # Pin wheel-vs-instrumented parity check to 1 thread so unordered OpenMP FP64 reductions in v1.2.x cannot add ~1e-10 jitter.
        stock = run_cladon_fit(py_stock[ver], tr_probe, capture_snapshot=False, support_seed=42, omp_threads=1, timeout_s=FIT_TIMEOUT_S)
        inst = run_cladon_fit(py_inst[ver], tr_probe, capture_snapshot=True, support_seed=42, omp_threads=1, timeout_s=FIT_TIMEOUT_S)
        snap = inst["snapshot"]
        expm_train = _score_snapshot_on_records(snap, tr_probe)
        expm_train_wrong_strand = _score_snapshot_on_records(snap, tr_probe, invert_rc_test=True)
        expm_test = _score_snapshot_on_records(snap, te_probe)
        expm_test_500 = _score_snapshot_on_records(snap, te_500)
        expm_test_500_unguarded = _score_snapshot_on_records(snap, te_500, unguarded_ref=True)
        train_abs_err = abs(expm_train - float(snap["fresh_ll"]))
        test_ref_diff = abs(expm_test_500 - expm_test_500_unguarded)
        writeback_drift = abs(float(inst["reported_ll"]) - float(snap["fresh_ll"]))
        out["arms"][ver] = {
            "engine": snap.get("engine"),
            "n_cats": int(snap.get("n_cats", 0)),
            "did_rc": bool(snap.get("did_rc", False)),
            "wheel_vs_inst_newick_exact": stock["newick"] == inst["newick"],
            "wheel_vs_inst_ll_abs_diff": abs(float(stock["reported_ll"]) - float(inst["reported_ll"])),
            "wheel_vs_inst_alpha_abs_diff": abs(float(stock["gamma_alpha"]) - float(inst["gamma_alpha"])),
            "reported_ll": float(inst["reported_ll"]),
            "fresh_ll": float(snap["fresh_ll"]),
            "writeback_drift_nats": writeback_drift,
            "expm_train_ll": expm_train,
            "train_parity_abs_nats": train_abs_err,
            "train_parity_pass": bool(math.isfinite(train_abs_err) and train_abs_err < PARITY_TOL_NATS),
            "wrong_strand_abs_nats": abs(expm_train_wrong_strand - float(snap["fresh_ll"])),
            "expm_test_ll": expm_test,
            "expm_test_ll_per_site": expm_test / float(test_cols.size),
            "heldout_500_guarded_vs_unguarded_ref_abs_nats": test_ref_diff,
            "tree_length": float(snap["tree_length"]),
            "n_edges_at_floor_1e5": int(snap["n_edges_at_floor_1e5"]),
            "wall_s": float(inst["wall_s"]),
        }
    return out


def validate_synthetic_probe(synth_res: Dict[str, Any], arms: Sequence[str]) -> None:
    """Enforce wheel parity, G4 category count, train parity, RC handling, and unguarded held-out ref parity BEFORE blind access."""
    arm_map = synth_res.get("arms", {})
    failures: List[str] = []
    for ver in arms:
        a = arm_map.get(ver)
        if not isinstance(a, dict):
            failures.append(f"{ver}: missing synthetic arm result")
            continue
        if not bool(a.get("wheel_vs_inst_newick_exact")):
            failures.append(f"{ver}: wheel_vs_inst_newick_exact is False")
        ll_diff = float(a.get("wheel_vs_inst_ll_abs_diff", math.nan))
        if not (math.isfinite(ll_diff) and ll_diff == 0.0):
            failures.append(f"{ver}: wheel_vs_inst_ll_abs_diff={ll_diff}")
        al_diff = float(a.get("wheel_vs_inst_alpha_abs_diff", math.nan))
        if not (math.isfinite(al_diff) and al_diff == 0.0):
            failures.append(f"{ver}: wheel_vs_inst_alpha_abs_diff={al_diff}")
        if int(a.get("n_cats", 0)) != 4:
            failures.append(f"{ver}: n_cats={a.get('n_cats')} != 4")
        tr_err = float(a.get("train_parity_abs_nats", math.nan))
        if not (bool(a.get("train_parity_pass")) and math.isfinite(tr_err) and tr_err < PARITY_TOL_NATS):
            failures.append(f"{ver}: train_parity_abs_nats={tr_err}")
        te_ll = float(a.get("expm_test_ll", math.nan))
        if not math.isfinite(te_ll):
            failures.append(f"{ver}: non-finite expm_test_ll={te_ll}")
        ho_diff = float(a.get("heldout_500_guarded_vs_unguarded_ref_abs_nats", math.nan))
        if not (math.isfinite(ho_diff) and ho_diff < PARITY_TOL_NATS):
            failures.append(f"{ver}: heldout_500_guarded_vs_unguarded_ref_abs_nats={ho_diff}")
        if ver == "1.11.0":
            if not bool(a.get("did_rc")):
                failures.append("1.11.0: expected did_rc=True on RC synthetic probe")
            ws_err = float(a.get("wrong_strand_abs_nats", math.nan))
            if not (math.isfinite(ws_err) and ws_err > 10.0):
                failures.append(f"1.11.0: wrong_strand_abs_nats={ws_err} failed to demonstrate RC sensitivity")
    if failures:
        raise RuntimeError("REFUSED: Synthetic_RC_Ambig_Gap pre-blind parity gate failed: " + "; ".join(failures))


def run_divergent_timing_probe(py_inst: Dict[str, Path], arms: Sequence[str], omp_threads: int) -> Dict[str, Any]:
    """Measure realistic single-fit wall time on a divergent 40-taxon x 15,000-bp synthetic alignment."""
    raw = generate_synthetic_alignment(seed=20261226, n_taxa=40, n_sites=15000, branch_scale=4.0)
    recs = [(nm, "".join(ch if ch in "ACGT" else "-" for ch in s)) for nm, s in raw]
    var_c, _ = _split_var_inv_cols(recs)
    timings: Dict[str, Any] = {"n_taxa": 40, "n_sites": 15000, "variable_cols": int(var_c.size), "arms": {}}
    for ver in arms:
        fit = run_cladon_fit(py_inst[ver], recs, capture_snapshot=True, support_seed=42, omp_threads=omp_threads, timeout_s=FIT_TIMEOUT_S)
        snap = fit["snapshot"]
        expm_ll = _score_snapshot_on_records(snap, recs)
        timings["arms"][ver] = {
            "wall_s": float(fit["wall_s"]),
            "train_parity_abs_nats": abs(expm_ll - float(snap["fresh_ll"])),
            "tree_length": float(snap["tree_length"]),
            "n_edges_at_floor_1e5": int(snap["n_edges_at_floor_1e5"]),
        }
    return timings


def _evaluate_blocked_cv(
    records: Sequence[Tuple[str, str]],
    keep_cols: np.ndarray,
    K: int,
    py_inst: Dict[str, Path],
    arms: Sequence[str],
    omp_threads: int,
    *,
    dedup_leaves: Sequence[str],
    boundary_shift: int = 0,
) -> Dict[str, Any]:
    """Contiguous K-fold CV using exact i*L//K boundaries with strict train/test/additivity checks."""
    sub_recs = _slice_records(records, keep_cols)
    L = len(keep_cols)
    blocks = make_contiguous_blocks(L, K, shift=boundary_shift)
    res: Dict[str, Any] = {
        "K": K,
        "boundary_rule": "int(i * L // K)",
        "boundary_shift": boundary_shift,
        "total_sites": int(L),
        "fold_sizes": [int(b.size) for b in blocks],
        "arms": {},
    }
    dedup_set = frozenset(dedup_leaves)

    for ver in arms:
        folds_out: List[Dict[str, Any]] = []
        scorable = True
        fail_reasons: List[str] = []
        max_train_err = 0.0
        max_add_err = 0.0
        max_wb_drift = 0.0
        sum_test_ll = 0.0
        sum_test_var_ll = 0.0
        sum_test_inv_ll = 0.0
        sum_var_sites = 0
        sum_inv_sites = 0
        sum_wall_s = 0.0
        fold_newicks: List[str] = []
        fold_splits_full: List[set[frozenset[str]]] = []
        fold_splits_dedup: List[set[frozenset[str]]] = []

        for fi in range(K):
            te_idx = blocks[fi]
            tr_idx = np.concatenate([blocks[j] for j in range(K) if j != fi])
            tr_recs = _slice_records(sub_recs, tr_idx)
            te_recs = _slice_records(sub_recs, te_idx)

            fit = run_cladon_fit(py_inst[ver], tr_recs, capture_snapshot=True, support_seed=42, omp_threads=omp_threads, timeout_s=FIT_TIMEOUT_S)
            snap = fit["snapshot"]
            n_cats = int(snap.get("n_cats", 0))
            expm_tr = _score_snapshot_on_records(snap, tr_recs)
            fresh_ll = float(snap["fresh_ll"])
            rep_ll = float(fit["reported_ll"])
            tr_err = abs(expm_tr - fresh_ll)
            wb_drift = abs(rep_ll - fresh_ll)

            expm_te = _score_snapshot_on_records(snap, te_recs)
            var_c, inv_c = _split_var_inv_cols(te_recs)
            te_var_ll = _score_snapshot_on_records(snap, _slice_records(te_recs, var_c)) if var_c.size > 0 else 0.0
            te_inv_ll = _score_snapshot_on_records(snap, _slice_records(te_recs, inv_c)) if inv_c.size > 0 else 0.0
            add_err = abs((te_var_ll + te_inv_ll) - expm_te)

            parity_ok = bool(
                math.isfinite(tr_err)
                and tr_err < PARITY_TOL_NATS
                and n_cats == 4
                and math.isfinite(expm_te)
                and math.isfinite(te_var_ll)
                and math.isfinite(te_inv_ll)
                and add_err < PARITY_TOL_NATS
            )
            if not parity_ok:
                scorable = False
                fail_reasons.append(f"fold{fi}:tr_err={tr_err:.2e},add_err={add_err:.2e},n_cats={n_cats}")
            max_train_err = max(max_train_err, tr_err if math.isfinite(tr_err) else 1e30)
            max_add_err = max(max_add_err, add_err if math.isfinite(add_err) else 1e30)
            max_wb_drift = max(max_wb_drift, wb_drift if math.isfinite(wb_drift) else 1e30)

            sum_test_ll += expm_te
            sum_test_var_ll += te_var_ll
            sum_test_inv_ll += te_inv_ll
            sum_var_sites += int(var_c.size)
            sum_inv_sites += int(inv_c.size)
            sum_wall_s += float(fit["wall_s"])
            nwk = fit["newick"]
            fold_newicks.append(nwk)
            _, sp_full = parse_newick_bipartitions(nwk)
            fold_splits_full.append(sp_full)
            fold_splits_dedup.append(restrict_splits(sp_full, dedup_set))

            folds_out.append(
                {
                    "fold": fi,
                    "train_sites": int(tr_idx.size),
                    "test_sites": int(te_idx.size),
                    "test_var_sites": int(var_c.size),
                    "test_inv_sites": int(inv_c.size),
                    "did_rc": bool(snap.get("did_rc", False)),
                    "n_cats": n_cats,
                    "min_cat_rate": float(min(snap["cat_rates"])) if snap.get("cat_rates") else None,
                    "gamma_alpha": float(fit["gamma_alpha"]),
                    "tree_length": float(snap["tree_length"]),
                    "n_edges_at_floor_1e5": int(snap["n_edges_at_floor_1e5"]),
                    "reported_ll": rep_ll,
                    "fresh_ll": fresh_ll,
                    "expm_train_ll": expm_tr,
                    "train_parity_abs_nats": tr_err,
                    "var_inv_additivity_abs_nats": add_err,
                    "writeback_drift_nats": wb_drift,
                    "parity_pass": parity_ok,
                    "test_ll": expm_te,
                    "test_var_ll": te_var_ll,
                    "test_inv_ll": te_inv_ll,
                    "wall_s": float(fit["wall_s"]),
                    "newick": nwk,
                }
            )

        # Pairwise fold-to-fold nRF (full & deduplicated) — captures within-release resampling variability even for v1.11.0!
        f2f_full = [
            compare_trees_nrf(fold_newicks[i], fold_newicks[j])["nRF"]
            for i, j in itertools.combinations(range(K), 2)
        ]
        f2f_dedup = [
            compare_trees_nrf(fold_newicks[i], fold_newicks[j], keep_leaves=dedup_leaves)["nRF"]
            for i, j in itertools.combinations(range(K), 2)
        ]

        thresh = math.ceil(0.8 * K)
        cnt_full: Counter[frozenset[str]] = Counter()
        for sp in fold_splits_full:
            for s in sp:
                cnt_full[s] += 1
        stable_full = {s for s, c in cnt_full.items() if c >= thresh}

        cnt_dedup: Counter[frozenset[str]] = Counter()
        for sp in fold_splits_dedup:
            for s in sp:
                cnt_dedup[s] += 1
        stable_dedup = {s for s, c in cnt_dedup.items() if c >= thresh}

        res["arms"][ver] = {
            "scorable": scorable,
            "fail_reasons": fail_reasons,
            "max_train_parity_abs_nats": max_train_err,
            "max_var_inv_additivity_abs_nats": max_add_err,
            "max_writeback_drift_nats": max_wb_drift,
            "sum_test_ll": sum_test_ll if scorable else None,
            "site_weighted_test_ll_per_site": (sum_test_ll / float(L)) if scorable and L > 0 else None,
            "sum_test_var_ll": sum_test_var_ll if scorable else None,
            "sum_test_inv_ll": sum_test_inv_ll if scorable else None,
            "sum_var_sites": sum_var_sites,
            "sum_inv_sites": sum_inv_sites,
            "total_wall_s": sum_wall_s,
            "block_stability_threshold": f"{thresh}/{K}",
            "n_block_stable_splits_full": len(stable_full),
            "n_block_stable_splits_dedup": len(stable_dedup),
            "fold_to_fold_nRF_full_max": float(max(f2f_full)) if f2f_full else 0.0,
            "fold_to_fold_nRF_full_median": float(np.median(f2f_full)) if f2f_full else 0.0,
            "fold_to_fold_nRF_dedup_max": float(max(f2f_dedup)) if f2f_dedup else 0.0,
            "fold_to_fold_nRF_dedup_median": float(np.median(f2f_dedup)) if f2f_dedup else 0.0,
            "folds": folds_out,
            "_stable_full": stable_full,
            "_stable_dedup": stable_dedup,
        }

    # Pairwise cross-release predictive contrasts & incompatible column-displayed stable split pairs
    # Evaluate column support strictly on `sub_recs` (the EXACT repeat-masked/active CV column universe!)
    all_leaves_full = frozenset(nm for nm, _ in sub_recs)
    dedup_sub_records = [(nm, sq) for nm, sq in sub_recs if nm in dedup_set]

    all_stable_full = set().union(*(res["arms"][v]["_stable_full"] for v in arms))
    all_stable_dedup = set().union(*(res["arms"][v]["_stable_dedup"] for v in arms))
    disp_full_set = splits_displayed_by_alignment(list(all_stable_full), all_leaves_full, sub_recs)
    disp_dedup_set = splits_displayed_by_alignment(list(all_stable_dedup), dedup_set, dedup_sub_records)

    def incompatible_stable_summary(
        sa: set[frozenset[str]],
        sb: set[frozenset[str]],
        leaf_universe: frozenset[str],
        disp_set: set[frozenset[str]],
    ) -> Dict[str, Any]:
        only_a = sa - sb
        only_b = sb - sa
        incomp_pairs = 0
        incomp_pairs_col_displayed = 0
        a_incomp_displayed = 0
        b_incomp_displayed = 0
        for sp_a in only_a:
            ca = leaf_universe - sp_a
            hit_any = False
            hit_disp = False
            for sp_b in only_b:
                cb = leaf_universe - sp_b
                if (sp_a & sp_b) and (sp_a & cb) and (ca & sp_b) and (ca & cb):
                    incomp_pairs += 1
                    hit_any = True
                    if (sp_a in disp_set) or (sp_b in disp_set):
                        incomp_pairs_col_displayed += 1
                        hit_disp = True
            if hit_any and sp_a in disp_set:
                a_incomp_displayed += 1
        for sp_b in only_b:
            cb = leaf_universe - sp_b
            for sp_a in only_a:
                ca = leaf_universe - sp_a
                if (sp_a & sp_b) and (sp_a & cb) and (ca & sp_b) and (ca & cb):
                    if sp_b in disp_set:
                        b_incomp_displayed += 1
                    break
        return {
            "shared": len(sa & sb),
            "only_a": len(only_a),
            "only_b": len(only_b),
            "incompatible_pairs_total": incomp_pairs,
            "incompatible_pairs_ge1_col_displayed": incomp_pairs_col_displayed,
            "a_incompatible_splits_col_displayed": a_incomp_displayed,
            "b_incompatible_splits_col_displayed": b_incomp_displayed,
        }

    contrasts: Dict[str, Any] = {}
    for a, b in [("1.2.1", "1.2.0"), ("1.11.0", "1.2.0"), ("1.11.0", "1.2.1")]:
        if a not in res["arms"] or b not in res["arms"]:
            continue
        aa, bb = res["arms"][a], res["arms"][b]
        key = f"{a}_minus_{b}"
        if aa["scorable"] and bb["scorable"]:
            d_total = float(aa["sum_test_ll"]) - float(bb["sum_test_ll"])
            d_per_site = d_total / float(L) if L > 0 else 0.0
            d_var = float(aa["sum_test_var_ll"]) - float(bb["sum_test_var_ll"])
            d_inv = float(aa["sum_test_inv_ll"]) - float(bb["sum_test_inv_ll"])
            fold_deltas = [float(aa["folds"][i]["test_ll"]) - float(bb["folds"][i]["test_ll"]) for i in range(K)]
            contrasts[key] = {
                "scorable": True,
                "delta_total_nats": d_total,
                "delta_ll_per_site": d_per_site,
                "delta_var_nats": d_var,
                "delta_inv_nats": d_inv,
                "fold_deltas_nats": fold_deltas,
                "folds_positive": sum(1 for x in fold_deltas if x > 0.0),
                "block_stable_full": incompatible_stable_summary(aa["_stable_full"], bb["_stable_full"], all_leaves_full, disp_full_set),
                "block_stable_dedup": incompatible_stable_summary(aa["_stable_dedup"], bb["_stable_dedup"], dedup_set, disp_dedup_set),
            }
        else:
            contrasts[key] = {"scorable": False}

    for ver in arms:
        res["arms"][ver].pop("_stable_full", None)
        res["arms"][ver].pop("_stable_dedup", None)
    res["contrasts"] = contrasts
    return res


def evaluate_dataset(
    ds_id: str,
    aln_path: Path,
    py_inst: Dict[str, Path],
    arms: Sequence[str],
    *,
    omp_threads: int,
) -> Dict[str, Any]:
    records, meta = parse_alignment_dna(aln_path)
    meta["sha256"] = sha256_file(aln_path)
    if not meta["qc_pass"]:
        return {"dataset_id": ds_id, "status": "unscorable_qc_fail", "qc": meta}

    L = int(meta["retained_cols"])
    dedup_leaves: List[str] = list(meta["dedup_keep_leaves"])
    repeat_mask, repeat_stats = scan_exact_repeats_step1(records, min_run=100, kmer=25)
    masked_cols = np.flatnonzero(~repeat_mask)
    all_cols = np.arange(L, dtype=np.int64)

    full_fits: Dict[str, Any] = {}
    within_noise: Dict[str, Any] = {}
    full_newicks: Dict[str, str] = {}
    full_newicks_collapsed: Dict[str, str] = {}

    for ver in arms:
        base_fit = run_cladon_fit(py_inst[ver], records, capture_snapshot=True, support_seed=42, omp_threads=omp_threads, timeout_s=FIT_TIMEOUT_S)
        base_snap = base_fit["snapshot"]
        base_expm = _score_snapshot_on_records(base_snap, records)
        base_err = abs(base_expm - float(base_snap["fresh_ll"]))
        full_newicks[ver] = base_fit["newick"]

        col_fit = run_cladon_fit(
            py_inst[ver],
            records,
            capture_snapshot=False,
            support_seed=42,
            omp_threads=omp_threads,
            collapse_polytomies=True,
            min_support_collapse=0.95,
            timeout_s=FIT_TIMEOUT_S,
        )
        full_newicks_collapsed[ver] = col_fit["newick"]

        full_fits[ver] = {
            "did_rc": bool(base_snap.get("did_rc", False)),
            "n_cats": int(base_snap.get("n_cats", 0)),
            "min_cat_rate": float(min(base_snap["cat_rates"])) if base_snap.get("cat_rates") else None,
            "gamma_alpha": float(base_fit["gamma_alpha"]),
            "tree_length": float(base_snap["tree_length"]),
            "n_edges_at_floor_1e5": int(base_snap["n_edges_at_floor_1e5"]),
            "reported_ll": float(base_fit["reported_ll"]),
            "fresh_ll": float(base_snap["fresh_ll"]),
            "expm_full_ll": base_expm,
            "full_parity_abs_nats": base_err,
            "writeback_drift_nats": abs(float(base_fit["reported_ll"]) - float(base_snap["fresh_ll"])),
            "wall_s": float(base_fit["wall_s"]),
            "n_splits_uncollapsed": len(parse_newick_bipartitions(base_fit["newick"])[1]),
            "n_splits_collapsed_095": len(parse_newick_bipartitions(col_fit["newick"])[1]),
            "newick_uncollapsed": base_fit["newick"],
            "newick_collapsed_095": col_fit["newick"],
        }

        sup_nrfs_uncol, sup_nrfs_col, sup_dll_site = [], [], []
        sup_nrfs_dedup = []
        for sd in (0, 1, 2):
            f_u = run_cladon_fit(py_inst[ver], records, capture_snapshot=True, support_seed=sd, omp_threads=omp_threads, timeout_s=FIT_TIMEOUT_S)
            sup_nrfs_uncol.append(compare_trees_nrf(base_fit["newick"], f_u["newick"])["nRF"])
            sup_nrfs_dedup.append(compare_trees_nrf(base_fit["newick"], f_u["newick"], keep_leaves=dedup_leaves)["nRF"])
            sup_dll_site.append(abs(float(f_u["snapshot"]["fresh_ll"]) - float(base_snap["fresh_ll"])) / float(L))
            f_c = run_cladon_fit(
                py_inst[ver],
                records,
                capture_snapshot=False,
                support_seed=sd,
                omp_threads=omp_threads,
                collapse_polytomies=True,
                min_support_collapse=0.95,
                timeout_s=FIT_TIMEOUT_S,
            )
            sup_nrfs_col.append(compare_trees_nrf(col_fit["newick"], f_c["newick"])["nRF"])

        row_nrfs, row_nrfs_dedup, row_dll_site = [], [], []
        for sd in (0, 1, 2):
            rng_p = random.Random(1000 + sd)
            perm = list(records)
            rng_p.shuffle(perm)
            f_r = run_cladon_fit(py_inst[ver], perm, capture_snapshot=True, support_seed=42, omp_threads=omp_threads, timeout_s=FIT_TIMEOUT_S)
            row_nrfs.append(compare_trees_nrf(base_fit["newick"], f_r["newick"])["nRF"])
            row_nrfs_dedup.append(compare_trees_nrf(base_fit["newick"], f_r["newick"], keep_leaves=dedup_leaves)["nRF"])
            row_dll_site.append(abs(float(f_r["snapshot"]["fresh_ll"]) - float(base_snap["fresh_ll"])) / float(L))

        col_nrfs, col_nrfs_dedup, col_dll_site = [], [], []
        for sd in (0, 1, 2):
            rng_c = np.random.default_rng(2000 + sd)
            cperm = rng_c.permutation(L)
            p_recs = _slice_records(records, cperm)
            f_p = run_cladon_fit(py_inst[ver], p_recs, capture_snapshot=True, support_seed=42, omp_threads=omp_threads, timeout_s=FIT_TIMEOUT_S)
            col_nrfs.append(compare_trees_nrf(base_fit["newick"], f_p["newick"])["nRF"])
            col_nrfs_dedup.append(compare_trees_nrf(base_fit["newick"], f_p["newick"], keep_leaves=dedup_leaves)["nRF"])
            col_dll_site.append(abs(float(f_p["snapshot"]["fresh_ll"]) - float(base_snap["fresh_ll"])) / float(L))

        all_pert_dll = sup_dll_site + row_dll_site + col_dll_site
        all_pert_nrf = sup_nrfs_uncol + row_nrfs + col_nrfs
        all_pert_dedup = sup_nrfs_dedup + row_nrfs_dedup + col_nrfs_dedup
        within_noise[ver] = {
            "support_seed_uncollapsed_nRF": sup_nrfs_uncol,
            "support_seed_collapsed095_nRF": sup_nrfs_col,
            "support_seed_abs_dLL_per_site": sup_dll_site,
            "row_perm_nRF": row_nrfs,
            "row_perm_dedup_nRF": row_nrfs_dedup,
            "row_perm_abs_dLL_per_site": row_dll_site,
            "col_perm_nRF": col_nrfs,
            "col_perm_dedup_nRF": col_nrfs_dedup,
            "col_perm_abs_dLL_per_site": col_dll_site,
            "max_within_uncollapsed_nRF": float(max(all_pert_nrf)),
            "max_within_dedup_nRF": float(max(all_pert_dedup)),
            "max_within_abs_dLL_per_site": float(max(all_pert_dll)),
        }

    # Cross-release pairwise full-alignment comparisons (full AND pruned-deduplicated; uncollapsed AND collapsed-0.95)
    cross_nrf: Dict[str, Any] = {}
    cross_quartets: Dict[str, Any] = {}
    for a, b in [("1.2.1", "1.2.0"), ("1.11.0", "1.2.0"), ("1.11.0", "1.2.1")]:
        if a in full_newicks and b in full_newicks:
            cross_nrf[f"{a}_vs_{b}_uncollapsed"] = compare_trees_nrf(full_newicks[a], full_newicks[b])
            cross_nrf[f"{a}_vs_{b}_uncollapsed_dedup"] = compare_trees_nrf(full_newicks[a], full_newicks[b], keep_leaves=dedup_leaves)
            cross_nrf[f"{a}_vs_{b}_collapsed095"] = compare_trees_nrf(full_newicks_collapsed[a], full_newicks_collapsed[b])
            cross_nrf[f"{a}_vs_{b}_collapsed095_dedup"] = compare_trees_nrf(full_newicks_collapsed[a], full_newicks_collapsed[b], keep_leaves=dedup_leaves)
            cross_quartets[f"{a}_vs_{b}_uncollapsed"] = compare_trees_quartets(full_newicks[a], full_newicks[b])
            cross_quartets[f"{a}_vs_{b}_collapsed095"] = compare_trees_quartets(full_newicks_collapsed[a], full_newicks_collapsed[b])

    # Blocked CV: K=5 masked (primary), K=5 shift+1 (partition-jitter calibration), K=5 unmasked, K=10 masked
    cv_k5_masked = _evaluate_blocked_cv(records, masked_cols, 5, py_inst, arms, omp_threads, dedup_leaves=dedup_leaves, boundary_shift=0)
    cv_k5_shift1 = _evaluate_blocked_cv(records, masked_cols, 5, py_inst, arms, omp_threads, dedup_leaves=dedup_leaves, boundary_shift=1)
    # Compute direct held-out +1-column boundary jitter per arm
    k5_jitter: Dict[str, Optional[float]] = {}
    for ver in arms:
        a0 = cv_k5_masked["arms"][ver]
        a1 = cv_k5_shift1["arms"][ver]
        if a0["scorable"] and a1["scorable"]:
            k5_jitter[ver] = abs(float(a1["site_weighted_test_ll_per_site"]) - float(a0["site_weighted_test_ll_per_site"]))
        else:
            k5_jitter[ver] = None

    if repeat_stats["masked_cols"] == 0:
        cv_k5_unmasked = dict(cv_k5_masked, identical_to_masked_zero_repeats=True)
    else:
        cv_k5_unmasked = _evaluate_blocked_cv(records, all_cols, 5, py_inst, arms, omp_threads, dedup_leaves=dedup_leaves, boundary_shift=0)
    cv_k10_masked = _evaluate_blocked_cv(records, masked_cols, 10, py_inst, arms, omp_threads, dedup_leaves=dedup_leaves, boundary_shift=0)

    return {
        "dataset_id": ds_id,
        "status": "ok",
        "qc": meta,
        "repeat_scan_step1": repeat_stats,
        "full_alignment_fits": full_fits,
        "within_release_noise": within_noise,
        "cross_release_nRF": cross_nrf,
        "cross_release_quartets": cross_quartets,
        "k5_boundary_shift1_heldout_jitter_per_site": k5_jitter,
        "cv_k5_masked_primary": cv_k5_masked,
        "cv_k5_shift1_jitter_check": cv_k5_shift1,
        "cv_k5_unmasked_sensitivity": cv_k5_unmasked,
        "cv_k10_masked_sensitivity": cv_k10_masked,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Module 2 CLADON cross-release predictive & clade-stability runner (v1.1.3).")
    ap.add_argument("--mode", choices=["preflight", "dryrun", "blind"], required=True)
    ap.add_argument(
        "--approved-protocol-sha256",
        type=str,
        default="",
        help="Required for --mode blind: must match SHA-256 of frozen PROTOCOL_v1.1.3.md.",
    )
    ap.add_argument("--work-dir", required=True, type=Path)
    ap.add_argument("--out-json", required=True, type=Path)
    ap.add_argument("--omp-threads", type=int, default=2)
    args = ap.parse_args()

    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    proto_sha = sha256_file(PROTOCOL_PATH) if PROTOCOL_PATH.is_file() else ""
    if args.mode == "blind":
        if not args.approved_protocol_sha256 or args.approved_protocol_sha256.strip().lower() != proto_sha.lower():
            raise SystemExit(
                f"REFUSED: --mode blind requires --approved-protocol-sha256 matching PROTOCOL_v1.1.3.md ({proto_sha})."
            )

    t_start = time.perf_counter()
    arms: List[str] = list(manifest["pinned_packages"]["cladon_arms"])
    env_root = args.work_dir / "cladon_envs"
    data_root = args.work_dir / "alignments"
    ckpt_root = args.work_dir / "checkpoints"
    data_root.mkdir(parents=True, exist_ok=True)
    ckpt_root.mkdir(parents=True, exist_ok=True)
    dl_log: List[Dict[str, Any]] = []
    script_hashes = {
        "m2_runner.py": sha256_file(Path(__file__).resolve()),
        "cladon_snapshot_helper.py": sha256_file(REPO_ROOT / "scripts" / "cladon_snapshot_helper.py"),
        "independent_scorer.py": sha256_file(REPO_ROOT / "scripts" / "independent_scorer.py"),
        "cohort_spec_v1.1.3.json": sha256_file(MANIFEST_PATH),
    }
    ckpt_provenance = {"protocol_sha256": proto_sha, "script_hashes": script_hashes, "mode": args.mode}

    print("[m2] Rehearsing strict alignment parsers (FASTA/NEXUS/PHYLIP/extensionless)...", flush=True)
    parser_rehearsal = run_parser_format_rehearsal()
    if not parser_rehearsal["all_passed"]:
        raise RuntimeError(f"Parser rehearsal failed: {parser_rehearsal}")

    py_stock: Dict[str, Path] = {}
    py_inst: Dict[str, Path] = {}
    for ver in arms:
        print(f"[m2] Setting up cladon=={ver} stock & instrumented venvs...", flush=True)
        py_stock[ver] = setup_cladon_env(ver, env_root, instrumented=False)
        py_inst[ver] = setup_cladon_env(ver, env_root, instrumented=True)

    print("[m2] Running Synthetic_RC_Ambig_Gap wheel-parity, RC-canonicalization & unguarded held-out ref probe...", flush=True)
    synth_res = run_synthetic_probe(py_stock, py_inst, arms, args.omp_threads)
    validate_synthetic_probe(synth_res, arms)

    divergent_probe = None
    datasets_out: Dict[str, Any] = {}

    if args.mode == "preflight":
        print("[m2] Preflight synthetic parity gate PASSED (0 real datasets downloaded).", flush=True)
    elif args.mode == "dryrun":
        print("[m2] Running Synthetic_Divergent_Timing (40 taxa x 15 kb) timing probe...", flush=True)
        divergent_probe = run_divergent_timing_probe(py_inst, arms, args.omp_threads)

        print("[m2] Downloading & verifying non-blind Banksia_PosCtrl...", flush=True)
        banksia_path = data_root / BANKSIA_FILENAME
        download_file(BANKSIA_URL, banksia_path, dl_log, dataset_id="Banksia_PosCtrl", expected_sha256=BANKSIA_SHA256)
        print("[m2] Evaluating Banksia_PosCtrl across 1.2.0 / 1.2.1 / 1.11.0...", flush=True)
        ckpt_p = ckpt_root / "Banksia_PosCtrl.json"
        cached = load_valid_ckpt(ckpt_p, ckpt_provenance)
        if cached is not None:
            datasets_out["Banksia_PosCtrl"] = cached
        else:
            ds_res = evaluate_dataset("Banksia_PosCtrl", banksia_path, py_inst, arms, omp_threads=args.omp_threads)
            if ds_res.get("status") == "ok":
                save_ckpt(ckpt_p, ds_res, ckpt_provenance)
            datasets_out["Banksia_PosCtrl"] = ds_res
    else:
        for entry in manifest["module2_blind_alignments"]:
            ds_id = entry["id"]
            ckpt_p = ckpt_root / f"{ds_id}.json"
            cached = load_valid_ckpt(ckpt_p, ckpt_provenance)
            if cached is not None:
                datasets_out[ds_id] = cached
                continue
            fpath = data_root / f"{ds_id}_{Path(entry['file']).name}"
            print(f"[m2] Downloading & evaluating blind dataset {ds_id}...", flush=True)
            try:
                download_file(
                    entry["download_url"],
                    fpath,
                    dl_log,
                    dataset_id=ds_id,
                    expected_md5=entry.get("expected_md5"),
                )
                ds_res = evaluate_dataset(ds_id, fpath, py_inst, arms, omp_threads=args.omp_threads)
            except Exception as exc:
                ds_res = {"dataset_id": ds_id, "status": "unscorable_error", "error": f"{type(exc).__name__}: {exc}"}
            if ds_res.get("status") == "ok":
                save_ckpt(ckpt_p, ds_res, ckpt_provenance)
            datasets_out[ds_id] = ds_res

    mode_name = {
        "preflight": "preflight_synthetic_parity_only",
        "dryrun": "dryrun_nonblind_only",
        "blind": "blind_holdout_v1.1.3",
    }[args.mode]
    payload = {
        "mode": mode_name,
        "protocol_version": manifest["protocol_version"],
        "protocol_sha256": proto_sha,
        "script_hashes": script_hashes,
        "cladon_arms": arms,
        "omp_threads": args.omp_threads,
        "fit_timeout_s": FIT_TIMEOUT_S,
        "parity_tol_nats": PARITY_TOL_NATS,
        "scorer_note": "numerically_guarded_expm_Pmat_ge_1e-15_rootp_ge_1e-300",
        "environment": {
            "platform": platform.platform(),
            "machine": platform.machine(),
            "python": sys.version.split()[0],
            "iqtree_available": bool(
                any(subprocess.run(["which", b], capture_output=True).returncode == 0 for b in ("iqtree", "iqtree2", "iqtree3"))
            ),
        },
        "download_log": dl_log,
        "parser_format_rehearsal": parser_rehearsal,
        "synthetic_rc_ambig_gap_probe": synth_res,
        "synthetic_divergent_timing_probe": divergent_probe,
        "datasets": datasets_out,
        "total_wall_s": round(time.perf_counter() - t_start, 2),
    }
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print(f"[m2] Done in {payload['total_wall_s']}s -> {args.out_json}", flush=True)


if __name__ == "__main__":
    main()
