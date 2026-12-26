"""Numerically guarded independent DNA phylogenetic log-likelihood scorer, repeat scanner, and split/quartet comparator.

Zero dependency on CLADON, SCANSION, or PARALLAX.
- Uses scipy.linalg.expm with explicit numerical guards (P_mat >= 1e-15, root_p >= 1e-300) for Felsenstein pruning
  likelihood under reversible GTR+G4 models, plus an unguarded site-by-site naive reference scorer for probe checks.
- Strictly validates declared NEXUS (NTAX/NCHAR) and PHYLIP (n_tax/n_col) dimensions and enforces unique taxon IDs,
  minimum n_taxa >= 8, and retained observed ACGT columns >= 1,000.
- Exact step=1 majority-ACGT consensus direct and reverse-complement exact repeat scanner (>= min_run bp, including
  adjacent head-to-head self-palindromic arms of total span >= 2 * min_run bp; does not scan gapped/near-exact repeats).
- Canonical unrooted nontrivial bipartition nRF (incompatible vs unresolved), pruned-leaf deduplication, alignment-column
  split display verification, and exact/deterministic-sample quartet discordance with resolved coverage.
"""
from __future__ import annotations

import hashlib
import itertools
import math
import random as _random
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Sequence, Set, Tuple

import numpy as np
from scipy.linalg import expm

BASE_TO_IDX = {"A": 0, "C": 1, "G": 2, "T": 3, "U": 3}
COMP_MAP = str.maketrans("ACGTUacgtu", "TGCAAtgcaa")
MIN_TAXA_PROTOCOL = 8
MIN_COLS_PROTOCOL = 1000


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def revcomp_dna(seq: str) -> str:
    return seq.translate(COMP_MAP)[::-1]


def complement_dna_only(seq: str) -> str:
    """Complement DNA bases in-place without reversing column order (for RC column-wise mapping)."""
    return seq.translate(COMP_MAP)


def parse_fasta_records(path: Path) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    name: str | None = None
    chunks: List[str] = []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks).upper()))
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(re.sub(r"\s+", "", line))
        if name is not None:
            records.append((name, "".join(chunks).upper()))
    return records


def _strip_nexus_comments(text: str) -> str:
    out: List[str] = []
    depth = 0
    for ch in text:
        if ch == "[":
            depth += 1
        elif ch == "]":
            if depth > 0:
                depth -= 1
        elif depth == 0:
            out.append(ch)
    return "".join(out)


def _parse_nexus_strict(raw_text: str, fname: str) -> Tuple[List[Tuple[str, str]], int | None, int | None]:
    clean = _strip_nexus_comments(raw_text)
    ntax_decl: int | None = None
    nchar_decl: int | None = None
    m_ntax = re.search(r"\bNTAX\s*=\s*(\d+)", clean, re.I)
    m_nchar = re.search(r"\bNCHAR\s*=\s*(\d+)", clean, re.I)
    if m_ntax:
        ntax_decl = int(m_ntax.group(1))
    if m_nchar:
        nchar_decl = int(m_nchar.group(1))

    m_fmt = re.search(r"\bFORMAT\s+([^;]+);", clean, re.I | re.S)
    matchchar = None
    interleave = False
    if m_fmt:
        fmt_body = m_fmt.group(1)
        mc = re.search(r"\bMATCHCHAR\s*=\s*(\S)", fmt_body, re.I)
        if mc:
            matchchar = mc.group(1)
        if re.search(r"\bINTERLEAVE(?:\s*=\s*YES)?\b", fmt_body, re.I) and not re.search(
            r"\bINTERLEAVE\s*=\s*NO\b", fmt_body, re.I
        ):
            interleave = True

    m_mat = re.search(r"\bMATRIX\b(.*?);", clean, re.I | re.S)
    if not m_mat:
        raise ValueError(f"NEXUS file {fname} missing MATRIX block")

    seq_map: Dict[str, List[str]] = {}
    order: List[str] = []
    seen_in_noninterleaved: Set[str] = set()
    cur_tax: str | None = None

    for raw_line in m_mat.group(1).splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith("'"):
            end_q = line.find("'", 1)
            if end_q < 0:
                raise ValueError(f"Malformed quoted taxon in NEXUS {fname}: {line[:60]}")
            tax = line[1:end_q]
            seq_part = re.sub(r"\s+", "", line[end_q + 1 :])
        else:
            parts = line.split(None, 1)
            if len(parts) == 1:
                # Continuation line in sequential NEXUS (valid only when a taxon is active and not interleaved)
                if cur_tax is None or interleave:
                    raise ValueError(f"Unexpected single-token line in NEXUS MATRIX {fname}: {line[:60]}")
                seq_map[cur_tax].append(parts[0])
                continue
            tax, seq_part = parts[0], re.sub(r"\s+", "", parts[1])

        if tax not in seq_map:
            seq_map[tax] = []
            order.append(tax)
            seen_in_noninterleaved.add(tax)
        else:
            if not interleave and ntax_decl is not None and len(order) < ntax_decl:
                raise ValueError(f"Duplicate taxon '{tax}' before NTAX={ntax_decl} in non-interleaved NEXUS {fname}")
        seq_map[tax].append(seq_part)
        cur_tax = tax

    records = [(t, "".join(seq_map[t]).upper()) for t in order]
    if ntax_decl is not None and len(records) != ntax_decl:
        raise ValueError(f"NEXUS NTAX mismatch in {fname}: declared {ntax_decl}, parsed {len(records)}")
    if matchchar and records:
        ref = records[0][1]
        if any(len(s) != len(ref) for _, s in records):
            raise ValueError(f"Non-rectangular NEXUS alignment before matchchar expansion in {fname}")
        resolved = [records[0]]
        for t, s in records[1:]:
            if matchchar in s:
                s = "".join(ref[i] if ch == matchchar else ch for i, ch in enumerate(s))
            resolved.append((t, s))
        records = resolved
    if nchar_decl is not None and records and len(records[0][1]) != nchar_decl:
        raise ValueError(f"NEXUS NCHAR mismatch in {fname}: declared {nchar_decl}, parsed {len(records[0][1])}")
    return records, ntax_decl, nchar_decl


def _parse_phylip_strict(raw_text: str, fname: str) -> Tuple[List[Tuple[str, str]], int, int]:
    lines = [ln.strip() for ln in raw_text.splitlines() if ln.strip()]
    if not lines or not re.match(r"^\d+\s+\d+", lines[0]):
        raise ValueError(f"Invalid PHYLIP header in {fname}")
    n_tax, n_col = map(int, lines[0].split()[:2])
    body = lines[1:]

    # Try standard sequential/interleaved parsing and validate exact (n_tax, n_col)
    # First check if first n_tax lines each contain taxon + sequence (interleaved or single-line sequential)
    def try_interleaved() -> List[Tuple[str, str]] | None:
        if len(body) < n_tax:
            return None
        order_p: List[str] = []
        seq_map_p: Dict[str, List[str]] = {}
        for ln in body[:n_tax]:
            parts = ln.split(None, 1)
            if len(parts) < 2:
                return None
            tax, seq_part = parts[0], re.sub(r"\s+", "", parts[1])
            if tax in seq_map_p:
                return None
            order_p.append(tax)
            seq_map_p[tax] = [seq_part]
        rem = body[n_tax:]
        if rem:
            if len(rem) % n_tax != 0:
                return None
            for idx_cur, ln in enumerate(rem):
                tax = order_p[idx_cur % n_tax]
                seq_map_p[tax].append(re.sub(r"\s+", "", ln))
        recs = [(t, "".join(seq_map_p[t]).upper()) for t in order_p]
        if len(recs) == n_tax and all(len(s) == n_col for _, s in recs):
            return recs
        return None

    def try_sequential() -> List[Tuple[str, str]] | None:
        order_p: List[str] = []
        seq_map_p: Dict[str, List[str]] = {}
        cur_tax: str | None = None
        cur_len = 0
        for ln in body:
            if cur_tax is None or cur_len >= n_col:
                parts = ln.split(None, 1)
                if len(parts) < 2:
                    return None
                tax, seq_part = parts[0], re.sub(r"\s+", "", parts[1])
                if tax in seq_map_p:
                    return None
                order_p.append(tax)
                seq_map_p[tax] = [seq_part]
                cur_tax = tax
                cur_len = len(seq_part)
            else:
                chunk = re.sub(r"\s+", "", ln)
                seq_map_p[cur_tax].append(chunk)
                cur_len += len(chunk)
        recs = [(t, "".join(seq_map_p[t]).upper()) for t in order_p]
        if len(recs) == n_tax and all(len(s) == n_col for _, s in recs):
            return recs
        return None

    recs = try_interleaved() or try_sequential()
    if recs is None:
        raise ValueError(f"PHYLIP dimensions mismatch in {fname}: declared ({n_tax}, {n_col})")
    return recs, n_tax, n_col


def parse_alignment_dna(path: Path) -> Tuple[List[Tuple[str, str]], Dict[str, object]]:
    """Parse FASTA, NEXUS (handling matchchar/interleave/NTAX/NCHAR), or PHYLIP DNA alignment strictly."""
    raw_text = path.read_text(encoding="utf-8", errors="replace")
    head = raw_text.lstrip()[:200].upper()
    fmt = "unknown"
    declared_ntax: int | None = None
    declared_nchar: int | None = None
    if head.startswith(">"):
        fmt = "fasta"
        records = parse_fasta_records(path)
    elif head.startswith("#NEXUS"):
        fmt = "nexus"
        records, declared_ntax, declared_nchar = _parse_nexus_strict(raw_text, path.name)
    elif re.match(r"^\d+\s+\d+", head):
        fmt = "phylip"
        records, declared_ntax, declared_nchar = _parse_phylip_strict(raw_text, path.name)
    else:
        raise ValueError(f"Unrecognized alignment format in {path.name}")

    if not records:
        raise ValueError(f"Empty alignment in {path.name}")
    lengths = {len(s) for _, s in records}
    if len(lengths) != 1:
        raise ValueError(f"Non-rectangular alignment in {path.name}: lengths={sorted(lengths)[:5]}")
    raw_len = next(iter(lengths))

    # Normalize DNA alphabet: A/C/G/T (U->T), all other symbols/gaps/ambiguities -> '-'
    # Drop ONLY columns with zero observed A/C/G/T across all taxa; retain invariant sites.
    norm_seqs: List[str] = []
    base_counts: Counter[str] = Counter()
    for _, s in records:
        chars = []
        for ch in s:
            if ch in ("A", "C", "G", "T"):
                chars.append(ch)
                base_counts[ch] += 1
            elif ch == "U":
                chars.append("T")
                base_counts["T"] += 1
            else:
                chars.append("-")
                base_counts["-"] += 1
        norm_seqs.append("".join(chars))

    arr = np.frombuffer("".join(norm_seqs).encode("ascii"), dtype=np.uint8).reshape(len(records), raw_len)
    has_base = np.any(arr != ord("-"), axis=0)
    keep_cols = np.flatnonzero(has_base)
    arr_k = arr[:, keep_cols]
    clean_records = [(records[i][0], arr_k[i].tobytes().decode("ascii")) for i in range(len(records))]

    # Enforce unique taxon IDs and compute deterministic identical-sequence deduplication map
    names = [n for n, _ in clean_records]
    unique_names = len(set(names))
    if unique_names != len(names):
        dups = [k for k, v in Counter(names).items() if v > 1]
        raise ValueError(f"Duplicate taxon IDs in {path.name}: {dups[:5]}")
    seq_groups: Dict[str, List[str]] = defaultdict(list)
    for nm, sq in clean_records:
        seq_groups[sq].append(nm)
    unique_seqs = len(seq_groups)
    dup_seq_group_sizes = sorted([len(v) for v in seq_groups.values() if len(v) > 1], reverse=True)
    # Deterministic unique representative per identical-sequence group (lexicographically first taxon name)
    dedup_keep_leaves = sorted(min(v) for v in seq_groups.values())

    # Count variable columns (>= 2 distinct observed ACGT bases)
    var_cols = 0
    for c in range(arr_k.shape[1]):
        col = arr_k[:, c]
        obs = col[col != ord("-")]
        if obs.size >= 2 and np.any(obs != obs[0]):
            var_cols += 1

    # Independent pairwise ACGT p-distance quantiles
    n_t = arr_k.shape[0]
    p_dists = []
    valid_m = arr_k != ord("-")
    for i in range(n_t):
        for j in range(i + 1, n_t):
            both = valid_m[i] & valid_m[j]
            denom = int(np.count_nonzero(both))
            if denom > 0:
                diff = int(np.count_nonzero(arr_k[i, both] != arr_k[j, both]))
                p_dists.append(diff / denom)
    p_arr = np.asarray(p_dists, dtype=np.float64) if p_dists else np.array([math.nan])
    median_p = float(np.nanmedian(p_arr)) if p_dists else None

    qc_fail_reasons: List[str] = []
    if len(clean_records) < MIN_TAXA_PROTOCOL:
        qc_fail_reasons.append(f"n_taxa={len(clean_records)}<{MIN_TAXA_PROTOCOL}")
    if int(arr_k.shape[1]) < MIN_COLS_PROTOCOL:
        qc_fail_reasons.append(f"retained_cols={int(arr_k.shape[1])}<{MIN_COLS_PROTOCOL}")
    if var_cols == 0:
        qc_fail_reasons.append("zero_variable_cols")

    meta: Dict[str, object] = {
        "format": fmt,
        "declared_ntax": declared_ntax,
        "declared_nchar": declared_nchar,
        "n_taxa": len(clean_records),
        "unique_taxon_names": unique_names,
        "unique_sequence_strings": unique_seqs,
        "n_identical_seq_groups": len(dup_seq_group_sizes),
        "n_taxa_in_identical_seq_groups": int(sum(dup_seq_group_sizes)),
        "dedup_keep_leaves": dedup_keep_leaves,
        "raw_cols": int(raw_len),
        "retained_cols": int(arr_k.shape[1]),
        "dropped_all_missing_cols": int(raw_len - arr_k.shape[1]),
        "variable_cols": int(var_cols),
        "base_counts": dict(base_counts),
        "missing_frac": float(base_counts["-"] / max(1, len(records) * raw_len)),
        "p_dist_quantiles": {
            "p05": float(np.nanquantile(p_arr, 0.05)) if p_dists else None,
            "median": median_p,
            "p95": float(np.nanquantile(p_arr, 0.95)) if p_dists else None,
            "max": float(np.nanmax(p_arr)) if p_dists else None,
        },
        "short_branch_regime": bool(median_p is not None and median_p < 0.01),
        "qc_pass": len(qc_fail_reasons) == 0,
        "qc_fail_reasons": qc_fail_reasons,
    }
    return clean_records, meta


def scan_exact_repeats_step1(
    records: Sequence[Tuple[str, str]],
    min_run: int = 100,
    kmer: int = 25,
) -> Tuple[np.ndarray, Dict[str, object]]:
    """Step=1 majority-ACGT consensus exact repeat scanner (direct AND reverse-complement, no spacing floor).

    Consensus per column: unique majority ACGT base; ties or all-missing emit 'N' (breaks runs).
    Masks the union of both arms of every maximal exact direct or RC match of length >= min_run,
    including adjacent head-to-head self-palindromic RC arms of total span >= 2 * min_run (two arms >= min_run each).
    Does NOT detect gapped or near-exact repeats.
    """
    n_tax = len(records)
    L = len(records[0][1])
    arr = np.frombuffer("".join(s for _, s in records).encode("ascii"), dtype=np.uint8).reshape(n_tax, L)
    bases = [ord("A"), ord("C"), ord("G"), ord("T")]
    cnts = np.stack([(arr == b).sum(axis=0) for b in bases], axis=0)
    top = cnts.max(axis=0)
    ties = (cnts == top[None, :]).sum(axis=0) > 1
    arg = cnts.argmax(axis=0)
    lut = np.array(bases, dtype=np.uint8)
    cons_u8 = np.where((top > 0) & (~ties), lut[arg], ord("N"))
    cons = cons_u8.tobytes().decode("ascii")
    cons_rc = revcomp_dna(cons)

    mask = np.zeros(L, dtype=bool)
    pos_map: Dict[str, List[int]] = defaultdict(list)
    for i in range(0, L - kmer + 1):
        sub = cons[i : i + kmer]
        if "N" not in sub:
            pos_map[sub].append(i)

    # 1. Direct repeats (j > i)
    fwd_runs: List[Tuple[int, int, int]] = []
    seen_fwd_diag: Set[Tuple[int, int]] = set()
    for sub, idxs in pos_map.items():
        if len(idxs) < 2:
            continue
        for a_i in range(len(idxs)):
            i0 = idxs[a_i]
            for b_i in range(a_i + 1, len(idxs)):
                j0 = idxs[b_i]
                d = j0 - i0
                if i0 > 0 and cons[i0 - 1] == cons[j0 - 1] and cons[i0 - 1] != "N":
                    continue
                if (i0, d) in seen_fwd_diag:
                    continue
                seen_fwd_diag.add((i0, d))
                run = kmer
                while j0 + run < L and cons[i0 + run] == cons[j0 + run] and cons[i0 + run] != "N":
                    run += 1
                if run >= min_run:
                    fwd_runs.append((i0, j0, run))
                    mask[i0 : i0 + run] = True
                    mask[j0 : j0 + run] = True

    # 2. Reverse-complement repeats (including adjacent head-to-head self-palindromes of span >= 2*min_run)
    rc_runs: List[Tuple[int, int, int]] = []
    adj_pal_runs: List[Tuple[int, int]] = []
    seen_rc: Set[Tuple[int, int]] = set()
    for r0 in range(0, L - kmer + 1):
        sub = cons_rc[r0 : r0 + kmer]
        if "N" in sub or sub not in pos_map:
            continue
        for i0 in pos_map[sub]:
            if i0 > 0 and r0 > 0 and cons[i0 - 1] == cons_rc[r0 - 1] and cons[i0 - 1] != "N":
                continue
            if (i0, r0) in seen_rc:
                continue
            seen_rc.add((i0, r0))
            run = kmer
            while i0 + run < L and r0 + run < L and cons[i0 + run] == cons_rc[r0 + run] and cons[i0 + run] != "N":
                run += 1
            if run >= min_run:
                j_start = L - (r0 + run)
                if j_start == i0:
                    # Exact self-palindrome: only mask if two adjacent arms each have length >= min_run
                    if run >= 2 * min_run:
                        adj_pal_runs.append((i0, run))
                        mask[i0 : i0 + run] = True
                    continue
                rc_runs.append((i0, j_start, run))
                mask[i0 : i0 + run] = True
                mask[j_start : j_start + run] = True

    stats = {
        "scanner_scope": "exact_step1_majority_acgt_consensus_only_no_gapped_near_repeats",
        "min_run_bp": min_run,
        "consensus_len": L,
        "consensus_n_ambig_or_tie": int(np.count_nonzero(cons_u8 == ord("N"))),
        "n_fwd_runs": len(fwd_runs),
        "n_rc_runs": len(rc_runs),
        "n_adjacent_palindrome_runs": len(adj_pal_runs),
        "max_fwd_run": max((r[2] for r in fwd_runs), default=0),
        "max_rc_run": max([r[2] for r in rc_runs] + [r[1] // 2 for r in adj_pal_runs], default=0),
        "masked_cols": int(np.count_nonzero(mask)),
        "masked_frac": float(np.mean(mask)) if L > 0 else 0.0,
    }
    return mask, stats


def score_frozen_gtr_gamma_expm(
    seqs_ordered: Sequence[str],
    edges: Sequence[Tuple[int, int, float]],
    pi: Sequence[float],
    Q: Sequence[Sequence[float]],
    cat_rates: Sequence[float],
    cat_weights: Sequence[float],
) -> float:
    """Numerically guarded exact scipy.linalg.expm Felsenstein pruning log-likelihood on unique site patterns.

    Guards: transition matrix entries floored at 1e-15 and root probability floored at 1e-300.
    `seqs_ordered` must be in the EXACT leaf order (0..N-1) and strand orientation of the training snapshot.
    """
    N = len(seqs_ordered)
    L = len(seqs_ordered[0]) if N else 0
    if N < 3 or L == 0:
        return 0.0

    pi_arr = np.asarray(pi, dtype=np.float64)
    Q_arr = np.asarray(Q, dtype=np.float64).reshape(4, 4)
    rates = np.asarray(cat_rates, dtype=np.float64)
    weights = np.asarray(cat_weights, dtype=np.float64)
    C = len(rates)

    mat = np.full((N, L), 4, dtype=np.uint8)
    for i, s in enumerate(seqs_ordered):
        b = np.frombuffer(s.encode("ascii"), dtype=np.uint8)
        mat[i, b == ord("A")] = 0
        mat[i, b == ord("C")] = 1
        mat[i, b == ord("G")] = 2
        mat[i, b == ord("T")] = 3

    pat_counts: Dict[bytes, int] = Counter()
    for c in range(L):
        pat_counts[mat[:, c].tobytes()] += 1
    P_cnt = len(pat_counts)
    pat_mat = np.empty((N, P_cnt), dtype=np.uint8)
    pat_w = np.empty(P_cnt, dtype=np.float64)
    for k, (pb, cnt) in enumerate(pat_counts.items()):
        pat_mat[:, k] = np.frombuffer(pb, dtype=np.uint8)
        pat_w[k] = float(cnt)

    n_nodes = max(max(u, v) for u, v, _ in edges) + 1
    adj: List[List[Tuple[int, float]]] = [[] for _ in range(n_nodes)]
    for u, v, t in edges:
        adj[u].append((v, float(t)))
        adj[v].append((u, float(t)))

    root = N
    parent = [-1] * n_nodes
    parent_len = [0.0] * n_nodes
    children: List[List[int]] = [[] for _ in range(n_nodes)]
    order: List[int] = [root]
    parent[root] = root
    for u in order:
        for v, t in adj[u]:
            if parent[v] == -1:
                parent[v] = u
                parent_len[v] = t
                children[u].append(v)
                order.append(v)

    leaf_like = np.ones((N, P_cnt, 4), dtype=np.float64)
    for i in range(N):
        known = pat_mat[i] < 4
        if np.any(known):
            leaf_like[i, known, :] = 0.0
            leaf_like[i, known, pat_mat[i, known]] = 1.0

    log_cat_likes = np.empty((C, P_cnt), dtype=np.float64)
    for ci in range(C):
        r = float(rates[ci])
        partials: Dict[int, np.ndarray] = {}
        log_scales = np.zeros(P_cnt, dtype=np.float64)
        for u in reversed(order):
            if u < N:
                partials[u] = leaf_like[u]
                continue
            acc = np.ones((P_cnt, 4), dtype=np.float64)
            for ch in children[u]:
                t = max(0.0, parent_len[ch])
                P_mat = expm((r * t) * Q_arr)
                P_mat = np.maximum(P_mat, 1e-15)
                msg = partials.pop(ch) @ P_mat.T
                acc *= msg
            mx = np.max(acc, axis=1)
            safe = mx > 0.0
            scale = np.where(safe, mx, 1.0)
            acc /= scale[:, None]
            log_scales += np.where(safe, np.log(scale), -1e300)
            partials[u] = acc
        root_p = partials[root] @ pi_arr
        log_cat_likes[ci] = log_scales + np.log(np.maximum(root_p, 1e-300))

    log_w = np.log(weights)[:, None]
    terms = log_w + log_cat_likes
    mx_c = np.max(terms, axis=0)
    site_ll = mx_c + np.log(np.sum(np.exp(terms - mx_c[None, :]), axis=0))
    return float(np.sum(pat_w * site_ll))


def score_frozen_gtr_gamma_expm_unguarded_ref(
    seqs_ordered: Sequence[str],
    edges: Sequence[Tuple[int, int, float]],
    pi: Sequence[float],
    Q: Sequence[Sequence[float]],
    cat_rates: Sequence[float],
    cat_weights: Sequence[float],
) -> float:
    """Independent unguarded site-by-site reference (no pattern compression, no 1e-15 floor, rooted at leaf 0)."""
    N = len(seqs_ordered)
    L = len(seqs_ordered[0]) if N else 0
    if N < 3 or L == 0:
        return 0.0
    pi_arr = np.asarray(pi, dtype=np.float64)
    Q_arr = np.asarray(Q, dtype=np.float64).reshape(4, 4)
    rates = np.asarray(cat_rates, dtype=np.float64)
    weights = np.asarray(cat_weights, dtype=np.float64)

    n_nodes = max(max(u, v) for u, v, _ in edges) + 1
    adj: List[List[Tuple[int, float]]] = [[] for _ in range(n_nodes)]
    for u, v, t in edges:
        adj[u].append((v, float(t)))
        adj[v].append((u, float(t)))

    # Root at a DIFFERENT node (leaf 0's neighbor) than score_frozen_gtr_gamma_expm to cross-check root invariance too!
    root = adj[0][0][0]
    parent = [-1] * n_nodes
    parent_len = [0.0] * n_nodes
    children: List[List[int]] = [[] for _ in range(n_nodes)]
    order: List[int] = [root]
    parent[root] = root
    for u in order:
        for v, t in adj[u]:
            if parent[v] == -1:
                parent[v] = u
                parent_len[v] = t
                children[u].append(v)
                order.append(v)

    P_cache = {
        (ci, ch): expm((float(rates[ci]) * max(0.0, parent_len[ch])) * Q_arr)
        for ci in range(len(rates))
        for ch in range(n_nodes)
        if ch != root
    }

    total_ll = 0.0
    for c in range(L):
        site_p = 0.0
        for ci in range(len(rates)):
            vals: Dict[int, np.ndarray] = {}
            for u in reversed(order):
                if u < N:
                    ch_b = seqs_ordered[u][c]
                    if ch_b in BASE_TO_IDX:
                        v = np.zeros(4, dtype=np.float64)
                        v[BASE_TO_IDX[ch_b]] = 1.0
                    else:
                        v = np.ones(4, dtype=np.float64)
                    vals[u] = v
                else:
                    acc = np.ones(4, dtype=np.float64)
                    for ch in children[u]:
                        acc *= P_cache[(ci, ch)] @ vals.pop(ch)
                    vals[u] = acc
            site_p += float(weights[ci]) * float(pi_arr @ vals[root])
        total_ll += math.log(site_p)
    return float(total_ll)


def parse_newick_bipartitions(newick: str, min_branch_len: float = 0.0) -> Tuple[frozenset[str], set[frozenset[str]]]:
    """Parse an unrooted Newick string into (all_leaves, set of canonical nontrivial bipartitions)."""
    s = newick.strip().rstrip(";").strip()
    idx = 0
    n = len(s)
    children: List[List[int]] = []
    lengths: List[float] = []
    labels: List[str | None] = []

    def new_node() -> int:
        nid = len(children)
        children.append([])
        lengths.append(0.0)
        labels.append(None)
        return nid

    def skip_ws() -> None:
        nonlocal idx
        while idx < n and s[idx].isspace():
            idx += 1

    def read_label() -> str:
        nonlocal idx
        skip_ws()
        if idx < n and s[idx] == "'":
            idx += 1
            buf = []
            while idx < n:
                if s[idx] == "'":
                    if idx + 1 < n and s[idx + 1] == "'":
                        buf.append("'")
                        idx += 2
                    else:
                        idx += 1
                        break
                else:
                    buf.append(s[idx])
                    idx += 1
            return "".join(buf)
        start = idx
        while idx < n and s[idx] not in "(),:;":
            idx += 1
        return s[start:idx].strip()

    def parse_subtree() -> int:
        nonlocal idx
        skip_ws()
        u = new_node()
        if idx < n and s[idx] == "(":
            idx += 1
            while True:
                ch = parse_subtree()
                children[u].append(ch)
                skip_ws()
                if idx < n and s[idx] == ",":
                    idx += 1
                elif idx < n and s[idx] == ")":
                    idx += 1
                    break
                else:
                    raise ValueError(f"Malformed Newick near pos {idx}")
            _ = read_label()
        else:
            labels[u] = read_label()
        skip_ws()
        if idx < n and s[idx] == ":":
            idx += 1
            start = idx
            while idx < n and s[idx] not in "(),;":
                idx += 1
            try:
                lengths[u] = float(s[start:idx].strip())
            except ValueError:
                lengths[u] = 0.0
        return u

    root = parse_subtree()
    leaf_sets: Dict[int, frozenset[str]] = {}

    def collect(u: int) -> frozenset[str]:
        if not children[u]:
            ls = frozenset([labels[u] or ""])
        else:
            acc = set()
            for ch in children[u]:
                acc.update(collect(ch))
            ls = frozenset(acc)
        leaf_sets[u] = ls
        return ls

    all_leaves = collect(root)
    N = len(all_leaves)
    splits: set[frozenset[str]] = set()
    for u in range(len(children)):
        if u == root or not children[u]:
            continue
        if lengths[u] < min_branch_len:
            continue
        side = leaf_sets[u]
        if 1 < len(side) < N - 1:
            comp = all_leaves - side
            canon = side if (len(side), sorted(side)) < (len(comp), sorted(comp)) else comp
            splits.add(canon)
    return all_leaves, splits


def restrict_splits(splits: set[frozenset[str]], keep_leaves: frozenset[str]) -> set[frozenset[str]]:
    """Prune bipartitions onto a specified leaf subset without refitting the tree."""
    n = len(keep_leaves)
    if n < 4:
        return set()
    out: set[frozenset[str]] = set()
    for sp in splits:
        s1 = sp & keep_leaves
        s2 = keep_leaves - s1
        if 1 < len(s1) < n - 1:
            canon = s1 if (len(s1), sorted(s1)) < (len(s2), sorted(s2)) else s2
            out.add(canon)
    return out


def compare_trees_nrf(
    nwk_a: str,
    nwk_b: str,
    *,
    keep_leaves: Sequence[str] | None = None,
) -> Dict[str, object]:
    """Unrooted nontrivial bipartition nRF + incompatible vs unresolved breakdown (optionally pruned to keep_leaves)."""
    leaves_a, splits_a = parse_newick_bipartitions(nwk_a)
    leaves_b, splits_b = parse_newick_bipartitions(nwk_b)
    common = leaves_a & leaves_b
    if keep_leaves is not None:
        common = common & frozenset(keep_leaves)
    if len(common) < 4:
        return {
            "n_common_leaves": len(common),
            "n_splits_a": 0,
            "n_splits_b": 0,
            "shared_splits": 0,
            "only_a": 0,
            "only_b": 0,
            "incompatible_a": 0,
            "unresolved_in_b": 0,
            "incompatible_b": 0,
            "unresolved_in_a": 0,
            "nRF": 0.0,
        }

    sa = restrict_splits(splits_a, common)
    sb = restrict_splits(splits_b, common)
    only_a = sa - sb
    only_b = sb - sa
    denom = len(sa) + len(sb)
    nrf = (len(only_a) + len(only_b)) / denom if denom > 0 else 0.0

    def is_incompatible(sp: frozenset[str], other_set: set[frozenset[str]]) -> bool:
        sc = common - sp
        for o in other_set:
            oc = common - o
            if (sp & o) and (sp & oc) and (sc & o) and (sc & oc):
                return True
        return False

    incomp_a = sum(1 for sp in only_a if is_incompatible(sp, sb))
    incomp_b = sum(1 for sp in only_b if is_incompatible(sp, sa))
    return {
        "n_common_leaves": len(common),
        "n_splits_a": len(sa),
        "n_splits_b": len(sb),
        "shared_splits": len(sa & sb),
        "only_a": len(only_a),
        "only_b": len(only_b),
        "incompatible_a": incomp_a,
        "unresolved_in_b": len(only_a) - incomp_a,
        "incompatible_b": incomp_b,
        "unresolved_in_a": len(only_b) - incomp_b,
        "nRF": float(nrf),
    }


def splits_displayed_by_alignment(
    splits: Sequence[frozenset[str]],
    all_leaves: frozenset[str],
    records: Sequence[Tuple[str, str]],
) -> Set[frozenset[str]]:
    """Return the subset of splits displayed by >= 1 observed ACGT alignment column (disjoint base sets across sides)."""
    if not splits or not records:
        return set()
    by_name = {nm: sq for nm, sq in records}
    leaf_list = sorted(all_leaves)
    leaf_idx = {nm: i for i, nm in enumerate(leaf_list)}
    L = len(by_name[leaf_list[0]])
    n = len(leaf_list)
    mat = np.full((n, L), 4, dtype=np.uint8)
    for i, nm in enumerate(leaf_list):
        b = np.frombuffer(by_name[nm].encode("ascii"), dtype=np.uint8)
        mat[i, b == ord("A")] = 0
        mat[i, b == ord("C")] = 1
        mat[i, b == ord("G")] = 2
        mat[i, b == ord("T")] = 3

    # Restrict strictly to variable columns (huge speedup on conserved plastomes!)
    var_cols: List[int] = []
    for c in range(L):
        col = mat[:, c]
        obs = col[col < 4]
        if obs.size >= 4 and np.any(obs != obs[0]):
            var_cols.append(c)
    if not var_cols:
        return set()
    vmat = mat[:, var_cols]  # (n, V)
    # Represent each base presence bitmask (4 bits) per taxon x variable site: 1<<base if <4 else 0
    bits = np.where(vmat < 4, 1 << np.minimum(vmat, 3), 0).astype(np.uint8)

    displayed: Set[frozenset[str]] = set()
    for sp in splits:
        a_idx = [leaf_idx[nm] for nm in sp if nm in leaf_idx]
        b_idx = [leaf_idx[nm] for nm in (all_leaves - sp) if nm in leaf_idx]
        if len(a_idx) < 2 or len(b_idx) < 2:
            continue
        has_rep_a = np.any(np.stack([np.sum(vmat[a_idx, :] == b, axis=0) >= 2 for b in range(4)], axis=0), axis=0)
        has_rep_b = np.any(np.stack([np.sum(vmat[b_idx, :] == b, axis=0) >= 2 for b in range(4)], axis=0), axis=0)
        mask_a = np.bitwise_or.reduce(bits[a_idx, :], axis=0)
        mask_b = np.bitwise_or.reduce(bits[b_idx, :], axis=0)
        # Displayed iff >=1 column has >=1 repeated ACGT state (>=2 taxa) on EACH side AND strictly disjoint base sets across sides
        if np.any(has_rep_a & has_rep_b & ((mask_a & mask_b) == 0)):
            displayed.add(sp)
    return displayed


def compare_trees_quartets(
    nwk_a: str,
    nwk_b: str,
    *,
    keep_leaves: Sequence[str] | None = None,
    max_quartets: int = 20000,
    seed: int = 42,
) -> Dict[str, object]:
    """Quartet discordance among jointly resolved quartets plus resolved coverage (exact if C(N,4) <= max_quartets)."""
    leaves_a, splits_a = parse_newick_bipartitions(nwk_a)
    leaves_b, splits_b = parse_newick_bipartitions(nwk_b)
    common_set = leaves_a & leaves_b
    if keep_leaves is not None:
        common_set = common_set & frozenset(keep_leaves)
    common = sorted(common_set)
    n = len(common)
    if n < 4:
        return {
            "n_common_leaves": n,
            "total_possible_quartets": 0,
            "mode": "empty",
            "n_evaluated": 0,
            "resolved_a_frac": 0.0,
            "resolved_b_frac": 0.0,
            "jointly_resolved": 0,
            "resolved_coverage": 0.0,
            "discordant_among_jointly_resolved": 0,
            "quartet_discordance": None,
        }

    idx = {nm: i for i, nm in enumerate(common)}
    full_mask = (1 << n) - 1

    def to_masks(splits: set[frozenset[str]]) -> List[int]:
        masks = []
        seen = set()
        for sp in splits:
            m = 0
            for nm in sp:
                if nm in idx:
                    m |= 1 << idx[nm]
            k = m.bit_count()
            if 1 < k < n - 1:
                c = full_mask ^ m
                cm = m if m < c else c
                if cm not in seen:
                    seen.add(cm)
                    masks.append(cm)
        return masks

    masks_a = to_masks(splits_a)
    masks_b = to_masks(splits_b)
    total_q = math.comb(n, 4)
    if total_q <= max_quartets:
        mode = "exact"
        quartets = list(itertools.combinations(range(n), 4))
    else:
        mode = "deterministic_sample"
        rng = _random.Random(seed)
        seen_q: Set[Tuple[int, int, int, int]] = set()
        quartets = []
        while len(quartets) < max_quartets:
            q = tuple(sorted(rng.sample(range(n), 4)))
            if q not in seen_q:
                seen_q.add(q)
                quartets.append(q)

    def resolve(q: Tuple[int, int, int, int], masks: List[int]) -> int:
        b0, b1, b2, b3 = 1 << q[0], 1 << q[1], 1 << q[2], 1 << q[3]
        qm = b0 | b1 | b2 | b3
        for m in masks:
            sub = m & qm
            if sub.bit_count() == 2:
                if not (sub & b0):
                    sub = qm ^ sub
                if sub & b1:
                    return 1
                if sub & b2:
                    return 2
                return 3
        return 0

    res_a = 0
    res_b = 0
    joint = 0
    disc = 0
    for q in quartets:
        ra = resolve(q, masks_a)
        rb = resolve(q, masks_b)
        if ra:
            res_a += 1
        if rb:
            res_b += 1
        if ra and rb:
            joint += 1
            if ra != rb:
                disc += 1

    n_ev = len(quartets)
    return {
        "n_common_leaves": n,
        "total_possible_quartets": int(total_q),
        "mode": mode,
        "n_evaluated": n_ev,
        "resolved_a_frac": res_a / n_ev,
        "resolved_b_frac": res_b / n_ev,
        "jointly_resolved": joint,
        "resolved_coverage": joint / n_ev,
        "discordant_among_jointly_resolved": disc,
        "quartet_discordance": (disc / joint) if joint > 0 else None,
    }
