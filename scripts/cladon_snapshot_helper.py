"""Build and invoke isolated CLADON release environments (1.2.0, 1.2.1, 1.11.0) with read-only full-precision model snapshots.

Zero algorithmic modification: each instrumented venv installs the exact PyPI wheel for the pinned release,
inserts an environment-variable-gated (CLADON_SNAPSHOT_JSON / CLADON_CANON_JSON) read-only state dump after
inference completes, and rebuilds libcladon_native using cladon.build_native. Every release is validated
against an untouched PyPI wheel venv for bit-exact parity on newick, reported log-likelihood, and alpha.
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

V12X_SNAP_TARGET = """    g_last_phylo.used_c20 = eng.has_c20 ? 1 : 0;
    g_last_phylo.used_indel = eng.has_aux_indel ? 1 : 0;
    return 0;"""

V12X_SNAP_REPLACEMENT = r"""    g_last_phylo.used_c20 = eng.has_c20 ? 1 : 0;
    g_last_phylo.used_indel = eng.has_aux_indel ? 1 : 0;
    if (const char* snap_path = std::getenv("CLADON_SNAPSHOT_JSON"); snap_path && snap_path[0]) {
        eng.invalidate_all();
        double fresh_ll = T.edges.empty() ? 0.0 : eng.edge_loglik(T, 0, T.edges[0].length);
        if (std::FILE* fp = std::fopen(snap_path, "wb")) {
            auto write_jstr = [&](const std::string& st) {
                std::fputc('"', fp);
                for (unsigned char ch : st) {
                    if (ch == '"' || ch == '\\') { std::fputc('\\', fp); std::fputc((int)ch, fp); }
                    else if (ch == '\n') std::fputs("\\n", fp);
                    else if (ch == '\r') std::fputs("\\r", fp);
                    else if (ch == '\t') std::fputs("\\t", fp);
                    else std::fputc((int)ch, fp);
                }
                std::fputc('"', fp);
            };
            auto write_vec = [&](const std::vector<double>& v) {
                std::fputc('[', fp);
                for (size_t i = 0; i < v.size(); ++i) {
                    if (i) std::fputc(',', fp);
                    std::fprintf(fp, "%.17g", v[i]);
                }
                std::fputc(']', fp);
            };
            std::fprintf(fp, "{\"engine\":\"v12x\",\"S\":%d,\"n_leaves\":%d,\"n_edges\":%zu,\"n_cats\":%zu,",
                         eng.model.S, T.N, T.edges.size(), eng.cat_rates.size());
            std::fprintf(fp, "\"reported_ll\":%.17g,\"fresh_ll\":%.17g,\"alpha\":%.17g,\"did_rc\":false,",
                         cur_ll, fresh_ll, best_alpha);
            std::fputs("\"pi\":", fp); write_vec(eng.model.pi);
            std::fputs(",\"evals\":", fp); write_vec(eng.model.evals);
            std::fputs(",\"U\":", fp); write_vec(eng.model.U);
            std::fputs(",\"Uinv\":", fp); write_vec(eng.model.Uinv);
            std::fputs(",\"cat_rates\":", fp); write_vec(eng.cat_rates);
            std::fputs(",\"cat_weights\":", fp); write_vec(eng.cat_weights);
            std::fputs(",\"edges\":[", fp);
            for (size_t e = 0; e < T.edges.size(); ++e) {
                if (e) std::fputc(',', fp);
                std::fprintf(fp, "[%d,%d,%.17g]", T.edges[e].u, T.edges[e].v, T.edges[e].length);
            }
            std::fputs("],\"canon_names\":[", fp);
            for (int i = 0; i < N; ++i) {
                if (i) std::fputc(',', fp);
                write_jstr(names[i]);
            }
            std::fputs("]}\n", fp);
            std::fclose(fp);
        }
    }
    return 0;"""

V111_SEARCH_TARGET = """    out.ll = log_likelihood(data, out.tree, model);
    out.alpha = model.alpha;"""

V111_SEARCH_REPLACEMENT = r"""    out.ll = log_likelihood(data, out.tree, model);
    out.alpha = model.alpha;
    if (const char* snap_path = std::getenv("CLADON_SNAPSHOT_JSON"); snap_path && snap_path[0]) {
        if (std::FILE* fp = std::fopen(snap_path, "wb")) {
            std::fprintf(fp, "{\"engine\":\"pathml\",\"S\":%d,\"n_leaves\":%d,\"n_edges\":%zu,\"n_cats\":%d,",
                         S, out.tree.N, out.tree.edges.size(), RATES);
            std::fprintf(fp, "\"reported_ll\":%.17g,\"fresh_ll\":%.17g,\"alpha\":%.17g,\"model_idx\":%d,",
                         out.ll, out.ll, out.alpha, out.model);
            std::fputs("\"pi\":[", fp);
            for (int i = 0; i < S; ++i) { if (i) std::fputc(',', fp); std::fprintf(fp, "%.17g", model.pi[i]); }
            std::fputs("],\"Q\":[", fp);
            for (int i = 0; i < S * S; ++i) { if (i) std::fputc(',', fp); std::fprintf(fp, "%.17g", model.Q[i]); }
            std::fputs("],\"cat_rates\":[", fp);
            for (int i = 0; i < RATES; ++i) { if (i) std::fputc(',', fp); std::fprintf(fp, "%.17g", model.rate[i]); }
            std::fputs("],\"cat_weights\":[", fp);
            for (int i = 0; i < RATES; ++i) { if (i) std::fputc(',', fp); std::fprintf(fp, "%.17g", 1.0 / (double)RATES); }
            std::fputs("],\"edges\":[", fp);
            for (size_t e = 0; e < out.tree.edges.size(); ++e) {
                if (e) std::fputc(',', fp);
                std::fprintf(fp, "[%d,%d,%.17g]", out.tree.edges[e].u, out.tree.edges[e].v, out.tree.edges[e].length);
            }
            std::fputs("]}\n", fp);
            std::fclose(fp);
        }
    }"""

V111_ENGINE_RC_TARGET = """        # Exact Z_2 canonical-strand symmetry for reversible DNA ML phylogeny:
        if alphabet == "dna" and len(seqs_raw) >= 2 and _should_canonicalize_rc_aligned(
            seqs_raw, names_raw, distinguish_ambiguous=distinguish_ambig
        ):
            seqs_raw = [_revcomp_dna(sq) for sq in seqs_raw]"""

V111_ENGINE_RC_REPLACEMENT = """        # Exact Z_2 canonical-strand symmetry for reversible DNA ML phylogeny:
        _bench_did_rc = False
        if alphabet == "dna" and len(seqs_raw) >= 2 and _should_canonicalize_rc_aligned(
            seqs_raw, names_raw, distinguish_ambiguous=distinguish_ambig
        ):
            _bench_did_rc = True
            seqs_raw = [_revcomp_dna(sq) for sq in seqs_raw]"""

V111_ENGINE_NAMES_TARGET = """        canon_names = [x[2] for x in items]
        canon_seqs  = [x[3] for x in items]"""

V111_ENGINE_NAMES_REPLACEMENT = """        canon_names = [x[2] for x in items]
        canon_seqs  = [x[3] for x in items]
        _canon_json = os.environ.get("CLADON_CANON_JSON")
        if _canon_json:
            import json as _bjson
            with open(_canon_json, "w", encoding="utf-8") as _bfh:
                _bjson.dump({"did_rc": _bench_did_rc, "canon_names": canon_names, "n_taxa": N, "n_cols": M}, _bfh)"""


def _venv_python(venv_dir: Path) -> Path:
    return venv_dir / "bin" / "python"


def _run_checked(
    cmd: List[str],
    env: Dict[str, str] | None = None,
    timeout_s: int | None = None,
) -> subprocess.CompletedProcess:
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=timeout_s)
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return proc


def setup_cladon_env(version: str, env_root: Path, instrumented: bool = True) -> Path:
    """Create isolated venv for cladon==version (stock or read-only snapshot instrumented)."""
    tag = "inst" if instrumented else "stock"
    venv_dir = env_root / f"venv_cladon_{version.replace('.', '_')}_{tag}"
    py = _venv_python(venv_dir)
    marker = venv_dir / ".ready_v1"
    if marker.exists() and py.exists():
        return py

    venv_dir.parent.mkdir(parents=True, exist_ok=True)
    if not py.exists():
        _run_checked([sys.executable, "-m", "venv", str(venv_dir)])
    _run_checked([str(py), "-m", "pip", "install", "--quiet", "--upgrade", "pip"])
    _run_checked([str(py), "-m", "pip", "install", "--quiet", f"cladon=={version}", "numpy"])

    if instrumented:
        pkg_dir = Path(
            _run_checked([str(py), "-c", "import cladon, pathlib; print(pathlib.Path(cladon.__file__).parent)"]).stdout.strip()
        )
        native_dir = pkg_dir / "_native"
        if version.startswith("1.2."):
            cpp_path = native_dir / "cladon_native.cpp"
            src = cpp_path.read_text(encoding="utf-8")
            if "CLADON_SNAPSHOT_JSON" not in src:
                if V12X_SNAP_TARGET not in src:
                    raise RuntimeError(f"Snapshot anchor not found in {cpp_path} for cladon {version}")
                src = src.replace(V12X_SNAP_TARGET, V12X_SNAP_REPLACEMENT, 1)
                cpp_path.write_text(src, encoding="utf-8")
        else:
            hpp_path = native_dir / "cladon_tree_search.hpp"
            src = hpp_path.read_text(encoding="utf-8")
            if "CLADON_SNAPSHOT_JSON" not in src:
                if V111_SEARCH_TARGET not in src:
                    raise RuntimeError(f"PathML snapshot anchor not found in {hpp_path} for cladon {version}")
                src = "#include <cstdio>\n#include <cstdlib>\n" + src.replace(V111_SEARCH_TARGET, V111_SEARCH_REPLACEMENT, 1)
                hpp_path.write_text(src, encoding="utf-8")
            eng_path = pkg_dir / "engine.py"
            esrc = eng_path.read_text(encoding="utf-8")
            if "CLADON_CANON_JSON" not in esrc:
                if V111_ENGINE_RC_TARGET not in esrc or V111_ENGINE_NAMES_TARGET not in esrc:
                    raise RuntimeError(f"Canonicalization anchor not found in {eng_path} for cladon {version}")
                esrc = esrc.replace(V111_ENGINE_RC_TARGET, V111_ENGINE_RC_REPLACEMENT, 1)
                esrc = esrc.replace(V111_ENGINE_NAMES_TARGET, V111_ENGINE_NAMES_REPLACEMENT, 1)
                eng_path.write_text(esrc, encoding="utf-8")

        # Rebuild libcladon_native using cladon's own build_native(portable=True)
        _run_checked([str(py), "-c", "from cladon.build_native import build_native; build_native(portable=True, verbose=True)"])

    marker.write_text(f"cladon=={version} ({tag}) {platform.platform()}\n", encoding="utf-8")
    return py


def _worker_fit_cli(args: argparse.Namespace) -> None:
    """Subprocess entrypoint run INSIDE a target cladon venv."""
    import cladon  # type: ignore

    fasta_path = Path(args.fasta)
    records: List[Tuple[str, str]] = []
    cur_name: str | None = None
    chunks: List[str] = []
    with open(fasta_path, "r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_name is not None:
                    records.append((cur_name, "".join(chunks)))
                cur_name = line[1:].strip()
                chunks = []
            else:
                chunks.append(line)
        if cur_name is not None:
            records.append((cur_name, "".join(chunks)))

    t0 = time.perf_counter()
    eng = cladon.Cladon(device="cpu")
    res = eng.infer_tree(
        records,
        alphabet="dna",
        use_indel_model=False,
        use_c20_model=False,
        collapse_polytomies=bool(args.collapse_polytomies),
        min_support_collapse=float(args.min_support_collapse),
    )
    elapsed = time.perf_counter() - t0

    out: Dict[str, Any] = {
        "cladon_version": getattr(cladon, "__version__", "unknown"),
        "newick": res.newick,
        "reported_ll": float(res.loglik),
        "gamma_alpha": float(res.gamma_alpha),
        "wall_s": float(elapsed),
        "stats": dict(getattr(res, "stats", {}) or {}),
    }

    snap_path = os.environ.get("CLADON_SNAPSHOT_JSON")
    if snap_path and Path(snap_path).exists():
        snap = json.loads(Path(snap_path).read_text(encoding="utf-8"))
        if "Q" not in snap and all(k in snap for k in ("evals", "U", "Uinv")):
            import numpy as np

            S = int(snap["S"])
            ev = np.asarray(snap["evals"], dtype=np.float64)
            U = np.asarray(snap["U"], dtype=np.float64).reshape(S, S)
            Uinv = np.asarray(snap["Uinv"], dtype=np.float64).reshape(S, S)
            Q = (U * ev[None, :]) @ Uinv
            snap["Q"] = Q.ravel().tolist()
        canon_path = os.environ.get("CLADON_CANON_JSON")
        if canon_path and Path(canon_path).exists():
            canon = json.loads(Path(canon_path).read_text(encoding="utf-8"))
            snap["did_rc"] = bool(canon["did_rc"])
            snap["canon_names"] = list(canon["canon_names"])
        edges = snap.get("edges", [])
        snap["tree_length"] = float(sum(float(e[2]) for e in edges))
        snap["n_edges_at_floor_1e5"] = int(sum(1 for e in edges if float(e[2]) <= 1.01e-5))
        out["snapshot"] = snap

    Path(args.out_json).write_text(json.dumps(out), encoding="utf-8")


def run_cladon_fit(
    venv_python: Path,
    records: Sequence[Tuple[str, str]],
    *,
    capture_snapshot: bool = True,
    support_seed: int = 42,
    omp_threads: int = 2,
    collapse_polytomies: bool = False,
    min_support_collapse: float = 0.0,
    timeout_s: int = 600,
) -> Dict[str, Any]:
    """Run one isolated CLADON DNA tree fit in a subprocess and return full result (+ optional float64 snapshot)."""
    helper_path = Path(__file__).resolve()
    with tempfile.TemporaryDirectory(prefix="cladon_fit_") as td:
        td_path = Path(td)
        fasta_path = td_path / "aln.fasta"
        out_json = td_path / "result.json"
        snap_json = td_path / "snap.json"
        canon_json = td_path / "canon.json"
        with open(fasta_path, "w", encoding="utf-8") as fh:
            for nm, seq in records:
                fh.write(f">{nm}\n{seq}\n")

        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(omp_threads)
        env["CLADON_SUPPORT_SEED"] = str(support_seed)
        if capture_snapshot:
            env["CLADON_SNAPSHOT_JSON"] = str(snap_json)
            env["CLADON_CANON_JSON"] = str(canon_json)
        else:
            env.pop("CLADON_SNAPSHOT_JSON", None)
            env.pop("CLADON_CANON_JSON", None)

        cmd = [
            str(venv_python),
            str(helper_path),
            "fit",
            "--fasta",
            str(fasta_path),
            "--out-json",
            str(out_json),
            "--min-support-collapse",
            str(min_support_collapse),
        ]
        if collapse_polytomies:
            cmd.append("--collapse-polytomies")
        _run_checked(cmd, env=env, timeout_s=timeout_s)
        return json.loads(out_json.read_text(encoding="utf-8"))


def main() -> None:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p_fit = sub.add_parser("fit")
    p_fit.add_argument("--fasta", required=True)
    p_fit.add_argument("--out-json", required=True)
    p_fit.add_argument("--collapse-polytomies", action="store_true")
    p_fit.add_argument("--min-support-collapse", type=float, default=0.0)
    args = ap.parse_args()
    if args.cmd == "fit":
        _worker_fit_cli(args)


if __name__ == "__main__":
    main()
