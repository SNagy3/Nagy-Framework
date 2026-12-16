#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
syracuse_ultimate.py
--------------------
Ultimate end-to-end analyzer for Syracuse (Collatz) odd-residue dynamics mod 2^m.

Features:
- Builds the odd-only map f(r) = (3r+1) / 2^{v2(3r+1)} (mod 2^m)
- Extracts all directed cycles of the functional graph over odd residues
- For every cycle:
    * Computes t-values (v2(3r+1))
    * Histogram + mean t (t̄)
    * Dangerous vs Safe (threshold log2(3))
    * Equidistribution tests vs finite-modulus 2-adic law (chi², KL)
    * Saves per-cycle JSON rows, optional histogram charts
- For a range (or list) of m:
    * Aggregates counts, min/mean t̄, #dangerous, #equidistributed
    * Reports a "healing" modulus (first m' with 0 dangerous in the scan window)
- Outputs:
    * {out}/m_{m}/cycles.jsonl   (one JSON object per cycle)
    * {out}/m_{m}/cycles.csv
    * {out}/m_{m}/cycle_{k}_hist.png (optional charts)
    * {out}/summary.json         (aggregate of all m)
    * {out}/summary.csv

Author: (You)
Date: 2025-09-01
"""

import argparse
import csv
import json
import math
import os
import sys
import time
from collections import defaultdict, Counter

# Optional speed-ups
try:
    import numpy as np  # Not required; used if available
    HAVE_NUMPY = True
except Exception:
    HAVE_NUMPY = False

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    HAVE_MPL = True
except Exception:
    HAVE_MPL = False


LOG2_3 = math.log2(3.0)
EPS = 1e-12


# ---------------------------- Core arithmetic ---------------------------- #

def v2(x: int) -> int:
    """2-adic valuation of x: highest power of 2 dividing x.
    Uses bit trick: t = trailing_zeros(x)."""
    return (x & -x).bit_length() - 1


def next_odd_mod(r: int, m: int) -> int:
    """Return f(r) = (3r+1)/2^{v2(3r+1)} reduced modulo 2^m, as an odd residue."""
    t = v2(3*r + 1)
    y = (3*r + 1) >> t  # odd integer (not yet reduced)
    y &= (1 << m) - 1   # modulo 2^m
    # Ensure odd: if zero (rare only if y == 0 mod 2^m), then represent it as 2^m - 1 (odd max)
    if y == 0:
        y = (1 << m) - 1
    if (y & 1) == 0:
        # Theoretically should be odd; guard for safety
        y |= 1
    return y


def idx_to_res(i: int) -> int:
    """Map index i -> odd residue r = 2*i + 1."""
    return (i << 1) | 1


def res_to_idx(r: int) -> int:
    """Map odd residue r -> index i so that r = 2*i + 1."""
    return (r - 1) >> 1


def build_next_index_table(m: int):
    """Build next-index mapping array for odd residues modulo 2^m.
    Returns: next_idx (list[int]) of length N=2^{m-1}.
    """
    N = 1 << (m - 1)
    mask = (1 << m) - 1
    next_idx = [0] * N

    # Optional vectorized path if NumPy exists (faster for larger m)
    if HAVE_NUMPY and N >= 1 << 18:
        r = (np.arange(N, dtype=np.uint64) << 1) | 1  # odd residues
        x = 3*r + 1
        # v2 via trailing zeros: use lowest set bit trick
        lowbit = x & (-x)
        t = np.zeros_like(x, dtype=np.uint64)
        # trailing zeros count = bit_length(lowbit)-1; but numpy lacks bit_length elementwise; emulate
        # Use lookup for bytes; but for simplicity, loop once (still vectorized arithmetic around).
        # Fallback to Python loop if this isn't performant enough.
        # Here, do a small Python-side loop per element; acceptable if not too large.
        # But to keep code consistent, switch to scalar loop for v2.
        for i in range(N):
            xi = int(x[i])
            ti = (xi & -xi).bit_length() - 1
            t[i] = ti
        y = (x >> t) & mask
        # ensure odd nonzero
        y = np.where(y == 0, mask, y)
        y |= 1
        next_idx = (((y - 1) >> 1)).astype(np.uint64).tolist()
        return next_idx

    # Scalar fallback (fast enough up to ~2 million nodes)
    for i in range(N):
        r = (i << 1) | 1
        y = next_odd_mod(r, m)
        next_idx[i] = (y - 1) >> 1
    return next_idx


# ---------------------------- Cycle extraction --------------------------- #

def extract_cycles(next_idx):
    """Extract all directed cycles from a functional graph defined by next_idx.
    Returns: list of cycles, each as a list of node indices.
    """
    N = len(next_idx)
    state = [0] * N           # 0=unseen, 1=visiting, 2=done
    parent = [-1] * N
    cycles = []

    for s in range(N):
        if state[s] != 0:
            continue
        u = s
        while True:
            state[u] = 1
            v = next_idx[u]
            if state[v] == 0:
                parent[v] = u
                u = v
                continue
            if state[v] == 1:
                # Found a cycle: unwind from v back to v
                cyc = [v]
                w = u
                while w != v:
                    cyc.append(w)
                    w = parent[w]
                cyc.reverse()
                cycles.append(cyc)
            # Mark the path from u to s as done
            w = u
            while w != -1 and state[w] == 1:
                state[w] = 2
                w = parent[w]
            break
    return cycles


# ----------------------- Statistics & distributions ---------------------- #

def expected_pmf_finite_modulus(m: int):
    """Finite-modulus correction to 2-adic law: on odd residues modulo 2^m,
    P(t=j) = 2^{-j} for 1<=j<m, and P(t=m) = 2^{1-m} (tail mass).
    Returns dict j->p_j for j in [1..m].
    """
    pmf = {j: 2.0**(-j) for j in range(1, m)}
    pmf[m] = 2.0**(1 - m)
    # tiny renorm (should already sum exactly to 1 in reals)
    total = sum(pmf.values())
    if abs(total - 1.0) > 1e-15:
        for j in pmf:
            pmf[j] /= total
    return pmf


def cycle_t_values(residues):
    """Return list of t-values for the given residues (integers)."""
    return [v2(3*r + 1) for r in residues]


def histogram_t(t_list, m):
    """Count t frequencies; keep bins 1..m; fold any t>m into bin m for finite-modulus view."""
    cnt = Counter()
    for t in t_list:
        if t < 1:
            continue
        if t > m:
            t = m
        cnt[t] += 1
    # Ensure all bins exist
    for j in range(1, m+1):
        cnt.setdefault(j, 0)
    return dict(sorted(cnt.items()))


def chi_square(observed, expected, total_count):
    """Pearson chi-square statistic: sum ( (O - E)^2 / E ), E = total*expected[j].
    Returns chi2, dof, valid (expected bins >= threshold).
    """
    chi2 = 0.0
    dof = 0
    valid = True
    for j, p in expected.items():
        E = total_count * p
        O = observed.get(j, 0)
        if E <= 0:
            continue
        chi2 += (O - E) * (O - E) / E
        dof += 1
        # Rule of thumb: E >= 5 for all bins; track validity
        if E < 5:
            valid = False
    # Minus 1 constraint is typical for chi² goodness-of-fit; keep dof-1 if you later compute a p-value externally.
    return chi2, max(dof - 1, 1), valid


def kl_divergence_bits(observed, expected, total_count):
    """KL divergence D_emp||exp in bits. Uses small EPS smoothing to avoid log(0)."""
    D = 0.0
    # Convert observed counts to probabilities
    for j, p_exp in expected.items():
        p_obs = observed.get(j, 0) / max(total_count, 1)
        p_obs = max(p_obs, EPS)
        p_exp = max(p_exp, EPS)
        D += p_obs * math.log2(p_obs / p_exp)
    return max(D, 0.0)


def analyze_cycle(residues, m):
    """Compute all stats for one cycle."""
    L = len(residues)
    tvals = cycle_t_values(residues)
    tbar = sum(tvals) / L if L > 0 else float('nan')
    dangerous = tbar < LOG2_3

    hist = histogram_t(tvals, m)
    pmf = expected_pmf_finite_modulus(m)
    chi2, dof, chi2_valid = chi_square(hist, pmf, L)
    kl_bits = kl_divergence_bits(hist, pmf, L)

    return {
        "length": L,
        "avg_t": tbar,
        "dangerous": dangerous,
        "t_values": tvals,
        "histogram": hist,
        "chi2": chi2,
        "chi2_dof": dof,
        "chi2_valid": chi2_valid,
        "kl_bits": kl_bits,
    }


# ------------------------------- Plotting -------------------------------- #

def plot_histogram(hist, m, L, out_png):
    if not HAVE_MPL:
        return
    xs = list(range(1, m+1))
    ys = [hist.get(j, 0) for j in xs]

    # expected counts
    pmf = expected_pmf_finite_modulus(m)
    exp_counts = [pmf[j] * L for j in xs]

    plt.figure(figsize=(8, 4.8))
    plt.bar(xs, ys, label="Observed", alpha=0.7)
    plt.plot(xs, exp_counts, marker="o", linestyle="-", label="Expected (finite 2-adic)", linewidth=2)
    plt.title(f"Syracuse t-Distribution (m={m}, L={L})")
    plt.xlabel("t = v2(3r+1)")
    plt.ylabel("Count in cycle")
    plt.legend()
    plt.tight_layout()
    plt.savefig(out_png)
    plt.close()



# ------------------------------ LaTeX export ----------------------------- #

def _latex_escape(s: str) -> str:
    repl = {
        "&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#",
        "_": r"\_", "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}", "\\": r"\textbackslash{}",
    }
    out = []
    for ch in str(s):
        out.append(repl.get(ch, ch))
    return "".join(out)


def _read_cycles_csv(path):
    rows = []
    with open(path, "r", encoding="utf-8") as f:
        # simple CSV reader tolerant of quoted commas
        header = f.readline().rstrip("\n").split(",")
        for line in f:
            parts, cur, in_quote = [], "", False
            for c in line:
                if c == '"' and not in_quote:
                    in_quote = True
                    continue
                if c == '"' and in_quote:
                    in_quote = False
                    continue
                if c == "," and not in_quote:
                    parts.append(cur)
                    cur = ""
                    continue
                cur += c
            if cur:
                parts.append(cur.rstrip("\n"))
            row = dict(zip(header, parts))
            rows.append(row)
    return rows


def write_tex_report(out_root: str, summary_rows: list, title: str = "Syracuse Dynamics Report",
                     include_images: bool = True, max_figs_per_m: int = 10):
    """
    Generate a LaTeX report at {out_root}/report.tex using the summary and per-m CSV/PNGs.
    If include_images is True, it will include up to max_figs_per_m histogram images per m (if present).
    """
    tex_path = os.path.join(out_root, "report.tex")
    ensure_dir(out_root)

    # Preamble
    pre = r"""\documentclass[11pt]{article}
\usepackage[margin=1in]{geometry}
\usepackage{booktabs}
\usepackage{longtable}
\usepackage{graphicx}
\usepackage{float}
\usepackage{siunitx}
\usepackage[hidelinks]{hyperref}
\sisetup{round-mode=places,round-precision=6}
\title{%s}
\date{\today}
\begin{document}
\maketitle
\section*{Run Summary}
This report was auto-generated by \texttt{syracuse\_ultimate.py}. Below is an aggregate summary across all scanned moduli $m$.
\begin{longtable}{@{}r r r r S[table-format=1.6] S[table-format=3.2]@{}}
\toprule
$m$ & cycles & dangerous & equidistributed & min\_avg\_t & time (s) \\
\midrule
\endhead
%s
\bottomrule
\end{longtable}
"""

    # Summary rows
    lines = []
    for r in summary_rows:
        lines.append(f"{r['m']} & {r['num_cycles']} & {r['dangerous_cycles']} & {r['equidistributed_cycles']} & {r['min_avg_t']:.6f} & {r['elapsed_sec']:.2f} \\\\")
    summary_table = "\n".join(lines)

    with open(tex_path, "w", encoding="utf-8") as f:
        f.write(pre % (_latex_escape(title), summary_table))

        # Per-m sections
        for r in summary_rows:
            m = r["m"]
            subdir = os.path.join(out_root, f"m_{m}")
            cycles_csv = os.path.join(subdir, "cycles.csv")
            f.write(f"\n\\section*{{Modulus $m={m}$}}\n")
            if not os.path.exists(cycles_csv):
                f.write("No per-cycle CSV found.\\\\\n")
                continue
            rows = _read_cycles_csv(cycles_csv)

            # table
            f.write(r"\begin{longtable}{@{}r r S[table-format=1.6] c S[table-format=2.6] S[table-format=1.6]@{}}\toprule" + "\n")
            f.write(r"cycle & length & avg\_t & dang? & $\chi^{2}$ & KL (bits) \\ \midrule \endhead" + "\n")
            # sort by increasing avg_t (most dangerous first)
            try:
                rows_sorted = sorted(rows, key=lambda x: float(x.get("avg_t","inf")))
            except Exception:
                rows_sorted = rows
            for row in rows_sorted:
                cyc_id = row.get("cycle_id","")
                length = row.get("length","")
                avg_t = row.get("avg_t","")
                dang = "Yes" if row.get("dangerous","False") in ("True","true","1", True) else "No"
                chi2 = row.get("chi2","")
                kl = row.get("kl_bits","")
                f.write(f"{cyc_id} & {length} & {avg_t} & {dang} & {chi2} & {kl} \\\\\n")
            f.write("\\bottomrule\n\\end{longtable}\n")

            # Optional figures
            if include_images:
                # collect pngs
                pngs = [x for x in os.listdir(subdir) if x.startswith("cycle_") and x.endswith("_hist.png")]
                pngs.sort(key=lambda s: int(s.split("_")[1]))  # by cycle index
                if pngs:
                    f.write("\\subsection*{Histogram Figures}\n")
                    for i, png in enumerate(pngs[:max_figs_per_m]):
                        figpath = os.path.join(subdir, png).replace("\\", "/")
                        f.write("\\begin{figure}[H]\n\\centering\n")
                        f.write(f"\\includegraphics[width=\\textwidth]{{{_latex_escape(figpath)}}}\n")
                        f.write(f"\\caption{{t-distribution vs finite 2-adic expectation for cycle {i} at $m={m}$.}}\n")
                        f.write("\\end{figure}\n\n")

        # Healing statement
        healing_m = None
        for i, rr in enumerate(summary_rows):
            suffix = summary_rows[i:]
            if all(x["dangerous_cycles"] == 0 for x in suffix):
                healing_m = rr["m"]
                break
        if healing_m is not None:
            f.write(f"\\section*{{Healing}}Observed zero dangerous cycles from $m={healing_m}$ onward within this scan.\n")
        else:
            f.write("\\section*{Healing}No global healing observed within the scanned range.\n")

        f.write("\\end{document}\n")

    return tex_path

# ------------------------------ I/O helpers ------------------------------ #

def ensure_dir(path: str):
    os.makedirs(path, exist_ok=True)


def write_jsonl(rows, path):
    with open(path, "w", encoding="utf-8") as f:
        for row in rows:
            f.write(json.dumps(row, ensure_ascii=False) + "\n")


def write_csv(rows, path, fieldnames=None):
    if not rows:
        return
    if fieldnames is None:
        # infer fields from first row
        fieldnames = sorted(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for row in rows:
            w.writerow(row)


# ---------------------------- Per-m processing --------------------------- #

def process_single_m(m: int, out_root: str, make_charts: bool = False, keep_t_values: bool = False):
    t0 = time.time()
    subdir = os.path.join(out_root, f"m_{m}")
    ensure_dir(subdir)

    # Build mapping
    print(f"[m={m}] Building next-index table...", flush=True)
    next_idx = build_next_index_table(m)

    # Extract cycles
    print(f"[m={m}] Extracting cycles...", flush=True)
    cycles_idx = extract_cycles(next_idx)
    print(f"[m={m}] Found {len(cycles_idx)} cycles.", flush=True)

    # Analyze cycles
    rows = []
    jsonl_rows = []
    min_avg = float('inf')
    eq_count = 0
    dang_count = 0

    # Precompute mapping i->r for speed
    idx_to_r = [idx_to_res(i) for i in range(len(next_idx))]

    # Equidistribution threshold (tuned, can adjust): <= 0.05 bits
    KL_THRESH = 0.05

    for k, cyc in enumerate(cycles_idx):
        residues = [idx_to_r[i] for i in cyc]
        stats = analyze_cycle(residues, m)

        if stats["avg_t"] < min_avg:
            min_avg = stats["avg_t"]
        if stats["dangerous"]:
            dang_count += 1
        if stats["kl_bits"] <= KL_THRESH:
            eq_count += 1

        row = {
            "m": m,
            "cycle_id": k,
            "length": stats["length"],
            "avg_t": round(stats["avg_t"], 6),
            "dangerous": stats["dangerous"],
            "chi2": round(stats["chi2"], 6),
            "chi2_dof": stats["chi2_dof"],
            "chi2_valid": stats["chi2_valid"],
            "kl_bits": round(stats["kl_bits"], 6),
        }
        # histogram as compact string
        row["histogram"] = ";".join(f"{j}:{stats['histogram'].get(j,0)}" for j in range(1, m+1))

        if keep_t_values:
            row["t_values"] = ",".join(map(str, stats["t_values"]))

        rows.append(row)

        json_obj = {
            "m": m,
            "cycle_id": k,
            "residues": residues,
            **stats
        }
        if not keep_t_values:
            json_obj.pop("t_values", None)

        jsonl_rows.append(json_obj)

        if make_charts:
            out_png = os.path.join(subdir, f"cycle_{k}_hist.png")
            plot_histogram(stats["histogram"], m, stats["length"], out_png)

    # Save per-m files
    write_jsonl(jsonl_rows, os.path.join(subdir, "cycles.jsonl"))
    write_csv(rows, os.path.join(subdir, "cycles.csv"),
              fieldnames=["m","cycle_id","length","avg_t","dangerous","chi2","chi2_dof","chi2_valid","kl_bits","histogram"] + (["t_values"] if keep_t_values else []))

    elapsed = time.time() - t0
    print(f"[m={m}] Done in {elapsed:.2f}s | cycles={len(cycles_idx)} | dangerous={dang_count} | min_avg_t={min_avg:.6f} | eq_count={eq_count}", flush=True)
    return {
        "m": m,
        "num_cycles": len(cycles_idx),
        "dangerous_cycles": dang_count,
        "equidistributed_cycles": eq_count,
        "min_avg_t": min_avg,
        "elapsed_sec": elapsed,
    }


# ------------------------------- CLI / Main ------------------------------ #

def parse_args():
    # NOTE: LaTeX options added
    ap = argparse.ArgumentParser(description="Ultimate Syracuse (Collatz) modulo 2^m analyzer.")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--m-list", nargs="+", type=int, help="Explicit list of m values, e.g. 10 11 12 20 22")
    g.add_argument("--m-start", type=int, help="Start of m range (inclusive)")
    ap.add_argument("--m-end", type=int, help="End of m range (inclusive). Required if --m-start is set.")
    ap.add_argument("--out", type=str, default="out_syracuse", help="Output directory root")
    ap.add_argument("--charts", action="store_true", help="Save per-cycle histogram charts (requires matplotlib)")
    ap.add_argument("--keep-t-values", action="store_true", help="Include raw t-values in CSV/JSON (larger files)")
    # TeX options
    ap.add_argument("--tex", action="store_true", help="Emit a LaTeX report at {out}/report.tex")
    ap.add_argument("--tex-title", type=str, default="Syracuse Dynamics Report", help="LaTeX report title")
    ap.add_argument("--tex-max-figs-per-m", type=int, default=10, help="Max histogram figures per m in the LaTeX report")
    return ap.parse_args()

def main():
    args = parse_args()
    if args.m_start is not None and args.m_end is None:
        print("ERROR: --m-end is required when using --m-start", file=sys.stderr)
        sys.exit(2)

    if args.m_start is not None:
        m_values = list(range(args.m_start, args.m_end + 1))
    else:
        m_values = args.m_list

    out_root = args.out
    ensure_dir(out_root)

    summary_rows = []
    healing_m = None

    per_m_details = []
    for m in m_values:
        res = process_single_m(m, out_root, make_charts=args.charts, keep_t_values=args.keep_t_values)
        res["csv_path"] = os.path.join(out_root, f"m_{m}", "cycles.csv")
        per_m_details.append(res)
        summary_rows.append(res)

    # Determine the first m in the scanned list after which no dangerous cycles appear
    # We scan cumulative suffixes: the smallest m* such that for all m' >= m*, dangerous_cycles == 0
    for i, res in enumerate(summary_rows):
        suffix = summary_rows[i:]
        if all(r["dangerous_cycles"] == 0 for r in suffix):
            healing_m = res["m"]
            break

    # Save summary
    summ_json = {
        "moduli": [r["m"] for r in summary_rows],
        "summary": summary_rows,
        "healed_from_m_onward": healing_m
    }
    write_jsonl([summ_json], os.path.join(out_root, "summary.json"))
    write_csv(summary_rows, os.path.join(out_root, "summary.csv"),
              fieldnames=["m","num_cycles","dangerous_cycles","equidistributed_cycles","min_avg_t","elapsed_sec","csv_path"])

    # Optionally emit LaTeX report
    if args.tex:
        tex_path = write_tex_report(out_root, summary_rows, title=args.tex_title,
                                    include_images=args.charts, max_figs_per_m=args.tex_max_figs_per_m)
        print(f"LaTeX report written to: {tex_path}")
# Optionally emit LaTeX report
    if args.tex:
        tex_path = write_tex_report(out_root, summary_rows, title=args.tex_title,
                                    include_images=args.charts, max_figs_per_m=args.tex_max_figs_per_m)
        print(f"LaTeX report written to: {tex_path}")

    print("\n=== SUMMARY ===")
    for r in summary_rows:
        print(f"m={r['m']:>2} | cycles={r['num_cycles']:>7} | dangerous={r['dangerous_cycles']:>4} | min_avg_t={r['min_avg_t']:.6f} | time={r['elapsed_sec']:.2f}s")
    if healing_m is not None:
        print(f"Global healing observed from m={healing_m} onward (within scanned range).")
    else:
        print("No healing modulus within the scanned range (some dangerous cycles persist).")


if __name__ == "__main__":
    main()
