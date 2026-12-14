#!/usr/bin/env python3
"""TP2-3 - Turns resultats_campagne.csv into LaTeX tables and data files for pgfplots.

Usage: python3 analyse.py [resultats_campagne.csv] [output folder]
Default output folder: ../rapport_tp2/donnees

For each configuration (version, pivot, size, nb of threads) we keep the best
(minimum) time of the runs. The qsort reference of a size is the minimum of all
the qsort times measured for this size.
"""

import csv
import math
import os
import sys
from collections import defaultdict

CSV_FILE = sys.argv[1] if len(sys.argv) > 1 else "resultats_campagne.csv"
OUT_DIR = sys.argv[2] if len(sys.argv) > 2 else os.path.join("..", "rapport_tp2", "donnees")

# The sizes are named A, B, C, D... in increasing order: file names and LaTeX
# macros (\\TailleA, \\TqsortA...) do not depend on the sizes of the campaign.
SIZE_NAME = {}
VERSION_NAME = {"shared": "partagee", "numa": "locale"}


def fr(text):
    """French decimal separator."""
    return text.replace(".", ",")


def fmt_time(x):
    """Time in seconds with 3 significant digits, never in scientific notation."""
    if x >= 100:
        return fr("%.0f" % x)
    decimals = max(0, 2 - int(math.floor(math.log10(x))))
    return fr("%.*f" % (decimals, x))


def fmt_ratio(x):
    return fr("%.2f" % x) if x < 10 else fr("%.1f" % x)


def size_label(n):
    """n = m x 10^k written as $10^k$ or $m \\cdot 10^k$."""
    k = 0
    while n % 10 == 0 and n >= 10:
        n //= 10
        k += 1
    if k == 0:
        return "$%d$" % n
    return "$10^{%d}$" % k if n == 1 else "$%d \\cdot 10^{%d}$" % (n, k)


# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------
rows = []
with open(CSV_FILE) as f:
    for r in csv.DictReader(f, delimiter=";"):
        rows.append({
            "version": r["version"], "pivot": int(r["pivot"]), "n": int(r["n"]),
            "threads": int(r["threads"]), "t_qsort": float(r["t_qsort"]),
            "t_local": float(r["t_local"]), "t_hqs": float(r["t_hqs"]),
            "imbalance": float(r["imbalance"]), "ok": int(r["ok"]),
            "realloc": int(r["realloc"]),
            "t_region": float(r["t_region"]) if r.get("t_region") else float("nan"),
        })

bad = [r for r in rows if r["ok"] != 1]
if bad:
    print("WARNING: %d runs with a wrong result" % len(bad))

best = {}                    # (version, pivot, n, threads) -> best run
qsort_ref = defaultdict(lambda: float("inf"))
qsort_max = defaultdict(float)
worst = defaultdict(float)   # (version, pivot, n, threads) -> slowest run
for r in rows:
    key = (r["version"], r["pivot"], r["n"], r["threads"])
    if key not in best or r["t_hqs"] < best[key]["t_hqs"]:
        best[key] = r
    worst[key] = max(worst[key], r["t_hqs"])
    qsort_ref[r["n"]] = min(qsort_ref[r["n"]], r["t_qsort"])
    qsort_max[r["n"]] = max(qsort_max[r["n"]], r["t_qsort"])

versions = sorted({k[0] for k in best}, key=lambda v: 0 if v == "shared" else 1)
pivots = sorted({k[1] for k in best})
sizes = sorted({k[2] for k in best})
threads = sorted({k[3] for k in best})
for i, n in enumerate(sizes):
    SIZE_NAME[n] = "ABCDEFGH"[i]

os.makedirs(OUT_DIR, exist_ok=True)


def write(name, text):
    with open(os.path.join(OUT_DIR, name), "w") as f:
        f.write(text)


def header(first_cols, first_spec):
    """Start of a tabular whose last columns are the nb of threads."""
    k = len(first_cols)
    t = "\\begin{tabular}{%s}\n\\toprule\n" % (first_spec + "r" * len(threads))
    t += " & " * k + "\\multicolumn{%d}{c}{Nombre de threads} \\\\\n" % len(threads)
    t += "\\cmidrule(l){%d-%d}\n" % (k + 1, k + len(threads))
    t += " & ".join(first_cols + [str(th) for th in threads]) + " \\\\\n\\midrule\n"
    return t


def get(v, p, n, t):
    return best.get((v, p, n, t))


# ---------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------
for v in versions:
    for p in pivots:
        suffix = "%s_p%d" % (VERSION_NAME[v], p)

        # Times (s)
        t = header(["Taille", "qsort (s)"], "lr")
        for n in sizes:
            cells = [size_label(n), fmt_time(qsort_ref[n])]
            for th in threads:
                r = get(v, p, n, th)
                cells.append(fmt_time(r["t_hqs"]) if r else "--")
            t += " & ".join(cells) + " \\\\\n"
        t += "\\bottomrule\n\\end{tabular}\n"
        write("tab_temps_%s.tex" % suffix, t)

        # Speedups and efficiencies
        t = header(["Taille", ""], "ll")
        for i, n in enumerate(sizes):
            r1 = get(v, p, n, 1)
            s_q, e_q, s_1, e_1 = [], [], [], []
            for th in threads:
                r = get(v, p, n, th)
                if r is None:
                    for col in (s_q, e_q, s_1, e_1):
                        col.append("--")
                    continue
                sq = qsort_ref[n] / r["t_hqs"]
                s_q.append(fmt_ratio(sq))
                e_q.append("%.0f" % (100 * sq / th))
                if r1:
                    s1 = r1["t_hqs"] / r["t_hqs"]
                    s_1.append(fmt_ratio(s1))
                    e_1.append("%.0f" % (100 * s1 / th))
                else:
                    s_1.append("--"); e_1.append("--")
            if i > 0:
                t += "\\midrule\n"
            t += "\\multirow{4}{*}{%s} & $S_{\\text{qsort}}$ & " % size_label(n) + " & ".join(s_q) + " \\\\\n"
            t += " & $e_{\\text{qsort}}$ (\\%) & " + " & ".join(e_q) + " \\\\\n"
            t += " & $S_{1}$ & " + " & ".join(s_1) + " \\\\\n"
            t += " & $e_{1}$ (\\%) & " + " & ".join(e_1) + " \\\\\n"
        t += "\\bottomrule\n\\end{tabular}\n"
        write("tab_acc_%s.tex" % suffix, t)

        # Fluctuation of the runs: (slowest - fastest) / fastest (%)
        t = header(["Taille", "qsort"], "lr")
        for n in sizes:
            cells = [size_label(n), "%.0f" % (100 * (qsort_max[n] - qsort_ref[n]) / qsort_ref[n])]
            for th in threads:
                r = get(v, p, n, th)
                cells.append("%.0f" % (100 * (worst[(v, p, n, th)] - r["t_hqs"]) / r["t_hqs"]) if r else "--")
            t += " & ".join(cells) + " \\\\\n"
        t += "\\bottomrule\n\\end{tabular}\n"
        write("tab_fluct_%s.tex" % suffix, t)

        # Share of the initial local sorts in the total time (%)
        t = header(["Taille"], "l")
        for n in sizes:
            cells = [size_label(n)]
            for th in threads:
                r = get(v, p, n, th)
                cells.append("%.0f" % (100 * r["t_local"] / r["t_hqs"]) if r and r["t_hqs"] > 0 else "--")
            t += " & ".join(cells) + " \\\\\n"
        t += "\\bottomrule\n\\end{tabular}\n"
        write("tab_part_tri_%s.tex" % suffix, t)

        # Data files for the plots
        for n in sizes:
            lines = ["threads t_hqs t_max t_ideal t_local s_qsort s_un eff eff_un"]
            r1 = get(v, p, n, 1)
            for th in threads:
                r = get(v, p, n, th)
                if r is None:
                    continue
                sq = qsort_ref[n] / r["t_hqs"]
                s1 = r1["t_hqs"] / r["t_hqs"] if r1 else float("nan")
                t_ideal = r1["t_hqs"] / th if r1 else float("nan")   # T(1)/P
                lines.append("%d %.6e %.6e %.6e %.6e %.4f %.4f %.4f %.4f" % (
                    th, r["t_hqs"], worst[(v, p, n, th)], t_ideal, r["t_local"], sq, s1, sq / th, s1 / th))
            write("acc_%s_%s.dat" % (suffix, SIZE_NAME[n]), "\n".join(lines) + "\n")

# Gain of the local lists: T(shared tables) / T(local lists), same pivot
if "shared" in versions and "numa" in versions:
    for p in pivots:
        t = header(["Taille"], "l")
        for n in sizes:
            cells = [size_label(n)]
            lines = ["threads gain"]
            for th in threads:
                a, b = get("shared", p, n, th), get("numa", p, n, th)
                if a and b:
                    g = a["t_hqs"] / b["t_hqs"]
                    cells.append(fmt_ratio(g))
                    lines.append("%d %.4f" % (th, g))
                else:
                    cells.append("--")
            t += " & ".join(cells) + " \\\\\n"
            write("gain_p%d_%s.dat" % (p, SIZE_NAME[n]), "\n".join(lines) + "\n")
        t += "\\bottomrule\n\\end{tabular}\n"
        write("tab_gain_numa_p%d.tex" % p, t)

        t = header(["Taille"], "l")
        for n in sizes:
            cells = [size_label(n)]
            for th in threads:
                r = get("numa", p, n, th)
                cells.append(str(r["realloc"]) if r else "--")
            t += " & ".join(cells) + " \\\\\n"
        t += "\\bottomrule\n\\end{tabular}\n"
        write("tab_realloc_p%d.tex" % p, t)

# Pivot choice: imbalance (max size / ideal size) and time, shared tables
if len(pivots) == 2 and "shared" in versions:
    big = [th for th in threads if th >= 4][-2:] or threads[-2:]
    spec = "l" + "rr" * len(big) + "rr"
    t = "\\begin{tabular}{%s}\n\\toprule\n" % spec
    t += " & " + " & ".join("\\multicolumn{2}{c}{Déséquilibre, %d threads}" % th for th in big)
    t += " & \\multicolumn{2}{c}{Temps (s), %d threads} \\\\\n" % big[0]
    col = 2
    for _ in big + [0]:
        t += "\\cmidrule(lr){%d-%d}" % (col, col + 1)
        col += 2
    t += "\nTaille" + " & pivot 0 & pivot 1" * (len(big) + 1) + " \\\\\n\\midrule\n"
    for n in sizes:
        cells = [size_label(n)]
        for th in big:
            for p in pivots:
                r = get("shared", p, n, th)
                cells.append(fr("%.3f" % r["imbalance"]) if r else "--")
        for p in pivots:
            r = get("shared", p, n, big[0])
            cells.append(fmt_time(r["t_hqs"]) if r else "--")
        t += " & ".join(cells) + " \\\\\n"
    t += "\\bottomrule\n\\end{tabular}\n"
    write("tab_pivot.tex", t)

# Check of the internal timer: whole parallel region (measured from outside,
# with the creation of the threads) / time measured inside by thread 0
if "shared" in versions:
    for p in pivots:
        t = header(["Taille"], "l")
        for n in sizes:
            cells = [size_label(n)]
            for th in threads:
                r = get("shared", p, n, th)
                ok = r is not None and r["t_region"] == r["t_region"]
                cells.append(fmt_ratio(r["t_region"] / r["t_hqs"]) if ok else "--")
            t += " & ".join(cells) + " \\\\\n"
        t += "\\bottomrule\n\\end{tabular}\n"
        write("tab_region_partagee_p%d.tex" % p, t)

# A few numbers and the size labels for the text
macros = ["%% Generated by analyse.py from %s" % os.path.basename(CSV_FILE)]
for n in sizes:
    macros.append("\\newcommand{\\Tqsort%s}{%s}" % (SIZE_NAME[n], fmt_time(qsort_ref[n])))
    macros.append("\\newcommand{\\Taille%s}{%s}" % (SIZE_NAME[n], size_label(n)))
write("chiffres.tex", "\n".join(macros) + "\n")

# Summary on the terminal
print("Configurations: %d, runs: %d, files written in %s" % (len(best), len(rows), OUT_DIR))
for v in versions:
    for p in pivots:
        for n in sizes:
            line = "%-6s p%d n=%-9d" % (v, p, n)
            for th in threads:
                r = get(v, p, n, th)
                if r:
                    line += "  %2d:S=%5.2f" % (th, qsort_ref[n] / r["t_hqs"])
            print(line)
