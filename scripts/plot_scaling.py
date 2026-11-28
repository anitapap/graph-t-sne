"""Διαγράμματα κλιμάκωσης: επιτάχυνση ως προς τον αριθμό νημάτων p.

Χρήση (από τον κύριο φάκελο του repo):
    python3 scripts/plot_scaling.py results report/figures

Διαβάζει από τον φάκελο αποτελεσμάτων:
    serial.csv                       (το σειριακό, η βάση σύγκρισης)
    omp.csv, pthreads.csv, cilk.csv  (όσα υπάρχουν· τα υπόλοιπα αγνοούνται)

Φτιάχνει:
    speedup_total.pdf          ένα πάνελ ανά γράφο, μία γραμμή ανά μοντέλο
    speedup_phases_<model>.pdf ένα πάνελ ανά γράφο, μία γραμμή ανά φάση

Επιτάχυνση = (διάμεσος σειριακός χρόνος) / (διάμεσος παράλληλος χρόνος).
"""
import os
import sys
import pandas as pd
import matplotlib.pyplot as plt

src = sys.argv[1] if len(sys.argv) > 1 else "results"
out = sys.argv[2] if len(sys.argv) > 2 else "report/figures"
os.makedirs(out, exist_ok=True)

TIMES = ["t_P", "t_attr", "t_build", "t_com", "t_walk", "t_grad", "t_total"]
MODELS = [("omp", "OpenMP", "#2a78d6", "o"),
          ("pthreads", "Pthreads", "#eb6834", "s"),
          ("cilk", "OpenCilk", "#1baf7a", "^")]
PHASES = [("t_P", "P", "#2a78d6", "o"),
          ("t_attr", "έλξη", "#eb6834", "s"),
          ("t_tree", "χτίσιμο + κέντρα", "#1baf7a", "^"),
          ("t_walk", "walk", "#e87ba4", "D")]
INK, QUIET, GRID = "#1a1a1a", "#555555", "#e6e6e6"


def load(name):
    df = pd.read_csv(name)
    df["graph"] = df["graph"].str.replace("data/", "", regex=False)
    df["t_tree"] = df["t_build"] + df["t_com"]
    return df


serial = load(os.path.join(src, "serial.csv"))
base = serial.groupby("graph")[TIMES + ["t_tree", "n"]].median()
graphs = list(base.sort_values("n").index)          # μικρότερος γράφος πρώτος

par = {}
for key, *_ in MODELS:
    path = os.path.join(src, f"{key}.csv")
    if os.path.exists(path):
        par[key] = load(path).groupby(["graph", "p"])[TIMES + ["t_tree"]].median()
if not par:
    sys.exit("Δεν βρέθηκε κανένα από omp.csv, pthreads.csv, cilk.csv")

plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans"})


def panels(title_y):
    fig, axes = plt.subplots(1, len(graphs), figsize=(2.6 * len(graphs) + 0.6, 2.6),
                             sharey=True, squeeze=False)
    return fig, axes[0]


HW_THREADS = 4   # νήματα υλικού του μηχανήματος (2 πυρήνες x 2)


def style(ax, g, ps, first):
    ax.plot(ps, ps, color="#999999", linewidth=1, linestyle="--", zorder=0,
            label="ιδανική (= p)" if first else None)                          # ιδανική
    ax.set_ylim(0.5, 4.3)                       # η ιδανική κόβεται: εστίαση στα δεδομένα
    ax.axvline(HW_THREADS, color="#bbbbbb", linewidth=1, linestyle=":", zorder=0)
    if first:
        ax.text(HW_THREADS * 1.06, 0.62, "νήματα\nυλικού", fontsize=7, color="#888888")
    ax.set_xscale("log", base=2)
    ax.set_xticks(ps)
    ax.set_xticklabels([str(p) for p in ps])
    ax.set_title(g, fontsize=9, color=INK)
    ax.set_xlabel("νήματα p", color=QUIET)
    if first:
        ax.set_ylabel("επιτάχυνση", color=QUIET)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def save(fig, axes, name):
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, fontsize=8, ncol=len(labels),
               loc="lower center", bbox_to_anchor=(0.5, -0.08))
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    path = os.path.join(out, name)
    fig.savefig(path, bbox_inches="tight")
    fig.savefig(path.rsplit(".", 1)[0] + ".png", dpi=200, bbox_inches="tight")
    print("saved", path)


# 1. Συνολική επιτάχυνση, ανά μοντέλο
fig, axes = panels("επιτάχυνση")
all_ps = sorted({p for d in par.values() for p in d.index.get_level_values("p")})
for k, (ax, g) in enumerate(zip(axes, graphs)):
    for key, label, color, marker in MODELS:
        if key not in par or g not in par[key].index.get_level_values("graph"):
            continue
        d = par[key].loc[g]
        ax.plot(d.index, base.loc[g, "t_total"] / d["t_total"], color=color,
                marker=marker, markersize=5, linewidth=2, label=label)
    style(ax, g, all_ps, k == 0)
save(fig, axes, "speedup_total.pdf")

# 2. Επιτάχυνση ανά φάση, ένα σχήμα ανά μοντέλο
for key, label, *_ in MODELS:
    if key not in par:
        continue
    fig, axes = panels("επιτάχυνση")
    for k, (ax, g) in enumerate(zip(axes, graphs)):
        if g not in par[key].index.get_level_values("graph"):
            continue
        d = par[key].loc[g]
        for col, plabel, color, marker in PHASES:
            ax.plot(d.index, base.loc[g, col] / d[col], color=color, marker=marker,
                    markersize=5, linewidth=2, label=plabel)
        style(ax, g, all_ps, k == 0)
    fig.suptitle(label, fontsize=9, color=INK, x=0.02, ha="left")
    save(fig, axes, f"speedup_phases_{key}.pdf")
