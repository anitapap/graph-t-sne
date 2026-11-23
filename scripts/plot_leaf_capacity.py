"""Διάγραμμα: χρόνος άπωσης (χτίσιμο + walk) ως προς το μέγεθος φύλλου m.

Χρήση (από τον κύριο φάκελο του repo):
    python3 scripts/plot_leaf_capacity.py results/leaf_capacity.csv figures/leaf_capacity.pdf

Για κάθε γράφο και m παίρνει τη διάμεσο των επαναλήψεων και τη διαιρεί με τον
χρόνο για m = 1, ώστε οι τρεις γράφοι να φαίνονται στον ίδιο άξονα.
"""
import sys
import pandas as pd
import matplotlib.pyplot as plt

src = sys.argv[1] if len(sys.argv) > 1 else "results/leaf_capacity.csv"
out = sys.argv[2] if len(sys.argv) > 2 else "figures/leaf_capacity.pdf"

df = pd.read_csv(src)
df["graph"] = df["graph"].str.replace("data/", "", regex=False)
df["t_rep"] = df["t_build"] + df["t_walk"] + (df["t_com"] if "t_com" in df.columns else 0)
med = df.groupby(["graph", "m"])["t_rep"].median().reset_index()

series = [  # (γράφος, χρώμα, σύμβολο)
    ("k49_norm_10NN", "#2a78d6", "o"),
    ("com-Amazon",    "#eb6834", "s"),
    ("coPapersDBLP",  "#1baf7a", "^"),
]

plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans"})
fig, ax = plt.subplots(figsize=(4.2, 2.6))

for name, color, marker in series:
    g = med[med["graph"] == name].sort_values("m")
    rel = g["t_rep"] / g[g["m"] == 1]["t_rep"].iloc[0]
    ax.plot(g["m"], rel, color=color, marker=marker, markersize=5,
            linewidth=2, label=name)
    ax.annotate(name, (g["m"].iloc[-1], rel.iloc[-1]), xytext=(4, 0),
                textcoords="offset points", va="center", fontsize=8, color="#333333")

ax.axvline(16, color="#999999", linewidth=1, linestyle=":")
ax.text(16, 1.10, " m = 16", color="#555555", fontsize=8, va="bottom")
ax.set_xscale("log", base=2)
ax.set_xticks([1, 2, 4, 8, 16, 32, 64, 128])
ax.set_xticklabels(["1", "2", "4", "8", "16", "32", "64", "128"])
ax.set_xlim(0.8, 400)
ax.set_xlabel("μέγεθος φύλλου m (σημεία)")
ax.set_ylabel("χρόνος / χρόνος για m=1")
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.grid(axis="y", color="#e6e6e6", linewidth=0.8)
ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=8, loc="upper center", ncol=3,
          bbox_to_anchor=(0.5, -0.28))
fig.tight_layout()
fig.savefig(out, bbox_inches="tight")
fig.savefig(out.rsplit(".", 1)[0] + ".png", dpi=200, bbox_inches="tight")
print("saved", out)
