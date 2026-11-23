"""Διάγραμμα: μερίδιο κάθε φάσης στον σειριακό χρόνο, ανά γράφο.

Χρήση (από τον κύριο φάκελο του repo):
    python3 scripts/plot_serial_phases.py results/serial.csv report/figures/serial_phases.pdf
"""
import sys
import pandas as pd
import matplotlib.pyplot as plt

src = sys.argv[1] if len(sys.argv) > 1 else "results/serial.csv"
out = sys.argv[2] if len(sys.argv) > 2 else "figures/serial_phases.pdf"

df = pd.read_csv(src)
df["graph"] = df["graph"].str.replace("data/", "", regex=False)
phases = [("t_P", "P", "#2a78d6"), ("t_attr", "έλξη", "#eb6834"),
          ("t_build", "χτίσιμο", "#1baf7a"), ("t_com", "κέντρα μάζας", "#eda100"),
          ("t_walk", "walk", "#e87ba4")]
if "t_com" not in df.columns:          # παλιά αρχεία χωρίς χωριστό χρόνο κέντρων
    phases = [ph for ph in phases if ph[0] != "t_com"]
order = ["k49_norm_10NN", "com-Amazon", "coPapersDBLP"]
med = df.groupby("graph")[[p for p, _, _ in phases] + ["t_total"]].median().loc[order]

plt.rcParams.update({"font.size": 9, "font.family": "DejaVu Sans"})
fig, ax = plt.subplots(figsize=(4.2, 2.3))
ys = range(len(order))[::-1]
for y, g in zip(ys, order):
    row = med.loc[g]
    total = sum(row[p] for p, _, _ in phases)
    left = 0.0
    for p, label, color in phases:
        share = 100 * row[p] / total
        ax.barh(y, share, left=left, color=color, height=0.6,
                edgecolor="white", linewidth=1.5,
                label=label if y == ys[0] else None)
        if share >= 8:
            ax.text(left + share / 2, y, f"{share:.0f}%", ha="center", va="center",
                    fontsize=8, color="#1a1a1a")
        left += share
    ax.text(101, y, f"{row['t_total']:.2f} s", va="center", fontsize=8, color="#333333")

ax.set_yticks(list(ys))
ax.set_yticklabels(order)
ax.set_xlim(0, 112)
ax.set_xticks([0, 25, 50, 75, 100])
ax.set_xlabel("μερίδιο του σειριακού χρόνου (%)")
for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.legend(frameon=False, fontsize=7.5, ncol=5, loc="upper center", bbox_to_anchor=(0.45, -0.3))
fig.tight_layout()
fig.savefig(out, bbox_inches="tight")
fig.savefig(out.rsplit(".", 1)[0] + ".png", dpi=200, bbox_inches="tight")
print("saved", out)
