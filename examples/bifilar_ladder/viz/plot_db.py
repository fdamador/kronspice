# Bode magnitude (dB) of the per-turn ladder: top-terminal voltage per volt at the base, top open.
import csv, os, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__))
def load(name):
    with open(os.path.join(here, name)) as f:
        r = list(csv.DictReader(f))
    return [float(x["f_Hz"])/1e6 for x in r], [20*math.log10(float(x["Vtop_per_V"])) for x in r]
BLUE, ORANGE, INK, INK2 = "#257de0", "#f47230", "#191919", "#666666"
shapes = [("tube", "Tube (solenoid)"), ("cone45", "Cone, 45°"), ("flat", "Flat spiral")]
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#bbbbbb", "xtick.color": INK2, "ytick.color": INK2})
fig, ax = plt.subplots(3, 1, figsize=(10, 10), sharex=True)
for i, (tag, title) in enumerate(shapes):
    for kind, col, lab in (("bifilar", BLUE, "Tesla bifilar"), ("ordinary", ORANGE, "ordinary winding")):
        f, db = load(f"{tag}_{kind}.csv")
        ax[i].semilogx(f, db, color=col, lw=2, label=lab)
        k = max(range(len(db)), key=lambda j: db[j] if f[j] < 60 else -1e9)
        ax[i].annotate(f"{db[k]:+.1f} dB @ {f[k]:.2f} MHz", xy=(f[k], db[k]), xytext=(6, -4), textcoords="offset points", color=INK, fontsize=8)
    ax[i].axhline(0, color="#cccccc", lw=0.8)
    ax[i].set_title(title, loc="left", color=INK, fontsize=10)
    ax[i].set_ylabel("gain (dB)")
    ax[i].set_ylim(-50, 50)
    ax[i].grid(True, which="both", color="#eeeeee", lw=0.6)
    for s in ("top", "right"): ax[i].spines[s].set_visible(False)
ax[0].legend(frameon=False, loc="lower left")
ax[2].set_xlabel("frequency (MHz)")
fig.suptitle("Bode magnitude: 20·log₁₀|V_top / V_base|, base driven, top open\n10 + 10 turn per-turn ladder (1 mm Cu, 1.4 mm pitch, first turn r = 2.5 cm), kronspice AC", color=INK, fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(os.path.join(here, "gain_db.png"), dpi=150)
