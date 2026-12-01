# Frequency response of the per-turn ladder: run `go run ./examples/bifilar_ladder -out examples/bifilar_ladder/viz` first.
import csv, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__))
def load(name):
    with open(os.path.join(here, name)) as f:
        r = list(csv.DictReader(f))
    return [float(x["f_Hz"])/1e6 for x in r], [float(x["Zin_ohm"]) for x in r], [float(x["Vtop_per_V"]) for x in r]
BLUE, ORANGE, INK, INK2 = "#257de0", "#f47230", "#191919", "#666666"
shapes = [("tube", "Tube (solenoid), 5 cm diameter"), ("cone45", "Cone, 45°"), ("flat", "Flat spiral")]
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2})
fig, ax = plt.subplots(3, 2, figsize=(11, 10), sharex="row")
for i, (tag, title) in enumerate(shapes):
    for kind, col, lab in (("bifilar", BLUE, "Tesla bifilar"), ("ordinary", ORANGE, "ordinary winding")):
        f, z, _ = load(f"{tag}_{kind}_across.csv")
        ax[i, 0].loglog(f, z, color=col, lw=2, label=lab)
        f, _, g = load(f"{tag}_{kind}.csv")
        ax[i, 1].loglog(f, g, color=col, lw=2, label=lab)
    ax[i, 0].set_title(f"{title}: |Z| across the coil terminals", loc="left", color=INK, fontsize=10)
    ax[i, 1].set_title(f"{title}: V_top per volt at base", loc="left", color=INK, fontsize=10)
    ax[i, 0].set_ylabel("|Z| (Ω)"); ax[i, 1].set_ylabel("|V_top / V_base|")
    for a in ax[i]:
        a.grid(True, which="major", color="#eeeeee", lw=0.8); a.set_xlabel("frequency (MHz)")
        for s in ("top", "right"): a.spines[s].set_visible(False)
    if tag == "tube":
        ax[i, 0].axvline(23.0, color=INK2, ls="--", lw=1)
        ax[i, 0].annotate("Medhurst (measured C_self)\n23.0 MHz", xy=(23.0, 3), xytext=(6, 0), textcoords="offset points", color=INK2, fontsize=8)
ax[0, 0].legend(frameon=False, loc="upper left")
fig.suptitle("10 + 10 turn bifilar as a per-turn ladder (1 mm Cu, 1.4 mm pitch, first turn r = 2.5 cm), kronspice AC", color=INK, fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(os.path.join(here, "frequency_response.png"), dpi=150)
