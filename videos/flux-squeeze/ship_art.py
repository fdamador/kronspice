"""The ship drawing of examples/plasma_flux/viz/flux_ship.py, rendered large and without
its labels (the video adds its own, bigger). The drawing code is run from the source file."""
import os, re
os.chdir(os.path.dirname(os.path.abspath(__file__)))
src = open("src/examples/plasma_flux/viz/flux_ship.py", encoding="utf-8").read()
src = src.split("# the tube from above, before and after")[0]
src = re.sub(r"(?m)^label\(.*$", "", src)
src, n = re.subn(r"(?s)    # fields below the deck.*?(?=    # the skirt's)", "", src); assert n == 1  # its E, B and flow arrows read as lift here
src = src.replace('fig.suptitle("A ship built round the flux squeeze", fontsize=24, weight="bold", y=0.98)', "")
ns = {"__file__": "src/examples/plasma_flux/viz/flux_ship.py", "__name__": "ship"}
exec(compile(src, "flux_ship.py", "exec"), ns)
fig, ax = ns["fig"], ns["ax"]
fig.set_size_inches(14, 9.6); ax.set_position([0, 0, 1, 1])
ax.set_aspect("auto"); ax.set_xlim(-7, 7); ax.set_ylim(-1.7, 7.9)
fig.savefig("data/ship_art.png", dpi=280, facecolor="#f4f6f8")
