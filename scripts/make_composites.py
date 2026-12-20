"""
Builds the side-by-side comparison figures used in the README from the raw
Fluent screenshots in images/results/ and images/mesh/.

Output: images/composites/{velocity,pressure,temperature}_comparison.png
        images/composites/mesh_overview.png
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg

ROOT = Path(__file__).resolve().parents[1]
IMG = ROOT / "images"
OUT = IMG / "composites"
OUT.mkdir(parents=True, exist_ok=True)

MACHS = [("m03", "M = 0.3 (subsonic)"), ("m08", "M = 0.8 (transonic)"),
         ("m10", "M = 1.0 (sonic)"), ("m20", "M = 2.0 (supersonic)")]
ROWS = [("symmetric", "sym", "Symmetric"), ("double_wedge", "wedge", "Double-wedge")]

for field in ["velocity", "pressure", "temperature"]:
    fig, axes = plt.subplots(2, 4, figsize=(18, 5.6), dpi=170)
    for r, (folder, prefix, label) in enumerate(ROWS):
        for c, (mtag, mlabel) in enumerate(MACHS):
            ax = axes[r, c]
            ax.imshow(mpimg.imread(IMG / "results" / folder / f"{prefix}_{mtag}_{field}.png"))
            ax.set_xticks([]); ax.set_yticks([])
            for s in ax.spines.values():
                s.set_color("#999999")
            if r == 0:
                ax.set_title(mlabel, fontsize=13, fontweight="bold")
            if c == 0:
                ax.set_ylabel(label, fontsize=13, fontweight="bold")
    fig.suptitle(f"{field.capitalize()} contours (blue = low, red = high; each panel has its own scale)",
                 fontsize=14, y=0.995)
    fig.tight_layout()
    fig.savefig(OUT / f"{field}_comparison.png")
    plt.close(fig)

# mesh overview
tiles = [("mesh/mesh_sym.png", "Symmetric: structured C-mesh near the airfoil"),
         ("mesh/mesh_sym_domain.png", "Symmetric: full domain"),
         ("mesh/mesh_wedge.png", "Double-wedge: unstructured triangles"),
         ("mesh/mesh_wedge_domain.png", "Double-wedge: full domain"),
         ("mesh/mesh_wedge_inflation.png", "Double-wedge: inflation layers at the wall")]
fig, axes = plt.subplots(2, 3, figsize=(16, 7.5), dpi=150)
for ax in axes.ravel():
    ax.axis("off")
for ax, (p, t) in zip(axes.ravel(), tiles):
    ax.imshow(mpimg.imread(IMG / p)); ax.set_title(t, fontsize=12)
fig.tight_layout()
fig.savefig(OUT / "mesh_overview.png")
plt.close(fig)
print("done")
