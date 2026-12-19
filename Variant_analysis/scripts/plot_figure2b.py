
import csv
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from pathlib import Path

# 1. Define input and output locations
base = Path("WGS/Variant_analysis")
input_file = base / "results/predicted_lengths.csv"
outdir = base / "figures"
outdir.mkdir(parents=True, exist_ok=True)

# 2. Read independently generated protein lengths
with open(input_file) as f:
    lengths = {
        row["Sample"]: int(row["Predicted_protein_aa"])
        for row in csv.DictReader(f)
    }

reference = lengths["reference"]

# 3. Define the validated mutation annotations
samples = ["reference", "yMCa", "yMCb", "yMCc"]

labels = ["Reference", "Lineage A", "Lineage B", "Lineage C"]

mutations = {
    "reference": "",
    "yMCa": "S263*",
    "yMCb": "D626Vfs*21",
    "yMCc": "Y392*"
}

# 4. Create the protein schematic
fig, ax = plt.subplots(figsize=(10, 4.8))

for y, sample in enumerate(samples):

    length = lengths[sample]
    shortening = reference - length

    # Full reference-length outline
    ax.barh(
        y, reference, height=0.34,
        color="#EEEEEE",
        edgecolor="#AAAAAA"
    )

    if sample == "yMCb":

        # Unaltered protein before the frameshift
        ax.barh(
            y, 625, height=0.34,
            color="#4477AA"
        )

        # Altered amino acid sequence
        ax.barh(
            y, length - 625, left=625,
            height=0.34, color="#DD9944"
        )

    else:

        ax.barh(
            y, length, height=0.34,
            color="#4477AA"
        )

    # Label predicted protein length
    ax.text(
        length, y - 0.28,
        f"{length} aa",
        ha="right", va="bottom", fontsize=10
    )

    if shortening > 0:

        # Label the mutation at its affected position
        ax.text(
            625 if sample == "yMCb" else length,
            y + 0.30,
            mutations[sample],
            ha="center", va="top", fontsize=10
        )
        # Label the shortening
        ax.text(
            length + shortening / 2, y,
            f"-{shortening} aa",
            ha="center", va="center", fontsize=10
        )

# 5. Format the figure
ax.set_yticks(range(len(samples)))
ax.set_yticklabels(labels)
ax.invert_yaxis()

ax.set_xlim(0, 850)
ax.set_ylim(3.65, -0.65)
ax.set_xlabel("Protein length (amino acids)")
ax.set_title("Predicted YGR067C protein truncations",
             fontweight="bold")

for spine in ["top", "right", "left"]:
    ax.spines[spine].set_visible(False)

ax.tick_params(axis="y", length=0)

# 6. Add a legend
legend = [
    Patch(facecolor="#4477AA",
          label="Retained reference sequence"),
    Patch(facecolor="#DD9944",
          label="Frameshift sequence"),
    Patch(facecolor="#EEEEEE",
          edgecolor="#AAAAAA",
          label="Truncated region")
]

ax.legend(
    handles=legend,
    loc="upper center",
    bbox_to_anchor=(0.5, -0.18),
    ncol=3, frameon=False
)

plt.tight_layout()

# 7. Save publication-quality figures
fig.savefig(outdir / "Figure2b.png",
            dpi=300, bbox_inches="tight")
fig.savefig(outdir / "Figure2b.pdf",
            bbox_inches="tight")

plt.close(fig)

print("Figure 2b successfully generated.")
