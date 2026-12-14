import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.cm as cm

img = mpimg.imread("/home/rocio.maidana/Documents/pMHCfold/version6/analysis/contatos/mr1_4pja_groove_render.png")

fig = plt.figure(figsize=(8, 9.2), dpi=250)
fig.patch.set_facecolor("white")

ax_title = fig.add_axes([0.03, 0.93, 0.94, 0.06])
ax_title.axis("off")
ax_title.text(0.5, 0.5, "TCR contact frequency on the MR1 groove\n(representative structure)",
              ha="center", va="center", fontsize=14, fontweight="bold")

ax_label = fig.add_axes([0, 0.87, 1, 0.05])
ax_label.axis("off")
ax_label.text(0.5, 0.5, "MR1  ·  4PJA", ha="center", va="center", fontsize=13)

ax_img = fig.add_axes([0.12, 0.28, 0.76, 0.60])
ax_img.imshow(img)
ax_img.axis("off")

ax_n = fig.add_axes([0, 0.235, 1, 0.045])
ax_n.axis("off")
ax_n.text(0.5, 0.5, "n=70 structures, αβ (conventional + MAIT/semi-invariant)",
          ha="center", va="center", fontsize=11, color="#333333")

ax_note = fig.add_axes([0.08, 0.09, 0.84, 0.13])
ax_note.axis("off")
note = ("70 MR1+TCR structures in the dataset (single-gene class, no HLA-style\n"
        "gene split). Contact = any-atom distance ≤ 4 Å between MR1 and TCR chains,\n"
        "per structure. MR1 chain aligned to the project's fixed orientation anchor\n"
        "(3H7B, top-of-groove view), same as the HLA/CD1 panels in this folder.")
ax_note.text(0.5, 1.0, note, ha="center", va="top", fontsize=9.5, color="#333333")

ax_cbar = fig.add_axes([0.28, 0.075, 0.44, 0.016])
cmap = matplotlib.colormaps["YlOrRd"]
cb = matplotlib.colorbar.ColorbarBase(ax_cbar, cmap=cmap, orientation="horizontal")
cb.set_ticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
cb.ax.tick_params(labelsize=8, pad=2)

ax_cbar_label = fig.add_axes([0, 0.015, 1, 0.03])
ax_cbar_label.axis("off")
ax_cbar_label.text(0.5, 1.0, "fraction of structures with TCR contact at that residue",
                    ha="center", va="top", fontsize=9)

out = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/contatos/mr1_tcr_contact_frequency_combined.png"
fig.savefig(out, facecolor="white")
print("saved", out)
