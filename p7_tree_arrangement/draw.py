#!/usr/bin/env python3
"""Drawing helpers for P7: phylograms before / after rotation plus distance heat maps."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def draw_phylogram(root, ax, title, label_size=6):
    """Rectangular tree, leaves top to bottom in tree order, x = mutations from the root."""
    leaves = root.leaves()
    ypos = {leaf: i for i, leaf in enumerate(leaves)}
    xpos = {}
    for n in root.preorder():
        xpos[n] = 0.0 if n is root else xpos[n.parent] + n.length
    for n in root.postorder():
        if not n.is_leaf():
            ypos[n] = sum(ypos[c] for c in n.children) / len(n.children)
    for n in root.preorder():
        if n is not root:
            ax.plot([xpos[n.parent], xpos[n]], [ypos[n], ypos[n]], color="black", lw=0.8)
        if not n.is_leaf():
            ys = [ypos[c] for c in n.children]
            ax.plot([xpos[n], xpos[n]], [min(ys), max(ys)], color="black", lw=0.8)
    for leaf in leaves:
        ax.text(xpos[leaf] + 1, ypos[leaf], leaf.name, va="center", fontsize=label_size)
    ax.set_ylim(len(leaves), -1)
    ax.set_xlabel("mutations from the root")
    ax.set_yticks([])
    ax.set_title(title, fontsize=10)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)


def draw_before_after(before, after, names, D, s_before, s_after, path):
    """Save a figure: both trees as phylograms (top) and the distance matrix in leaf order (bottom)."""
    index = {nm: i for i, nm in enumerate(names)}
    fig, axes = plt.subplots(2, 2, figsize=(11, 13), gridspec_kw=dict(height_ratios=[1.6, 1]))
    draw_phylogram(before, axes[0][0], "Before: adjacent-leaf distance sum = %.0f" % s_before)
    draw_phylogram(after, axes[0][1], "After rotation (GA): sum = %.0f" % s_after)
    vmax = D.max()
    for ax, tr, label in ((axes[1][0], before, "before"), (axes[1][1], after, "after")):
        order = [index[l.name] for l in tr.leaves()]
        im = ax.imshow(D[np.ix_(order, order)], cmap="viridis_r", vmin=0, vmax=vmax)
        ax.set_title("BLOSUM62 distances in leaf order (%s)" % label, fontsize=10)
        ax.set_xticks([]); ax.set_yticks([])
    fig.colorbar(im, ax=axes[1], shrink=0.7, label="distance")
    fig.savefig(path, dpi=130, bbox_inches="tight")
    plt.close(fig)
