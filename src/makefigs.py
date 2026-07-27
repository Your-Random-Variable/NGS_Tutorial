"""Generate data-driven scientific figures (SVG) for NGS Tutorial by Ankur.

All figures are simulated from realistic distributions purely for teaching:
they illustrate what real output *looks like*, and each caption says so.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "assets", "fig")
os.makedirs(OUT, exist_ok=True)

NAVY, TEAL, ORANGE, PURPLE, RED = "#0b5d8f", "#0e7c6b", "#a8620b", "#5b4a9e", "#a92a2a"
GREY, LINE, TXT = "#8fa1b5", "#d9e1ea", "#16212e"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5,
    "axes.edgecolor": "#7b8b9c", "axes.linewidth": .8,
    "axes.labelcolor": TXT, "text.color": TXT,
    "xtick.color": "#5f7288", "ytick.color": "#5f7288",
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "axes.titlesize": 9.5, "axes.titleweight": "bold",
    "legend.fontsize": 7.5, "legend.frameon": False,
    "figure.facecolor": "white", "axes.facecolor": "white",
    "savefig.facecolor": "white", "svg.fonttype": "none",
})
rng = np.random.default_rng(7)


def save(fig, name):
    fig.savefig(os.path.join(OUT, name), format="svg", bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)
    print("  fig/" + name)


def style(ax, grid="y"):
    ax.spines[["top", "right"]].set_visible(False)
    if grid:
        ax.grid(axis=grid, color=LINE, lw=.7, zorder=0)
        ax.set_axisbelow(True)


# ------------------------------------------------------------------ 1. FastQC quality
def fig_fastqc_quality():
    fig, ax = plt.subplots(figsize=(6.6, 2.9))
    n = 150
    x = np.arange(1, n + 1)
    med = 36.5 - 0.0022 * x**1.55 + 1.2 * np.exp(-x / 4)
    med = np.clip(med, 20, 38)
    spread = 1.1 + 0.030 * x
    ax.axhspan(28, 42, color="#e3f3e8", zorder=0)
    ax.axhspan(20, 28, color="#fdf3e0", zorder=0)
    ax.axhspan(0, 20, color="#fbe6e6", zorder=0)
    for i in range(0, n, 3):
        q1, q3 = med[i] - spread[i] * .75, med[i] + spread[i] * .45
        lo, hi = med[i] - spread[i] * 2.1, min(41, med[i] + spread[i] * .9)
        ax.add_patch(Rectangle((x[i] - 1.1, q1), 2.2, q3 - q1, fc="#ffe08a",
                               ec="#8a7a3a", lw=.4, zorder=3))
        ax.plot([x[i], x[i]], [lo, q1], color="#8a7a3a", lw=.5, zorder=2)
        ax.plot([x[i], x[i]], [q3, hi], color="#8a7a3a", lw=.5, zorder=2)
        ax.plot([x[i] - 1.1, x[i] + 1.1], [med[i]] * 2, color=RED, lw=.9, zorder=4)
    ax.plot(x, med, color=NAVY, lw=1.3, zorder=5, label="mean quality")
    ax.set_xlim(0, n + 1); ax.set_ylim(0, 42)
    ax.set_xlabel("Position in read (bp)"); ax.set_ylabel("Phred quality score")
    ax.set_title("Per-base sequence quality — a healthy Illumina run")
    ax.text(3, 39.4, "good (Q≥28)", fontsize=7, color="#2f6b45")
    ax.text(3, 24.2, "acceptable", fontsize=7, color="#8a6420")
    ax.text(3, 9, "poor (Q<20)", fontsize=7, color="#9e3838")
    ax.legend(loc="lower left", bbox_to_anchor=(.62, .02))
    style(ax, None)
    save(fig, "qc_perbase_quality.svg")


# ------------------------------------------------------------------ 2. Phred curve
def fig_phred():
    fig, ax = plt.subplots(figsize=(4.6, 2.7))
    q = np.linspace(0, 45, 400)
    ax.semilogy(q, 10 ** (-q / 10), color=NAVY, lw=2)
    for qq, lab in [(10, "90%"), (20, "99%"), (30, "99.9%"), (40, "99.99%")]:
        p = 10 ** (-qq / 10)
        ax.plot([qq, qq], [1e-5, p], color=GREY, lw=.7, ls=":")
        ax.plot(qq, p, "o", color=ORANGE, ms=5, zorder=5)
        ax.annotate(f"Q{qq}\n{lab}", (qq, p), textcoords="offset points",
                    xytext=(7, 6), fontsize=7.5, color=TXT)
    ax.set_xlabel("Phred quality score (Q)"); ax.set_ylabel("Probability base is wrong")
    ax.set_title("Q = −10 · log₁₀(P)")
    ax.set_xlim(0, 46); ax.set_ylim(1e-5, 1.4)
    style(ax)
    save(fig, "phred_scale.svg")


# ------------------------------------------------------------------ 3. Insert size
def fig_insert():
    fig, ax = plt.subplots(figsize=(5.4, 2.6))
    x = np.arange(0, 700)
    good = np.exp(-0.5 * ((x - 320) / 78) ** 2)
    bad = 0.55 * np.exp(-0.5 * ((x - 145) / 26) ** 2) + np.exp(-0.5 * ((x - 300) / 70) ** 2)
    ax.fill_between(x, good, color=NAVY, alpha=.20)
    ax.plot(x, good, color=NAVY, lw=1.8, label="healthy library")
    ax.plot(x, bad, color=RED, lw=1.5, ls="--", label="adapter-dimer contamination")
    ax.axvline(150, color=GREY, lw=.9, ls=":")
    ax.annotate("read length (150 bp)\ninserts below this\ncause read-through",
                (150, .82), xytext=(178, .78), fontsize=7, color="#5f7288",
                arrowprops=dict(arrowstyle="->", color=GREY, lw=.8))
    ax.set_xlabel("Insert size (bp)"); ax.set_ylabel("Fragment density")
    ax.set_title("Insert size distribution"); ax.set_yticks([])
    ax.legend(loc="upper right")
    style(ax, None)
    save(fig, "insert_size.svg")


# ------------------------------------------------------------------ 4. Coverage uniformity
def fig_coverage():
    fig, ax = plt.subplots(figsize=(6.6, 2.4))
    x = np.linspace(0, 100, 1400)
    base = 30 + 2.4 * np.sin(x / 6) + rng.normal(0, 2.3, x.size)
    base[520:585] *= 0.12                       # homozygous deletion
    base[900:1010] *= 1.95                      # duplication
    base[250:262] = rng.normal(2, .7, 12)       # low-mappability dip
    base = np.clip(base, 0, None)
    ax.fill_between(x, base, color=NAVY, alpha=.30, lw=0)
    ax.plot(x, base, color=NAVY, lw=.6)
    ax.axhline(30, color=TEAL, lw=1.1, ls="--", label="mean depth 30×")
    ax.annotate("homozygous\ndeletion", (39, 3), xytext=(30, 44), fontsize=7.5, color=RED,
                arrowprops=dict(arrowstyle="->", color=RED, lw=.9))
    ax.annotate("duplication", (68, 58), xytext=(74, 66), fontsize=7.5, color=ORANGE,
                arrowprops=dict(arrowstyle="->", color=ORANGE, lw=.9))
    ax.annotate("repeat / low\nmappability", (18, 2), xytext=(6, 44), fontsize=7.5, color=PURPLE,
                arrowprops=dict(arrowstyle="->", color=PURPLE, lw=.9))
    ax.set_xlabel("Genomic position (Mb)"); ax.set_ylabel("Read depth (×)")
    ax.set_title("Read depth along a chromosome — how copy number appears in coverage")
    ax.set_ylim(0, 80); ax.legend(loc="upper left")
    style(ax)
    save(fig, "coverage_profile.svg")


# ------------------------------------------------------------------ 5. Volcano
def fig_volcano():
    fig, ax = plt.subplots(figsize=(4.9, 3.9))
    n = 14000
    lfc = rng.normal(0, .62, n)
    p = rng.uniform(0, 1, n) ** 1.4
    padj = np.clip(p * 1.6, 1e-3, 1)
    k = rng.choice(n, 620, replace=False)
    lfc[k] += rng.choice([-1, 1], 620) * rng.uniform(1.1, 5.2, 620)
    padj[k] = 10 ** (-rng.uniform(2, 42, 620))
    y = -np.log10(padj)
    up = (padj < .05) & (lfc > 1); dn = (padj < .05) & (lfc < -1)
    ns = ~(up | dn)
    ax.scatter(lfc[ns], y[ns], s=4, c="#c8d3de", lw=0, rasterized=True)
    ax.scatter(lfc[dn], y[dn], s=6, c=NAVY, lw=0, label=f"down ({dn.sum()})")
    ax.scatter(lfc[up], y[up], s=6, c=RED, lw=0, label=f"up ({up.sum()})")
    for xx, yy, nm in [(4.8, 38, "IL6"), (4.1, 32, "CXCL8"), (-3.3, 27, "MMP9"),
                       (2.8, 22, "SOD2"), (3.9, 18, "CCL2")]:
        ax.annotate(nm, (xx, yy), fontsize=7, style="italic",
                    textcoords="offset points", xytext=(4, 2))
    ax.axhline(-np.log10(.05), color=GREY, lw=.8, ls="--")
    ax.axvline(1, color=GREY, lw=.8, ls="--"); ax.axvline(-1, color=GREY, lw=.8, ls="--")
    ax.set_xlabel("log₂ fold change"); ax.set_ylabel("−log₁₀ adjusted p-value")
    ax.set_title("Volcano plot — treated vs control")
    ax.set_xlim(-6.5, 6.5); ax.legend(loc="upper left")
    style(ax, None)
    save(fig, "volcano.svg")


# ------------------------------------------------------------------ 6. PCA good vs batch
def fig_pca():
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0))
    ctrl = rng.normal([-11, 0], [2.0, 3.2], (3, 2))
    trt = rng.normal([11, 0], [2.0, 3.2], (3, 2))
    a = axes[0]
    a.scatter(*ctrl.T, s=70, c=NAVY, label="control", zorder=3)
    a.scatter(*trt.T, s=70, c=RED, marker="s", label="treated", zorder=3)
    a.set_title("Good design\ncondition separates on PC1", color="#2f6b45")
    b1 = rng.normal([-10, 8], [2, 2], (3, 2)); b2 = rng.normal([10, -8], [2, 2], (3, 2))
    bb = axes[1]
    bb.scatter(b1[:, 0], b1[:, 1], s=70, c=NAVY, zorder=3)
    bb.scatter(b2[:, 0], b2[:, 1], s=70, c=RED, marker="s", zorder=3)
    for pt in np.vstack([b1, b2]):
        bb.annotate("", pt)
    bb.scatter([], [], s=70, c="#999", label="batch 1 = all controls")
    bb.set_title("Confounded design\nbatch and condition are inseparable", color=RED)
    for ax_, ttl in zip(axes, ["", ""]):
        ax_.axhline(0, color=LINE, lw=.8); ax_.axvline(0, color=LINE, lw=.8)
        ax_.set_xlabel("PC1 (62% variance)"); ax_.set_xlim(-18, 18); ax_.set_ylim(-15, 15)
        style(ax_, None)
    axes[0].set_ylabel("PC2 (14% variance)")
    axes[0].legend(loc="lower right")
    axes[1].annotate("Jan batch", (-10, 11.6), ha="center", fontsize=7.5, color="#5f7288")
    axes[1].annotate("June batch", (10, -12.4), ha="center", fontsize=7.5, color="#5f7288")
    fig.tight_layout()
    save(fig, "pca_batch.svg")


# ------------------------------------------------------------------ 7. Dispersion + p hist
def fig_dispersion_phist():
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9))
    a = axes[0]
    mu = 10 ** rng.uniform(0, 4.6, 3000)
    trend = 0.06 + 12 / mu
    disp = trend * np.exp(rng.normal(0, .55, mu.size))
    a.scatter(mu, disp, s=3.5, c="#b9c6d3", lw=0, label="gene-wise", rasterized=True)
    a.scatter(mu, trend * np.exp(rng.normal(0, .13, mu.size)), s=3, c=NAVY, lw=0,
              label="final (shrunk)", rasterized=True)
    o = np.argsort(mu)
    a.plot(mu[o], trend[o], color=RED, lw=1.6, label="fitted trend")
    a.set_xscale("log"); a.set_yscale("log")
    a.set_xlabel("mean of normalised counts"); a.set_ylabel("dispersion")
    a.set_title("DESeq2 dispersion estimates"); a.legend(loc="upper right")
    style(a, None)
    b = axes[1]
    good = np.concatenate([rng.uniform(0, 1, 9000), rng.beta(.35, 9, 1400)])
    b.hist(good, bins=40, color=NAVY, alpha=.85, edgecolor="white", lw=.4)
    b.axhline(9000 / 40, color=RED, lw=1.2, ls="--", label="uniform null")
    b.set_xlabel("raw p-value"); b.set_ylabel("number of genes")
    b.set_title("Healthy p-value histogram"); b.legend(loc="upper right")
    style(b)
    fig.tight_layout()
    save(fig, "dispersion_phist.svg")


# ------------------------------------------------------------------ 8. UMAP
def fig_umap():
    fig, ax = plt.subplots(figsize=(5.2, 4.3))
    cents = {"Naive CD4+ T": (-7.4, 4.6), "CD4+ T": (-4.0, 1.6), "CD8+ T": (-2.6, 6.4),
             "NK": (1.9, 7.4), "B": (6.6, 2.2), "Plasma": (8.6, 6.6),
             "CD14+ Mono": (1.4, -4.6), "CD16+ Mono": (6.4, -7.0),
             "DC": (-3.4, -7.2), "Platelet": (-8.0, -3.0)}
    sizes = {"CD4+ T": 1500, "CD8+ T": 800, "Naive CD4+ T": 620, "NK": 640, "B": 900,
             "Plasma": 130, "CD14+ Mono": 1250, "CD16+ Mono": 430, "DC": 300, "Platelet": 180}
    # label offsets keep text clear of neighbouring clouds
    off = {"Naive CD4+ T": (0, 1.9), "CD4+ T": (0, -2.0), "CD8+ T": (0, 1.8),
           "NK": (0, 1.7), "B": (0, -1.9), "Plasma": (0, 1.3),
           "CD14+ Mono": (0, 1.9), "CD16+ Mono": (0, -1.6),
           "DC": (0, -1.5), "Platelet": (0, -1.4)}
    cols = [ "#7fb9dd", NAVY, "#3d8fc4", TEAL, "#3aa88f", "#8fcfc0",
            ORANGE, "#d19a4e", PURPLE, "#9a8fc9"]
    for (nm, (cx, cy)), c in zip(cents.items(), cols):
        n = sizes[nm]
        sd = .78 if n < 400 else 1.02
        pts = rng.normal([cx, cy], [sd, sd], (n, 2))
        ax.scatter(*pts.T, s=2.4, c=c, lw=0, rasterized=True)
    for (nm, (cx, cy)), c in zip(cents.items(), cols):
        dx, dy = off[nm]
        ax.annotate(nm, (cx + dx, cy + dy), fontsize=7.3, fontweight="bold", ha="center",
                    va="center", color="#12222f",
                    bbox=dict(boxstyle="round,pad=.2", fc="white", ec="#c3ceda",
                              lw=.5, alpha=.92))
    ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
    ax.set_title("Annotated PBMC clusters (7,238 cells)")
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlim(-11, 12); ax.set_ylim(-10.5, 10.5)
    for sp in ax.spines.values():
        sp.set_color("#c3ceda")
    save(fig, "umap_pbmc.svg")


# ------------------------------------------------------------------ 9. scRNA QC
def fig_sc_qc():
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6))
    genes = np.clip(rng.normal(2200, 950, 8400), 120, 9000)
    counts = np.clip(genes * rng.normal(3.6, .55, genes.size), 300, None)
    mt = np.clip(rng.gamma(2.4, 2.9, genes.size), 0, 95)
    mt[rng.choice(mt.size, 420, replace=False)] = rng.uniform(22, 92, 420)
    for ax, data, ttl, cut in zip(
            axes, [genes, counts, mt],
            ["Genes per cell", "UMI counts per cell", "Mitochondrial %"],
            [(200, 6000), None, (None, 15)]):
        parts = ax.violinplot(data, showextrema=False, widths=.85)
        for pc in parts["bodies"]:
            pc.set_facecolor(NAVY); pc.set_alpha(.42); pc.set_edgecolor(NAVY)
        j = rng.normal(1, .055, min(1400, data.size))
        ax.scatter(j, rng.choice(data, j.size), s=1.4, c="#2d4a63", alpha=.35, lw=0,
                   rasterized=True)
        if cut:
            for c in cut:
                if c is not None:
                    ax.axhline(c, color=RED, lw=1.1, ls="--")
        ax.set_title(ttl); ax.set_xticks([])
        style(ax)
    axes[2].annotate("discard >15%\n(dying cells)", (1.28, 15), fontsize=7, color=RED,
                     va="bottom", ha="center")
    axes[0].annotate("keep 200–6000", (1.3, 3000), fontsize=7, color=RED, ha="center")
    fig.tight_layout()
    save(fig, "sc_qc_violin.svg")


# ------------------------------------------------------------------ 10. ATAC fragments
def fig_atac_frag():
    fig, ax = plt.subplots(figsize=(5.6, 2.6))
    x = np.arange(0, 800)
    y = (2.4 * np.exp(-((x - 55) / 34) ** 2) + 1.05 * np.exp(-((x - 200) / 45) ** 2)
         + .42 * np.exp(-((x - 385) / 55) ** 2) + .16 * np.exp(-((x - 560) / 62) ** 2))
    y += .012 * np.exp(-x / 400)
    y *= 1 + .045 * np.sin(x / 10.5 * 2 * np.pi)
    ax.fill_between(x, y, color=TEAL, alpha=.22)
    ax.plot(x, y, color=TEAL, lw=1.5)
    for cx, lab in [(55, "nucleosome-free\n(the signal)"), (200, "mono-\nnucleosome"),
                    (385, "di-nucleosome"), (560, "tri-")]:
        ax.annotate(lab, (cx, np.interp(cx, x, y)), textcoords="offset points",
                    xytext=(0, 11), ha="center", fontsize=7, color="#33475e")
    ax.set_xlabel("Fragment length (bp)"); ax.set_ylabel("Density")
    ax.set_title("ATAC-seq fragment size distribution — the nucleosome ladder")
    ax.set_yticks([]); ax.set_ylim(0, 3.3)
    style(ax, None)
    save(fig, "atac_fragments.svg")


# ------------------------------------------------------------------ 11. TSS enrichment
def fig_tss():
    fig, ax = plt.subplots(figsize=(5.0, 2.6))
    x = np.linspace(-2000, 2000, 400)
    good = 1 + 11.5 * np.exp(-0.5 * (x / 230) ** 2) - 3.4 * np.exp(-0.5 * ((x + 190) / 90) ** 2) \
        - 2.2 * np.exp(-0.5 * ((x - 210) / 95) ** 2)
    good = np.clip(good, .6, None)
    poor = 1 + 2.1 * np.exp(-0.5 * (x / 420) ** 2)
    ax.plot(x, good, color=NAVY, lw=1.9, label="good library (TSS score 11.4)")
    ax.plot(x, poor, color=RED, lw=1.5, ls="--", label="failed library (TSS score 3.1)")
    ax.axvline(0, color=GREY, lw=.8, ls=":")
    ax.axhline(1, color=LINE, lw=.9)
    ax.set_xlabel("Distance from TSS (bp)"); ax.set_ylabel("Normalised signal")
    ax.set_title("TSS enrichment — the key ATAC quality metric")
    ax.legend(loc="upper right")
    style(ax, None)
    save(fig, "tss_enrichment.svg")


# ------------------------------------------------------------------ 12. Methylation bimodal
def fig_meth():
    fig, ax = plt.subplots(figsize=(5.4, 2.6))
    vals = np.concatenate([rng.beta(.55, 7.5, 26000), rng.beta(8.5, .8, 62000),
                           rng.uniform(0, 1, 6000)]) * 100
    ax.hist(vals, bins=50, color=NAVY, alpha=.85, edgecolor="white", lw=.4)
    ax.set_xlabel("CpG methylation (%)"); ax.set_ylabel("Number of CpG sites")
    ax.set_title("Genome-wide CpG methylation is strongly bimodal")
    ax.annotate("unmethylated\nCpG islands,\npromoters", (7, 12500), fontsize=7.4,
                color="#33475e", ha="left")
    ax.annotate("methylated\ngene bodies,\nintergenic", (74, 20000), fontsize=7.4,
                color="#33475e", ha="left")
    style(ax)
    save(fig, "methylation_bimodal.svg")


# ------------------------------------------------------------------ 13. CNV log2
def fig_cnv():
    fig, ax = plt.subplots(figsize=(7.0, 2.5))
    segs = [(0, 55, 0.0), (55, 62, -1.05), (62, 118, 0.02), (118, 124, 2.15),
            (124, 176, -0.03), (176, 184, -2.7), (184, 240, 0.01), (240, 252, 1.42),
            (252, 300, 0.0)]
    for s, e, v in segs:
        n = (e - s) * 9
        xs = np.linspace(s, e, n)
        noise = .16 if abs(v) < 2 else .26
        ax.scatter(xs, rng.normal(v, noise, n), s=2.2,
                   c=(RED if v > .4 else NAVY if v < -.4 else "#b9c6d3"), lw=0, rasterized=True)
        ax.plot([s, e], [v, v], color="#111", lw=1.5, solid_capstyle="butt", zorder=5)
    ax.axhline(0, color=TEAL, lw=1, ls="--")
    for lbl, xx, yy, c in [("EGFR amp", 121, 2.5, RED), ("CDKN2A del", 180, -3.05, NAVY),
                           ("MYC gain", 246, 1.78, RED)]:
        ax.annotate(lbl, (xx, yy), ha="center", fontsize=7.2, color=c, fontweight="bold")
    ax.set_xlabel("Genomic position (bins along chromosomes)")
    ax.set_ylabel("log₂ copy ratio")
    ax.set_title("Copy number profile of a tumour sample")
    ax.set_ylim(-3.4, 3.0); ax.set_xlim(0, 300)
    style(ax)
    save(fig, "cnv_log2.svg")


# ------------------------------------------------------------------ 14. Read length dist
def fig_readlen():
    fig, ax = plt.subplots(figsize=(5.6, 2.6))
    x = np.logspace(1.6, 6.1, 500)
    ill = np.exp(-0.5 * ((np.log10(x) - np.log10(150)) / .045) ** 2)
    hifi = np.exp(-0.5 * ((np.log10(x) - np.log10(17000)) / .12) ** 2)
    ont = np.exp(-0.5 * ((np.log10(x) - np.log10(14000)) / .52) ** 2)
    for y, c, lab in [(ill, NAVY, "Illumina (150 bp)"), (hifi, TEAL, "PacBio HiFi (~17 kb)"),
                      (ont, ORANGE, "Nanopore (N50 28 kb)")]:
        ax.fill_between(x, y, color=c, alpha=.18)
        ax.plot(x, y, color=c, lw=1.7, label=lab)
    ax.set_xscale("log")
    ax.set_xlabel("Read length (bp, log scale)"); ax.set_ylabel("Read density")
    ax.set_title("Read length by platform — four orders of magnitude")
    ax.set_yticks([]); ax.legend(loc="upper left")
    style(ax, None)
    save(fig, "read_lengths.svg")


# ------------------------------------------------------------------ 15. Assembly Nx
def fig_nx():
    fig, ax = plt.subplots(figsize=(5.2, 2.7))
    xs = np.linspace(0, 100, 300)
    curves = [("Illumina only", np.maximum(2 + 48 * np.exp(-xs / 16), .4), NAVY),
              ("+ ONT (Flye)", np.maximum(60 + 4500 * np.exp(-xs / 26), 12), ORANGE),
              ("Hybrid, polished", np.where(xs < 92, 4900, 180), TEAL)]
    for lab, y, c in curves:
        ax.plot(xs, y, color=c, lw=1.9, label=lab)
    ax.axvline(50, color=GREY, lw=.9, ls=":")
    ax.annotate("N50", (50, 6000), ha="center", fontsize=7.5, color="#5f7288")
    ax.set_yscale("log")
    ax.set_xlabel("x (% of assembly in contigs ≥ Nx)"); ax.set_ylabel("Contig length (kb)")
    ax.set_title("Nx curve — contiguity by data type")
    ax.legend(loc="lower left")
    style(ax, None)
    save(fig, "assembly_nx.svg")


# ------------------------------------------------------------------ 16. Microbiome
def fig_microbiome():
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9))
    a = axes[0]
    taxa = ["Bacteroides", "Faecalibacterium", "Prevotella", "Escherichia",
            "Bifidobacterium", "Akkermansia", "Other"]
    cols = [NAVY, TEAL, ORANGE, RED, PURPLE, "#3d8fc4", "#c8d3de"]
    data = np.array([
        [30, 24, 12, 5, 9, 6, 14], [26, 27, 15, 4, 8, 7, 13], [33, 21, 10, 6, 10, 5, 15],
        [18, 14, 6, 26, 5, 3, 28], [15, 12, 8, 31, 4, 2, 28], [20, 15, 5, 24, 6, 4, 26]])
    bottom = np.zeros(6); xs = np.arange(6)
    for i, (t, c) in enumerate(zip(taxa, cols)):
        a.bar(xs, data[:, i], .72, bottom=bottom, color=c, label=t, edgecolor="white", lw=.5)
        bottom += data[:, i]
    a.set_xticks(xs); a.set_xticklabels(["H1", "H2", "H3", "D1", "D2", "D3"])
    a.set_ylabel("Relative abundance (%)"); a.set_title("Taxonomic composition")
    a.legend(fontsize=6.2, ncol=1, loc="center left", bbox_to_anchor=(1.005, .5))
    a.set_ylim(0, 100); style(a, None)
    b = axes[1]
    h = rng.normal([-1.1, .2], [.42, .55], (14, 2))
    d = rng.normal([1.2, -.25], [.55, .62], (14, 2))
    b.scatter(*h.T, s=34, c=TEAL, label="healthy", zorder=3)
    b.scatter(*d.T, s=34, c=RED, marker="s", label="disease", zorder=3)
    for pts, c in [(h, TEAL), (d, RED)]:
        m, cov = pts.mean(0), np.cov(pts.T)
        v, w = np.linalg.eigh(cov)
        ang = np.degrees(np.arctan2(*w[:, 1][::-1]))
        from matplotlib.patches import Ellipse
        b.add_patch(Ellipse(m, 2 * 2.1 * np.sqrt(v[1]), 2 * 2.1 * np.sqrt(v[0]),
                            angle=ang, fc=c, alpha=.10, ec=c, lw=.9))
    b.set_xlabel("PCoA 1 (24.1%)"); b.set_ylabel("PCoA 2 (11.8%)")
    b.set_title("Bray–Curtis β-diversity\nPERMANOVA R²=0.082, p=0.001")
    b.legend(loc="upper left"); style(b, None)
    fig.tight_layout()
    save(fig, "microbiome.svg")


# ------------------------------------------------------------------ 17. Power
def fig_power():
    fig, ax = plt.subplots(figsize=(5.0, 2.7))
    n = np.arange(2, 21)
    for cv, c, lab in [(.15, TEAL, "CV 0.15 (inbred mice)"),
                       (.40, NAVY, "CV 0.40 (cell lines)"),
                       (.65, ORANGE, "CV 0.65 (human tissue)")]:
        power = 1 - np.exp(-(n - 1) / (5.2 * cv * 4.4))
        ax.plot(n, np.clip(power, 0, .99), "o-", color=c, ms=3.6, lw=1.6, label=lab)
    ax.axhline(.8, color=RED, lw=1.1, ls="--")
    ax.annotate("80% power", (19.4, .82), ha="right", fontsize=7.2, color=RED)
    ax.set_xlabel("Biological replicates per group"); ax.set_ylabel("Power to detect 2-fold change")
    ax.set_title("Replicates matter more than sequencing depth")
    ax.set_xticks(range(2, 21, 2)); ax.set_ylim(0, 1.02)
    ax.legend(loc="lower right")
    style(ax)
    save(fig, "power_replicates.svg")


# ------------------------------------------------------------------ 18. Depth saturation
def fig_depth():
    fig, ax = plt.subplots(figsize=(5.2, 2.7))
    d = np.linspace(0, 60, 300)
    het = 1 - np.exp(-d / 9.5) - .25 * np.exp(-d / 3.2)
    hom = 1 - np.exp(-d / 5.2)
    ax.plot(d, np.clip(hom, 0, 1), color=TEAL, lw=1.9, label="homozygous variants")
    ax.plot(d, np.clip(het, 0, 1), color=NAVY, lw=1.9, label="heterozygous variants")
    ax.axvline(30, color=RED, lw=1.1, ls="--")
    ax.annotate("30× — the WGS\nstandard", (30.8, .28), fontsize=7.3, color=RED)
    ax.fill_between([0, 15], 0, 1, color="#fbe6e6", zorder=0)
    ax.annotate("unreliable", (7.5, .93), ha="center", fontsize=7.2, color="#9e3838")
    ax.set_xlabel("Mean sequencing depth (×)"); ax.set_ylabel("Variant detection sensitivity")
    ax.set_title("Why 30× is the germline WGS standard")
    ax.set_xlim(0, 60); ax.set_ylim(0, 1.02); ax.legend(loc="lower right")
    style(ax)
    save(fig, "depth_sensitivity.svg")


# ------------------------------------------------------------------ 19. Ploidy allele fractions
def fig_ploidy():
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.5), sharey=True)
    setups = [("Diploid (2n)", [0.5], ["1 of 2"], NAVY),
              ("Tetraploid (4n)", [0.25, 0.5, 0.75], ["1 of 4", "2 of 4", "3 of 4"], TEAL),
              ("Hexaploid (6n)", [1/6, 2/6, 0.5, 4/6, 5/6],
               ["1/6", "2/6", "3/6", "4/6", "5/6"], ORANGE)]
    for ax, (title, fracs, labs, col) in zip(axes, setups):
        depth = 80
        allv = []
        for f in fracs:
            allv.append(rng.binomial(depth, f, 900) / depth)
        allv = np.concatenate(allv)
        ax.hist(allv, bins=np.linspace(0, 1, 46), color=col, alpha=.85,
                edgecolor="white", lw=.4)
        for f, l in zip(fracs, labs):
            ax.axvline(f, color=RED, lw=.9, ls="--")
            ax.annotate(l, (f, ax.get_ylim()[1] * .96), fontsize=6.6, color=RED,
                        ha="center", va="top", rotation=90)
        ax.set_title(title); ax.set_xlabel("Alt allele fraction")
        ax.set_xlim(0, 1)
        style(ax)
    axes[0].set_ylabel("Number of sites")
    fig.suptitle("Expected allele fractions depend on ploidy — a diploid caller cannot express the others",
                 fontsize=9, fontweight="bold", y=1.06)
    fig.tight_layout()
    save(fig, "ploidy_allele_fraction.svg")


# ------------------------------------------------------------------ 20. Genome size / repeat
def fig_genome_sizes():
    fig, ax = plt.subplots(figsize=(6.4, 3.1))
    sp = [("Arabidopsis", 0.135, 24), ("Rice", 0.39, 35), ("Human", 3.1, 50),
          ("Tomato", 0.9, 63), ("Soybean", 1.1, 59), ("Maize", 2.3, 85),
          ("Barley", 5.1, 84), ("Bread wheat", 16.0, 85)]
    names = [s[0] for s in sp]
    sizes = np.array([s[1] for s in sp])
    reps = np.array([s[2] for s in sp])
    y = np.arange(len(sp))
    cols = [NAVY if n == "Human" else TEAL for n in names]
    ax.barh(y, sizes, color=cols, height=.62, zorder=3)
    for i, (n, s, r) in enumerate(sp):
        ax.text(s * 1.06, i, f"{s} Gb · {r}% repeat", va="center", fontsize=7.4,
                color="#33475e")
    ax.set_yticks(y); ax.set_yticklabels(names, fontsize=8)
    ax.set_xscale("log"); ax.set_xlim(0.08, 90)
    ax.set_xlabel("Genome size (Gb, log scale)")
    ax.set_title("Plant genomes span two orders of magnitude and are repeat-dominated")
    ax.invert_yaxis()
    ax.grid(axis="x", color=LINE, lw=.7); ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, "plant_genome_sizes.svg")


if __name__ == "__main__":
    print("Generating figures ->", OUT)
    for f in [fig_fastqc_quality, fig_phred, fig_insert, fig_coverage, fig_volcano,
              fig_pca, fig_dispersion_phist, fig_umap, fig_sc_qc, fig_atac_frag,
              fig_tss, fig_meth, fig_cnv, fig_readlen, fig_nx, fig_microbiome,
              fig_power, fig_depth, fig_ploidy, fig_genome_sizes]:
        f()
    print("done")
