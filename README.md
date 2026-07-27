# NGS Tutorial by Ankur

A free, complete, offline-capable course website teaching Next-Generation Sequencing
analysis — from zero to reproducible pipeline. 23 pages, ~40,000 words, 30 scientific
figures, 19 interactive workflow diagrams, and 200+ annotated commands with realistic
tool output.

Covers human, microbial **and plant/crop** genomics.

**Live site:** `https://<your-username>.github.io/ngs-tutorial/`

---

## Publishing to GitHub Pages

**See [DEPLOY.md](DEPLOY.md) for full step-by-step instructions**, including a
no-command-line option, troubleshooting and custom domains.

Quick version:

1. Create a **public** repo named `ngs-tutorial` on GitHub.
2. Upload everything in this folder (or `git push` it).
3. Make sure the empty `.nojekyll` file is present in the root.
4. **Settings → Pages → Source: Deploy from a branch → `main` → `/ (root)`**.
5. Your site goes live at `https://<your-username>.github.io/ngs-tutorial/`

## Running locally

Just open `index.html` in any browser — no server, no build step, no dependencies.
Copy the folder to a USB stick and it still works.

To serve over a local network instead:

```bash
python3 -m http.server 8000
# visit http://localhost:8000
```

---

## What's inside

**Getting started**
1. Sequencing basics — chemistry, Phred scores, coverage, library prep
2. Platforms & chemistries — Illumina, ONT, PacBio, error profiles, public data
3. File formats — FASTQ, SAM/BAM/CRAM, VCF, BED, GTF, field by field
4. Linux & setup — the 30 commands, conda, project structure, HPC/SLURM

**Core workflows** (each: biology → decision logic → commands → real output → pitfalls)

5. QC & trimming — FastQC modules, fastp, Trimmomatic, Trim Galore, Cutadapt
6. Alignment
7. DNA variant calling (germline + somatic)
8. SV & CNV
9. Bulk RNA-seq
10. Single-cell RNA-seq
11. ChIP / ATAC / CUT&RUN
12. Methylation
13. Metagenomics
14. Long reads
15. De novo assembly

**Level up**

16. Plant & crop genomics — polyploidy, GBS, GWAS, genomic selection, pangenomes
17. Statistics
18. Nextflow & Snakemake
19. Practice projects

Plus: command cheat sheet, glossary (~80 terms), free resources.

---

## Features

- **18 interactive flowcharts** — click any step to expand why it exists, the decision
  involved, and the command; or use *Next step* to walk the workflow with a progress bar
- **27 scientific figures** — FastQC quality plots, volcano plots, UMAPs, coverage
  profiles, CNV segmentation, plus schematics of paired-end reads, CIGAR strings,
  bisulfite conversion, SV signatures, Trimmomatic's ILLUMINACLIP modes and the repeat
  problem. All vector SVG, so they stay sharp at any zoom and add under 1 MB total
- Clean light theme designed to read like a scientific reference; optional dark mode
- **Self-hosted webfonts** (Source Serif 4 / Inter / JetBrains Mono) — no Google CDN
  call, so the site stays private and works with no internet connection
- Every command annotated flag by flag, with realistic tool output shown
- Syntax highlighting, one-click copy on every code block
- Sidebar filter (press `/`), auto table of contents, fully responsive, print-friendly

---

## Editing the content

The HTML is generated from Python in `src/`:

```bash
cd src
python3 part1.py   # home + chapters 1-4
python3 part2.py   # chapters 5-8
python3 part3.py   # chapters 9-10
python3 part4.py   # chapters 11-15
python3 part5.py   # chapters 17-19 + reference pages
python3 part6.py   # chapter 16 (plant & crop genomics)
```

- `engine.py` — page template, navigation, and content helpers
  (`h2`, `code`, `out`, `note`, `table`, `flow`, `cards`, ...)
- `flowdetails.py` — the expandable explanation panels for every flowchart step,
  keyed by `(flowchart title, step index)`
- `part6.py` — chapter 16 (plants)
- `makefigs.py` — generates the 20 data-driven plots (matplotlib → SVG)
- `makediagrams.py` — generates the 9 hand-built schematic diagrams (raw SVG)
- `insertfigs.py` — places `figure()` calls into the chapter sources (idempotent)

To regenerate the artwork:

```bash
cd src
python3 makefigs.py && python3 makediagrams.py
```

Edit the Python and re-run, or edit the `.html` files directly if you prefer.

To change the site name, edit the `<title>` and `.brand` block in `engine.py`,
then rebuild.

---

## About the figures

The plots are **simulated from realistic distributions** to illustrate what real tool
output looks like — every figure caption says so explicitly. They are teaching
illustrations, not results from a specific experiment. The schematics (paired-end reads,
CIGAR, bisulfite, coordinates) are conceptual diagrams.

## Note

Commands are teaching examples using common defaults. Tools evolve — always check
current official documentation, and validate any pipeline against a truth set
(e.g. Genome in a Bottle) before drawing research or clinical conclusions.
