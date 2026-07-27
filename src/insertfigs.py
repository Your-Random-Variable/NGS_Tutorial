"""Insert figure() calls into the chapter source files at chosen anchor points.

Idempotent: skips any insertion whose figure filename is already present.
"""
import io
import os
import re

SIM = "Simulated from realistic distributions to illustrate what real output looks like."

# (source file, anchor substring, position 'before'|'after', figure code)
INSERTS = [
    # ---------------- part1: basics ----------------
    ("part1.py",
     'b.append(kv([\n        ("Read", "One contiguous sequence',
     "before",
     'b.append(figure("paired_end.svg",\n'
     '        "Paired-end sequencing reads both ends of the same fragment. The unsequenced middle is '
     'still informative: the distance between the mates tells the aligner how far apart they should land, "\n'
     '        "which is what makes structural variants detectable.",\n'
     '        note_="Schematic."))\n    '),

    ("part1.py",
     'b.append(p("In a FASTQ file, Q is stored as a single ASCII character',
     "before",
     'b.append(figure("phred_scale.svg",\n'
     '        "The Phred scale is logarithmic: every 10 points is a tenfold drop in error probability. '
     'Q30 &mdash; one wrong base in a thousand &mdash; is the usual Illumina target.",\n'
     '        width=560))\n    '),

    ("part1.py",
     'b.append(table(["Application", "Typical depth / output", "Reasoning"]',
     "before",
     'b.append(figure("depth_sensitivity.svg",\n'
     '        "Sensitivity rises steeply with depth and then saturates. Heterozygous variants need more '
     'depth than homozygous ones, because you must observe both alleles &mdash; which is why 30&times; '
     'became the germline WGS standard.",\n'
     '        note_=SIM, width=600))\n    '),

    # ---------------- part1: platforms ----------------
    ("part1.py",
     'b.append(h2("2.2 Illumina &mdash; the workhorse"))',
     "before",
     'b.append(figure("read_lengths.svg",\n'
     '        "Read length by platform spans four orders of magnitude. Illumina delivers enormous numbers '
     'of short accurate reads; nanopore read length is set by how gently you extracted the DNA.",\n'
     '        note_=SIM, width=640))\n    '),

    # ---------------- part1: formats ----------------
    ("part1.py",
     'b.append(table(["Col", "Name", "Required", "Meaning"]',
     "before",
     'b.append(figure("coordinates.svg",\n'
     '        "The single most common silent bug in genomics. BED is 0-based and half-open; SAM, VCF and '
     'GTF are 1-based and inclusive. The same three bases are written <code>2 5</code> in BED and '
     '<code>3 5</code> in VCF.",\n'
     '        note_="Schematic."))\n    '),

    ("part1.py",
     'b.append(p("<code>8S142M</code> means the first 8 bases were clipped off',
     "before",
     'b.append(figure("cigar.svg",\n'
     '        "The CIGAR string records exactly how a read aligns. <code>S</code> (soft clip) and '
     '<code>N</code> (skipped region) carry the most biological meaning: clusters of soft clips mark '
     'structural variant breakpoints, and <code>N</code> marks an intron in RNA-seq.",\n'
     '        note_="Schematic."))\n    '),

    # ---------------- part2: QC ----------------
    ("part2.py",
     'b.append(h2("5.3 Interpreting every FastQC module"))',
     "before",
     'b.append(figure("qc_perbase_quality.svg",\n'
     '        "The FastQC per-base quality plot you will look at most often. Quality declines toward the '
     '3&prime; end because clusters lose synchrony (phasing and pre-phasing) as cycles accumulate. '
     'A gentle decline like this is normal; a sudden mid-read collapse is an instrument problem.",\n'
     '        note_=SIM, width=680))\n    '),

    ("part2.py",
     'b.append(h2("5.4 Trimming with fastp (recommended default)"))',
     "before",
     'b.append(figure("insert_size.svg",\n'
     '        "Insert size distribution separates a good library from a failed one. A clean unimodal peak '
     'well above the read length is what you want; a sharp spike near 120&ndash;150 bp is adapter dimer, '
     'and inserts shorter than the read length cause adapter read-through.",\n'
     '        note_=SIM, width=580))\n    '),

    # ---------------- part2: alignment ----------------
    ("part2.py",
     'b.append(h3("Metrics that matter, and their targets"))',
     "before",
     'b.append(figure("coverage_profile.svg",\n'
     '        "Read depth along a chromosome. The mean is far less informative than the uniformity: '
     'deletions drop coverage, duplications raise it, and repetitive regions produce sharp dropouts '
     'where reads cannot be placed uniquely.",\n'
     '        note_=SIM, width=680))\n    '),

    # ---------------- part2: variants ----------------
    ("part2.py",
     'b.append(h2("7.2 Germline calling: GATK best practices"))',
     "before",
     'b.append(figure("umi_duplicates.svg",\n'
     '        "Without UMIs, reads sharing a start position are indistinguishable from PCR duplicates and '
     'get discarded. A UMI tags each original molecule before amplification, so genuine independent '
     'molecules are retained &mdash; essential for low-frequency somatic and ctDNA variant detection.",\n'
     '        note_="Schematic."))\n    '),

    # ---------------- part2: SV/CNV ----------------
    ("part2.py",
     'b.append(h2("8.2 The four evidence types"))',
     "before",
     'b.append(figure("sv_signatures.svg",\n'
     '        "Short-read structural variant callers work from anomalies in how read pairs map. A deletion '
     'stretches the apparent insert size, a duplication reverses mate order, and an inversion puts both '
     'mates on the same strand.",\n'
     '        note_="Schematic."))\n    '),

    ("part2.py",
     'b.append(p("log2 ratio 0 = normal diploid;',
     "before",
     'b.append(figure("cnv_log2.svg",\n'
     '        "A tumour copy-number profile. Each dot is a genomic bin and the black lines are segmented '
     'copy-number calls. Focal high-level amplification (EGFR) and homozygous deletion (CDKN2A) are the '
     'classic driver events in glioblastoma.",\n'
     '        note_=SIM, width=700))\n    '),

    # ---------------- part3: RNA-seq ----------------
    ("part3.py",
     'b.append(h3("Quality checks &mdash; do these before you trust any gene"))',
     "before",
     'b.append(figure("volcano.svg",\n'
     '        "The volcano plot summarises a differential expression result: effect size on the x axis, '
     'statistical confidence on the y. Report both thresholds &mdash; with enough replicates a 5% change '
     'can be significant yet biologically meaningless.",\n'
     '        note_=SIM, width=560))\n    '),

    ("part3.py",
     'b.append(note(\n        "<p><b>How to read the PCA.</b>',
     "before",
     'b.append(figure("pca_batch.svg",\n'
     '        "PCA is the first plot to inspect. On the left, condition separates on PC1 &mdash; a clean '
     'design. On the right, batch and condition are perfectly confounded, so no statistical method can '
     'separate the treatment effect from the batch effect.",\n'
     '        note_=SIM, width=700))\n    '),

    # ---------------- part3: single cell ----------------
    ("part3.py",
     'b.append(kv([\n        ("Cell barcode", "Identifies the droplet.',
     "before",
     'b.append(figure("tenx_barcoding.svg",\n'
     '        "In droplet single-cell protocols, read 1 carries a cell barcode and a UMI while read 2 '
     'carries the transcript. The barcode says which cell, the UMI says which original molecule &mdash; '
     'so counts are molecules rather than reads.",\n'
     '        note_="Schematic."))\n    '),

    ("part3.py",
     'b.append(code(\'\'\'\n# ---- 3. Filter (ALWAYS look at the distributions first',
     "before",
     'b.append(figure("sc_qc_violin.svg",\n'
     '        "Single-cell QC distributions. Set thresholds from your own data, not from a tutorial: '
     'mitochondrial cutoffs that suit PBMCs (5&ndash;15%) would discard most cardiomyocytes or '
     'hepatocytes, which are legitimately mitochondria-rich.",\n'
     '        note_=SIM, width=700))\n    '),

    ("part3.py",
     'b.append(code(\'\'\'\n# ---- 11. Annotate using canonical markers ----',
     "before",
     'b.append(figure("umap_pbmc.svg",\n'
     '        "The end product of a single-cell analysis: clusters embedded in two dimensions and '
     'annotated by marker genes. Remember that UMAP distances and cluster shapes are not quantitatively '
     'meaningful &mdash; use it to communicate, not to conclude.",\n'
     '        note_=SIM, width=560))\n    '),

    # ---------------- part4: epigenomics ----------------
    ("part4.py",
     'b.append(h2("11.2 The pipeline"))',
     "before",
     'b.append(figure("chip_input.svg",\n'
     '        "Chromatin does not fragment uniformly, so some regions accumulate reads regardless of the '
     'antibody. Comparing ChIP against a matched input control is what separates true binding sites from '
     'these hyper-ChIPable artefacts.",\n'
     '        note_="Schematic."))\n    '),

    ("part4.py",
     'b.append(table(["Metric", "Good", "Meaning"]',
     "before",
     'b.append(figure("atac_fragments.svg",\n'
     '        "The ATAC-seq fragment size histogram is an instant pass/fail check. A successful experiment '
     'shows a large nucleosome-free peak below ~100 bp followed by a decaying nucleosome ladder at '
     'roughly 200 bp intervals.",\n'
     '        note_=SIM, width=600))\n    '),

    ("part4.py",
     'b.append(h2("11.5 Peak calling with MACS3"))',
     "before",
     'b.append(figure("tss_enrichment.svg",\n'
     '        "TSS enrichment is the single most useful ATAC quality metric. Accessible chromatin '
     'concentrates sharply at transcription start sites; a flat profile means the transposition or the '
     'nuclei preparation failed.",\n'
     '        note_=SIM, width=560))\n    '),

    # ---------------- part4: methylation ----------------
    ("part4.py",
     'b.append(h2("12.2 Choosing a method"))',
     "before",
     'b.append(figure("bisulfite.svg",\n'
     '        "Bisulfite treatment converts unmethylated cytosine to uracil, which is read as thymine, '
     'while methylated cytosine is protected. Methylation therefore becomes a C/T difference that ordinary '
     'sequencing can measure.",\n'
     '        note_="Schematic."))\n    '),

    ("part4.py",
     'b.append(h2("12.5 Differential methylation with methylKit"))',
     "before",
     'b.append(figure("methylation_bimodal.svg",\n'
     '        "Genome-wide CpG methylation is strongly bimodal: most sites are either almost fully '
     'methylated or almost fully unmethylated. Intermediate values usually indicate a mixture of cell '
     'types or allele-specific methylation.",\n'
     '        note_=SIM, width=580))\n    '),

    # ---------------- part4: metagenomics ----------------
    ("part4.py",
     'b.append(h2("13.5 Diversity and statistics"))',
     "before",
     'b.append(figure("microbiome.svg",\n'
     '        "Two standard microbiome views: stacked relative abundance per sample, and an ordination of '
     'between-sample dissimilarity. PERMANOVA tests whether groups separate; R&sup2; values are typically '
     'small because individual variation dominates.",\n'
     '        note_=SIM, width=700))\n    '),

    # ---------------- part4: assembly ----------------
    ("part4.py",
     'b.append(h2("15.2 Choosing an assembler"))',
     "before",
     'b.append(figure("repeat_problem.svg",\n'
     '        "Assembly is limited by repeats, not by coverage. If a repeat is longer than your reads, the '
     'assembler cannot determine how many copies exist or how the unique flanks connect &mdash; which is '
     'exactly the problem long reads solve.",\n'
     '        note_="Schematic."))\n    '),

    ("part4.py",
     'b.append(h2("15.4 Assembly quality metrics"))',
     "before",
     'b.append(figure("assembly_nx.svg",\n'
     '        "Nx curves compare contiguity across data types. Adding long reads raises contig length by '
     'orders of magnitude &mdash; but contiguity must always be reported alongside correctness metrics '
     'such as BUSCO and Merqury QV.",\n'
     '        note_=SIM, width=560))\n    '),

    # ---------------- part5: statistics ----------------
    ("part5.py",
     'b.append(h2("16.3 Replicates, power and effect size"))',
     "before",
     'b.append(figure("dispersion_phist.svg",\n'
     '        "Two essential diagnostics. Left: DESeq2 shrinks noisy gene-wise dispersion estimates toward '
     'a fitted trend, which is what makes analysis with three replicates possible. Right: a healthy '
     'p-value histogram is uniform with a spike near zero.",\n'
     '        note_=SIM, width=700))\n    '),

    ("part5.py",
     'b.append(p("For a fixed budget, adding replicates beats adding depth',
     "before",
     'b.append(figure("power_replicates.svg",\n'
     '        "Statistical power depends far more on replicate number than on sequencing depth, and the '
     'required number rises sharply with biological variability. Human tissue studies need many more '
     'replicates than inbred model organisms.",\n'
     '        note_=SIM, width=580))\n    '),
]


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    counts = {}
    for fname, anchor, pos, code in INSERTS:
        path = os.path.join(here, fname)
        with io.open(path, encoding="utf-8") as fh:
            src = fh.read()
        figfile = re.search(r'figure\("([^"]+)"', code).group(1)
        if f'"{figfile}"' in src:
            continue                                    # already inserted
        idx = src.find(anchor)
        if idx == -1:
            print(f"  !! anchor not found in {fname}: {anchor[:60]}...")
            continue
        # find start of the line containing the anchor to keep indentation clean
        ls = src.rfind("\n", 0, idx) + 1
        src = src[:ls] + "    " + code.rstrip() + "\n" + src[ls:]
        with io.open(path, "w", encoding="utf-8") as fh:
            fh.write(src)
        counts[fname] = counts.get(fname, 0) + 1
        print(f"  + {figfile} -> {fname}")
    print("inserted:", sum(counts.values()))


if __name__ == "__main__":
    main()
