"""Chapters 16-18 + reference pages."""
from engine import *


def stats():
    b = [h1("17. Statistics for NGS",
            "The handful of statistical ideas that decide whether your results are real.")]

    b.append(h2("18.1 Why count data needs special models"))
    b.append(p("NGS produces <b>counts</b>: reads per gene, per peak, per taxon. Counts are non-negative integers with "
               "variance that grows with the mean, so a t-test on raw counts is inappropriate. The standard model is the "
               "<b>negative binomial</b> distribution, which is a Poisson with an extra <i>dispersion</i> parameter capturing "
               "biological variability between replicates."))
    b.append(kv([
        ("Poisson", "Variance = mean. Describes technical/sampling noise only. Adequate for technical replicates."),
        ("Negative binomial", "Variance = mean + dispersion &times; mean&sup2;. Adds biological variability. Used by DESeq2 and edgeR."),
        ("Dispersion", "How much replicates of the same condition disagree. With few replicates it must be shrunk toward a fitted trend &mdash; that borrowing of information across genes is the core innovation of DESeq2/edgeR."),
        ("Beta-binomial", "For proportions like methylation (C out of C+T reads). Used by DSS, methylKit."),
        ("Zero-inflation", "Extra zeros beyond the model. Once thought essential for scRNA-seq; current consensus is that UMI counts are adequately modelled without it."),
    ]))

    b.append(h2("18.2 Multiple testing"))
    b.append(p("Test 20,000 genes at p &lt; 0.05 and you expect ~1000 false positives even if nothing is different. "
               "You must correct."))
    b.append(table(["Method", "Controls", "Behaviour", "Use when"], [
        ["Bonferroni", "Family-wise error rate (any false positive)", "Very strict; p &times; n", "GWAS, few critical tests"],
        ["Benjamini&ndash;Hochberg (FDR)", "Expected proportion of false discoveries", "The standard in genomics", "DE genes, peaks, DMRs"],
        ["Storey q-value", "FDR, estimating the null proportion", "More powerful than BH", "Large-scale screens"],
        ["Independent filtering", "Boosts power by removing genes with no chance", "DESeq2 does this automatically", "Always (built in)"],
    ]))
    b.append(p("An FDR of 0.05 on a list of 500 genes means you expect about 25 of them to be false positives. "
               "That is a property of the list, not of any single gene."))
    b.append(code('''
# In R
padj <- p.adjust(pvals, method = "BH")

# In Python
from statsmodels.stats.multitest import multipletests
rej, padj, _, _ = multipletests(pvals, alpha=0.05, method="fdr_bh")
''', "r"))
    b.append(note("<p><b>The p-value histogram is a free diagnostic.</b> Plot your raw p-values. A healthy result is "
                  "uniform between 0 and 1 with a spike near zero. A hill in the middle or a spike at 1 means your model is "
                  "misspecified (wrong covariates, batch not accounted for, or a bad filtering step) &mdash; fix that before "
                  "interpreting anything.</p>", "tip"))

    b.append(figure("dispersion_phist.svg",
        "Two essential diagnostics. Left: DESeq2 shrinks noisy gene-wise dispersion estimates toward a fitted trend, which is what makes analysis with three replicates possible. Right: a healthy p-value histogram is uniform with a spike near zero.",
        note_=SIM, width=700))
    b.append(h2("18.3 Replicates, power and effect size"))
    b.append(table(["Replicates per group", "What you can detect", "Comment"], [
        ["1", "Nothing statistically", "Descriptive only; dispersion cannot be estimated"],
        ["2", "Very large changes, unreliably", "Minimum publishable, but underpowered"],
        ["3", "~2-fold changes in well-expressed genes", "The common standard"],
        ["5&ndash;6", "~1.5-fold changes", "Comfortable; recommended for anything subtle"],
        ["10+", "Small effects, and enables covariate modelling", "Human cohorts, clinical work"],
    ]))
    b.append(figure("power_replicates.svg",
        "Statistical power depends far more on replicate number than on sequencing depth, and the required number rises sharply with biological variability. Human tissue studies need many more replicates than inbred model organisms.",
        note_=SIM, width=580))
    b.append(p("For a fixed budget, adding replicates beats adding depth once you are past ~10&ndash;20 M reads per RNA-seq "
               "sample. Depth reduces technical (Poisson) noise, which is already small; replicates reduce biological noise, "
               "which dominates."))
    b.append(code('''
# Power analysis for RNA-seq before you sequence
library(RNASeqPower)
rnapower(depth = 20, cv = 0.4, effect = 2, alpha = 0.05, power = 0.8)
# depth  = average per-gene coverage
# cv     = biological coefficient of variation
#          (~0.1 inbred model organisms, 0.4 human cell lines, 0.6+ human tissue)
# effect = fold change you want to detect
''', "r"))
    b.append(out('''
[1] 5.412   # samples per group needed
'''))

    b.append(h2("18.4 Batch effects and confounding"))
    b.append(note("<p><b>Confounding cannot be fixed by statistics.</b> If all your controls were sequenced in January and "
                  "all your treated samples in June, the batch effect and the treatment effect are mathematically "
                  "indistinguishable. No software can separate them. The fix happens at the design stage: randomise and "
                  "balance.</p>", "warn"))
    b.append(ul([
        "<b>Prevent:</b> randomise samples across batches, lanes, days and operators; balance every known covariate.",
        "<b>Record:</b> extraction date, kit lot, operator, lane, RIN, storage time &mdash; you cannot model what you did not write down.",
        "<b>Detect:</b> PCA/MDS coloured by batch; hierarchical clustering; correlation of PCs with metadata.",
        "<b>Model:</b> include batch as a covariate (<code>design = ~ batch + condition</code>). This is far better than removing it.",
        "<b>Estimate hidden batches:</b> <code>sva</code>, <code>RUVSeq</code>, or PEER when you suspect unrecorded variation.",
        "<b>Correct only for visualisation:</b> <code>limma::removeBatchEffect</code>, <code>ComBat</code>. Never feed batch-corrected values into a model that also includes batch.",
    ]))
    b.append(code('''
# Detect: how much does each PC correlate with each metadata variable?
vsd <- vst(dds)
pcs <- prcomp(t(assay(vsd)))$x[, 1:5]
for (v in c("condition","batch","RIN","lane")) {
  cat(v, ":", apply(pcs, 2, function(p) summary(lm(p ~ colData(dds)[[v]]))$r.squared), "\\n")
}

# Model it
design(dds) <- ~ batch + condition
dds <- DESeq(dds)

# Estimate unknown confounders
library(sva)
mod  <- model.matrix(~ condition, colData(dds))
mod0 <- model.matrix(~ 1, colData(dds))
svseq <- svaseq(counts(dds, normalized = TRUE), mod, mod0, n.sv = 2)
colData(dds)$SV1 <- svseq$sv[,1]; colData(dds)$SV2 <- svseq$sv[,2]
design(dds) <- ~ SV1 + SV2 + condition
''', "r"))
    b.append(out('''
condition : 0.412 0.088 0.021 0.012 0.008
batch     : 0.781 0.104 0.044 0.019 0.011      <-- batch dominates PC1!
RIN       : 0.114 0.302 0.088 0.024 0.014
lane      : 0.041 0.022 0.019 0.008 0.004
'''))

    b.append(h2("18.5 Normalisation, briefly"))
    b.append(p("Normalisation removes technical differences so biological ones become visible. The key subtlety is "
               "<b>composition bias</b>: if one gene takes 30% of the reads in a sample, every other gene appears "
               "depressed. Simple total-count scaling does not fix this; median-of-ratios (DESeq2) and TMM (edgeR) do, "
               "by assuming most features are unchanged."))
    b.append(note("<p>That assumption breaks under global shifts (a drug that halves all transcription, a global chromatin "
                  "change). In those cases use <b>spike-in controls</b> (ERCC for RNA, Drosophila chromatin for ChIP) &mdash; "
                  "they are the only way to detect a global change.</p>", "warn"))

    b.append(h2("18.6 Statistical mistakes that recur in NGS papers"))
    b.append(ol([
        "Using raw p-values instead of FDR-adjusted values.",
        "Treating cells in scRNA-seq as independent replicates (pseudoreplication) &mdash; use pseudobulk.",
        "Selecting genes on the same data used to test them (double dipping / circular analysis).",
        "Comparing 'significant in A but not in B' instead of directly testing the interaction.",
        "Reporting fold changes of genes with near-zero counts (huge ratios, no evidence) &mdash; use shrunken LFCs.",
        "Using the whole genome as the enrichment background instead of expressed/testable genes.",
        "Ignoring an obvious batch structure visible in the PCA.",
        "Removing an 'outlier' sample without a documented technical reason.",
        "Claiming a difference from non-overlapping error bars.",
        "Concluding causation from a co-expression or correlation network.",
    ]))
    b.append(note("<p><b>Double dipping</b> is the subtlest one. In scRNA-seq you cluster cells based on gene expression, "
                  "then test whether those genes differ between clusters &mdash; they must, by construction. The resulting "
                  "p-values are meaningless as evidence that the clusters are real. Use marker genes descriptively, or "
                  "methods designed for post-clustering inference.</p>", "key"))

    b.append(h2("18.7 Reproducibility checklist"))
    b.append(ul([
        "Every tool with its exact version recorded (<code>conda env export</code>, or containers).",
        "Every parameter in a script, not typed into a terminal.",
        "Reference genome and annotation with source URL and release number.",
        "Random seeds set (clustering, UMAP, subsampling, imputation).",
        "Raw data deposited in SRA/GEO/ENA with complete metadata.",
        "Code in a public git repository with a README that reproduces the figures.",
        "Intermediate files documented, or the pipeline able to regenerate them.",
        "Statistics described precisely: test used, covariates, correction method, thresholds, n.",
    ]))
    return write_page("stats.html", "17. Statistics", "".join(b))


def pipelines():
    b = [h1("18. Workflow managers: Nextflow &amp; Snakemake",
            "Turning a folder of shell commands into a reproducible, resumable, portable pipeline.")]

    b.append(h2("18.1 Why bother"))
    b.append(ul([
        "<b>Parallelism for free</b> &mdash; independent samples run simultaneously, locally or on SLURM/AWS/Azure.",
        "<b>Resume</b> &mdash; a crash at sample 47 of 50 does not mean rerunning 46 samples.",
        "<b>Reproducibility</b> &mdash; every process runs in a pinned container/conda environment.",
        "<b>Portability</b> &mdash; the same code runs on your laptop, the university cluster and the cloud.",
        "<b>Provenance</b> &mdash; automatic reports of what ran, with which version, for how long.",
        "<b>Community pipelines</b> &mdash; nf-core gives you production-grade, peer-reviewed workflows for free.",
    ]))
    b.append(table(["", "Nextflow", "Snakemake"], [
        ["Language", "Groovy-based DSL2", "Python"],
        ["Model", "Dataflow: processes connected by channels", "Rules working backwards from desired output files"],
        ["Strength", "Cloud/HPC scaling, containers, nf-core ecosystem", "Pythonic, easy if you know Python, great for file-driven work"],
        ["Community pipelines", "nf-core (100+ curated pipelines)", "Snakemake workflow catalog"],
        ["Learning curve", "Steeper", "Gentler for Python users"],
    ]))

    b.append(h2("18.2 The fastest win: nf-core"))
    b.append(p("Before writing anything, check whether nf-core already has your pipeline. These are community-built, "
               "tested, versioned and used in production worldwide."))
    b.append(code('''
# Install
mamba create -n nf -y nextflow nf-core
conda activate nf
nf-core pipelines list | head -20

# Run RNA-seq on your data - genuinely this short
nextflow run nf-core/rnaseq -r 3.14.0 \\
  --input samplesheet.csv \\
  --outdir results \\
  --genome GRCh38 \\
  -profile docker \\
  -resume

# samplesheet.csv
# sample,fastq_1,fastq_2,strandedness
# CTRL_1,/data/C1_R1.fq.gz,/data/C1_R2.fq.gz,reverse
# TREAT_1,/data/T1_R1.fq.gz,/data/T1_R2.fq.gz,reverse
''', "bash"))
    b.append(out('''
------------------------------------------------------
                                        ,--./,-.
        ___     __   __   __   ___     /,-._.--~'
  |\\ | |__  __ /  ` /  \\ |__) |__         }  {
  | \\| |       \\__, \\__/ |  \\ |___     \\`-._,-`-,
                                        `._,._,'
  nf-core/rnaseq v3.14.0
------------------------------------------------------
executor >  local (48)
[a1/4f2c8b] process > NFCORE_RNASEQ:RNASEQ:FASTQC (CTRL_1)        [100%] 6 of 6 ✔
[7d/9e1a2c] process > NFCORE_RNASEQ:RNASEQ:TRIMGALORE (CTRL_1)    [100%] 6 of 6 ✔
[3f/8b2d1e] process > NFCORE_RNASEQ:RNASEQ:STAR_ALIGN (CTRL_1)    [100%] 6 of 6 ✔
[9c/2e4a7b] process > NFCORE_RNASEQ:RNASEQ:SALMON_QUANT (CTRL_1)  [100%] 6 of 6 ✔
[5b/1d8f3a] process > NFCORE_RNASEQ:RNASEQ:MULTIQC                [100%] 1 of 1 ✔
-[nf-core/rnaseq] Pipeline completed successfully-
'''))
    b.append(table(["Pipeline", "Does"], [
        ["<code>nf-core/rnaseq</code>", "Bulk RNA-seq: QC &rarr; align &rarr; quantify &rarr; MultiQC"],
        ["<code>nf-core/sarek</code>", "Germline and somatic variant calling (GATK best practices)"],
        ["<code>nf-core/atacseq</code> / <code>chipseq</code>", "Peak calling with full QC and consensus peaks"],
        ["<code>nf-core/scrnaseq</code>", "Cell Ranger / Alevin / STARsolo / kallisto"],
        ["<code>nf-core/methylseq</code>", "Bismark or bwa-meth workflows"],
        ["<code>nf-core/mag</code>", "Metagenome assembly and binning"],
        ["<code>nf-core/nanoseq</code>", "Nanopore analysis"],
        ["<code>nf-core/differentialabundance</code>", "DE analysis and reports from count matrices"],
    ]))
    b.append(note("<p><code>-resume</code> is the flag you will love most. It reuses cached results for every step whose "
                  "inputs and code are unchanged, so fixing a typo in step 5 does not rerun steps 1&ndash;4.</p>", "tip"))

    b.append(h2("18.3 Writing your own Nextflow pipeline"))
    b.append(code('''
#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

params.reads  = "data/*_{R1,R2}.fastq.gz"
params.genome = "refs/GRCh38.fa"
params.outdir = "results"

process FASTP {
    tag "$sample_id"
    publishDir "${params.outdir}/trimmed", mode: 'copy'
    conda "bioconda::fastp=0.23.4"
    cpus 4
    memory '8 GB'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("${sample_id}_{1,2}.trim.fq.gz"), emit: reads
    path "${sample_id}.fastp.json",                              emit: json

    script:
    """
    fastp -i ${reads[0]} -I ${reads[1]} \\
          -o ${sample_id}_1.trim.fq.gz -O ${sample_id}_2.trim.fq.gz \\
          --detect_adapter_for_pe -w ${task.cpus} \\
          -j ${sample_id}.fastp.json -h ${sample_id}.fastp.html
    """
}

process BWA_ALIGN {
    tag "$sample_id"
    publishDir "${params.outdir}/bam", mode: 'copy'
    conda "bioconda::bwa=0.7.17 bioconda::samtools=1.19"
    cpus 16
    memory '32 GB'

    input:
    tuple val(sample_id), path(reads)
    path genome
    path index

    output:
    tuple val(sample_id), path("${sample_id}.bam"), path("${sample_id}.bam.bai")

    script:
    """
    bwa mem -t ${task.cpus} -R "@RG\\\\tID:${sample_id}\\\\tSM:${sample_id}\\\\tPL:ILLUMINA" \\
        ${genome} ${reads[0]} ${reads[1]} \\
      | samtools sort -@ 4 -o ${sample_id}.bam -
    samtools index ${sample_id}.bam
    """
}

process MULTIQC {
    publishDir "${params.outdir}", mode: 'copy'
    conda "bioconda::multiqc=1.21"

    input:  path '*'
    output: path "multiqc_report.html"
    script: "multiqc ."
}

workflow {
    read_pairs = Channel.fromFilePairs(params.reads, checkIfExists: true)
    genome     = file(params.genome)
    index      = Channel.fromPath("${params.genome}.{amb,ann,bwt,pac,sa}").collect()

    FASTP(read_pairs)
    BWA_ALIGN(FASTP.out.reads, genome, index)
    MULTIQC(FASTP.out.json.collect())
}
''', "groovy", "main.nf"))
    b.append(code('''
# nextflow.config - separate the *what* from the *where it runs*
profiles {
    standard { process.executor = 'local' }
    slurm {
        process.executor = 'slurm'
        process.queue    = 'normal'
        process.clusterOptions = '--account=mylab'
    }
    docker     { docker.enabled = true }
    singularity{ singularity.enabled = true; singularity.autoMounts = true }
    conda      { conda.enabled = true }
}

process {
    errorStrategy = 'retry'
    maxRetries    = 2
    withLabel: big_mem { memory = '64 GB'; cpus = 16 }
}

report  { enabled = true; file = "${params.outdir}/report.html" }
timeline{ enabled = true; file = "${params.outdir}/timeline.html" }
trace   { enabled = true; file = "${params.outdir}/trace.txt" }
''', "groovy", "nextflow.config"))
    b.append(code('''
nextflow run main.nf -profile slurm,singularity -resume
''', "bash"))

    b.append(h2("18.4 The same pipeline in Snakemake"))
    b.append(code('''
configfile: "config.yaml"
SAMPLES = config["samples"]

rule all:
    input:
        expand("results/bam/{sample}.bam.bai", sample=SAMPLES),
        "results/multiqc_report.html"

rule fastp:
    input:
        r1 = "data/{sample}_R1.fastq.gz",
        r2 = "data/{sample}_R2.fastq.gz"
    output:
        r1 = "results/trimmed/{sample}_1.fq.gz",
        r2 = "results/trimmed/{sample}_2.fq.gz",
        json = "results/qc/{sample}.fastp.json"
    threads: 4
    conda: "envs/qc.yaml"
    log: "logs/fastp/{sample}.log"
    shell:
        "fastp -i {input.r1} -I {input.r2} -o {output.r1} -O {output.r2} "
        "--detect_adapter_for_pe -w {threads} -j {output.json} 2> {log}"

rule bwa_align:
    input:
        r1 = "results/trimmed/{sample}_1.fq.gz",
        r2 = "results/trimmed/{sample}_2.fq.gz",
        genome = config["genome"]
    output:
        bam = "results/bam/{sample}.bam",
        bai = "results/bam/{sample}.bam.bai"
    threads: 16
    resources: mem_mb = 32000
    conda: "envs/align.yaml"
    log: "logs/bwa/{sample}.log"
    shell:
        r"""
        bwa mem -t {threads} \
          -R '@RG\tID:{wildcards.sample}\tSM:{wildcards.sample}\tPL:ILLUMINA' \
          {input.genome} {input.r1} {input.r2} 2> {log} \
        | samtools sort -@ 4 -o {output.bam} -
        samtools index {output.bam}
        """

rule multiqc:
    input: expand("results/qc/{sample}.fastp.json", sample=SAMPLES)
    output: "results/multiqc_report.html"
    conda: "envs/qc.yaml"
    shell: "multiqc results/qc -o results -n multiqc_report.html"
''', "python", "Snakefile"))
    b.append(code('''
# config.yaml
samples: [CTRL_1, CTRL_2, CTRL_3, TREAT_1, TREAT_2, TREAT_3]
genome: refs/GRCh38.fa
''', "yaml", "config.yaml"))
    b.append(code('''
snakemake -n                                   # dry run: what would happen
snakemake --dag | dot -Tsvg > dag.svg          # visualise the workflow
snakemake --cores 32 --use-conda               # run locally
snakemake --profile slurm --jobs 100           # run on a cluster
snakemake --report report.html                 # provenance report
''', "bash"))
    b.append(out('''
Building DAG of jobs...
Job stats:
job          count
---------  -------
all              1
bwa_align        6
fastp            6
multiqc          1
total           14
'''))

    b.append(h2("18.5 Good pipeline habits"))
    b.append(ol([
        "<b>One process = one tool.</b> Small steps resume better and are easier to debug.",
        "<b>Pin every version</b> in the conda/container spec. <code>bwa</code> is not a version; <code>bwa=0.7.17</code> is.",
        "<b>Never hard-code paths.</b> Use params/config so the pipeline runs on any machine.",
        "<b>Write logs per process</b> and keep them with the results.",
        "<b>Declare resources</b> (cpus, memory, time) so the scheduler can pack jobs properly.",
        "<b>Test on a tiny dataset</b> first &mdash; nf-core pipelines ship a <code>test</code> profile for exactly this.",
        "<b>Version-control the pipeline</b> and tag the commit used for each published analysis.",
        "<b>Always end with MultiQC</b> so QC is part of the pipeline, not an afterthought.",
    ]))
    return write_page("pipelines.html", "18. Pipelines", "".join(b))


def projects():
    b = [h1("19. Practice projects",
            "Seven graded projects using free public data. Finishing these is what turns reading into skill.")]

    b.append(note("<p>Do them in order. Each one builds on the last, and each ends with a deliverable you can put in a "
                  "GitHub portfolio. Write a short README for every project stating the question, the data, the methods "
                  "with versions, and the conclusion &mdash; that habit alone will put you ahead of most beginners.</p>", "tip"))

    b.append(h2("Project 1 &mdash; E. coli variant calling (beginner, ~3 hours)"))
    b.append(kv([
        ("Goal", "Complete a DNA variant-calling pipeline end to end on a small genome."),
        ("Data", "E. coli K-12 MG1655 reference (NCBI: GCF_000005845.2) + any SRA run, e.g. SRR2584866 (~4 Mb genome, tiny files)."),
        ("Skills", "Chapters 3&ndash;7."),
    ]))
    b.append(code('''
mkdir -p ecoli/{raw,ref,qc,bam,vcf} && cd ecoli

# Data
fastq-dump --split-files --gzip -X 500000 SRR2584866 -O raw/
datasets download genome accession GCF_000005845.2 --include genome
unzip ncbi_dataset.zip && cp ncbi_dataset/data/*/*.fna ref/ecoli.fa

# Pipeline
fastqc raw/*.fastq.gz -o qc/ && multiqc qc -o qc
fastp -i raw/SRR2584866_1.fastq.gz -I raw/SRR2584866_2.fastq.gz \\
      -o raw/t1.fq.gz -O raw/t2.fq.gz -h qc/fastp.html -w 4
bwa index ref/ecoli.fa && samtools faidx ref/ecoli.fa
bwa mem -t 4 -R '@RG\\tID:s1\\tSM:s1\\tPL:ILLUMINA' ref/ecoli.fa raw/t1.fq.gz raw/t2.fq.gz \\
  | samtools sort -o bam/s1.bam - && samtools index bam/s1.bam
samtools flagstat bam/s1.bam
bcftools mpileup -f ref/ecoli.fa bam/s1.bam -Ou \\
  | bcftools call -mv -Ov | bcftools norm -f ref/ecoli.fa -m -both > vcf/raw.vcf
bcftools filter -e 'QUAL<30 || DP<10' vcf/raw.vcf > vcf/filtered.vcf
grep -vc "^#" vcf/filtered.vcf
''', "bash"))
    b.append(ul([
        "<b>Deliverable:</b> a MultiQC report, a filtered VCF, a one-paragraph summary of how many SNPs vs indels you found "
        "and what your filtering removed.",
        "<b>Stretch:</b> annotate with SnpEff, and view the top variants in IGV.",
    ]))

    b.append(h2("Project 2 &mdash; Human RNA-seq differential expression (intermediate, ~1 day)"))
    b.append(kv([
        ("Goal", "Produce a defensible DE gene list with QC, PCA and enrichment."),
        ("Data", "GEO series with 3v3 or more replicates, e.g. the airway smooth muscle dataset (GSE52778, dexamethasone-treated) &mdash; also available preprocessed as the Bioconductor <code>airway</code> package if you want to skip alignment."),
        ("Skills", "Chapters 5, 6, 9, 16."),
    ]))
    b.append(code('''
# Fast route: Salmon on a subset, then DESeq2
for s in SRR1039508 SRR1039509 SRR1039512 SRR1039513 SRR1039516 SRR1039517; do
  fasterq-dump $s --split-files -e 4 -O raw/ && gzip raw/${s}_*.fastq
  salmon quant -i refs/salmon_index -l A -1 raw/${s}_1.fastq.gz -2 raw/${s}_2.fastq.gz \\
    --validateMappings -p 8 -o quant/$s
done
''', "bash"))
    b.append(ol([
        "Build the metadata table (sample, condition, cell line as batch).",
        "tximport &rarr; DESeq2 with <code>~ cell + dex</code>.",
        "PCA and sample-distance heatmap &mdash; does PC1 separate treatment or cell line?",
        "Volcano plot, top-40 heatmap, results CSV.",
        "GO/GSEA enrichment with the correct universe.",
        "<b>Deliverable:</b> an R Markdown report with figures and a short interpretation. Known positive control: "
        "<code>DUSP1</code>, <code>KLF15</code>, <code>PER1</code> should go up with dexamethasone.",
    ]))

    b.append(h2("Project 3 &mdash; 10x PBMC single-cell (intermediate, ~1 day)"))
    b.append(kv([
        ("Goal", "Take a droplet dataset to annotated cell types."),
        ("Data", "10x Genomics free public PBMC datasets (e.g. 'PBMCs from a Healthy Donor, 3k or 10k cells') &mdash; download the filtered feature-barcode matrix directly, no alignment needed."),
        ("Skills", "Chapter 10."),
    ]))
    b.append(ol([
        "QC violin plots; justify your thresholds in writing.",
        "Scrublet doublet removal.",
        "Normalise, HVGs, PCA, neighbours, UMAP, Leiden at resolutions 0.2 / 0.5 / 1.0.",
        "Marker genes per cluster; annotate with canonical PBMC markers.",
        "Cross-check with CellTypist and report where the two disagree and why.",
        "<b>Deliverable:</b> an annotated UMAP, a marker dot plot, and a table of cell-type proportions.",
    ]))

    b.append(h2("Project 4 &mdash; ATAC-seq peak calling (intermediate, ~1 day)"))
    b.append(kv([
        ("Goal", "Call reproducible peaks and connect them to gene regulation."),
        ("Data", "ENCODE ATAC-seq for a cell line such as GM12878 or K562 (download FASTQ or the released BAMs)."),
        ("Skills", "Chapters 6, 11."),
    ]))
    b.append(ol([
        "Align with Bowtie2, filter chrM/duplicates/blacklist, report the chrM fraction.",
        "Fragment size distribution &mdash; can you see the nucleosome ladder?",
        "TSS enrichment score and FRiP.",
        "MACS3 peaks on two replicates, then IDR.",
        "Annotate peaks (ChIPseeker), run HOMER motifs.",
        "<b>Deliverable:</b> a QC panel, a peak annotation pie chart, the top 10 enriched motifs, and a screenshot of a "
        "promoter region in IGV.",
    ]))

    b.append(h2("Project 5 &mdash; Bacterial genome assembly (intermediate, ~half day)"))
    b.append(kv([
        ("Goal", "Produce and validate a complete bacterial genome."),
        ("Data", "Any ONT + Illumina bacterial pair on SRA, or the Unicycler/Trycycler tutorial datasets."),
        ("Skills", "Chapters 14, 15."),
    ]))
    b.append(ol([
        "NanoPlot the reads; report N50 and yield.",
        "Assemble with Flye; polish with Medaka and then Polypolish.",
        "QUAST + BUSCO + Merqury QV before and after polishing &mdash; quantify the improvement.",
        "Annotate with Bakta.",
        "<b>Deliverable:</b> a table comparing draft vs polished assembly metrics, and a statement of how many "
        "chromosomes/plasmids you recovered.",
    ]))

    b.append(h2("Project 6 &mdash; Plant GWAS on a rice diversity panel (intermediate, ~1 day)"))
    b.append(kv([
        ("Goal", "Run a population-scale genotype-to-phenotype analysis and defend the population structure correction."),
        ("Data", "Rice SNP-Seek (3K Rice Genomes) genotypes plus a public phenotype table, or any GBS dataset on SRA "
                 "with matching trait data."),
        ("Skills", "Chapter 16, plus chapters 6, 7 and 17."),
    ]))
    b.append(ol([
        "Filter the VCF: <code>--max-missing 0.9 --maf 0.05 --minQ 30</code>, then impute with Beagle.",
        "Run PCA and ADMIXTURE. Rice splits strongly into indica and japonica &mdash; confirm you can see it.",
        "GWAS with GEMMA (kinship + 3 PCs). Produce Manhattan and QQ plots and report &lambda;.",
        "Check whether any peak overlaps a known yield locus (<i>Gn1a</i>, <i>GS3</i>, <i>DEP1</i>).",
        "Re-run the GWAS <i>without</i> structure correction and compare the QQ plots &mdash; this is the single most "
        "instructive experiment in the whole project.",
        "<b>Deliverable:</b> Manhattan + QQ plots for both models, &lambda; values, and a short paragraph on why "
        "correction matters.",
    ]))

    b.append(h2("Project 7 &mdash; Build a Nextflow pipeline (advanced, ~2 days)"))
    b.append(kv([
        ("Goal", "Convert project 1, 2 or 6 into a reproducible, resumable, containerised pipeline."),
        ("Skills", "Chapter 18, plus everything before it."),
    ]))
    b.append(ol([
        "Write <code>main.nf</code> with processes for QC, trim, align, call, report.",
        "Add a <code>nextflow.config</code> with local/slurm and docker/conda profiles.",
        "Parameterise inputs with a samplesheet CSV.",
        "Verify <code>-resume</code> works by deleting one output and rerunning.",
        "Publish to GitHub with a README, an example samplesheet and a test profile.",
        "<b>Deliverable:</b> a public repository someone else can clone and run in one command.",
    ]))

    b.append(h2("Where to find more data"))
    b.append(table(["Source", "Good for"], [
        ["SRA / ENA", "Any raw reads; use ENA for direct FASTQ download links"],
        ["GEO", "Processed matrices &mdash; skip straight to the analysis"],
        ["ENCODE portal", "Uniformly processed ChIP/ATAC/RNA with quality metrics you can compare against"],
        ["10x Genomics datasets page", "Free single-cell matrices of every flavour"],
        ["Genome in a Bottle", "Truth sets for benchmarking your variant pipeline"],
        ["Galaxy training datasets", "Small, curated, designed for teaching"],
        ["nf-core test datasets", "Tiny inputs for pipeline development"],
        ["Zenodo / figshare", "Supplementary data from papers"],
    ]))

    b.append(h2("Building a portfolio"))
    b.append(ul([
        "One public repository per project, each with a README stating question, data, methods, versions, results.",
        "Include the figures directly in the README so a reviewer sees output without running anything.",
        "Write your analysis as an R Markdown or Jupyter notebook that knits/executes cleanly from top to bottom.",
        "Add an <code>environment.yml</code> so anyone can reproduce it.",
        "Write a short blog post or LinkedIn summary of one interesting thing you learned per project &mdash; "
        "explaining is how you find the gaps in your understanding.",
    ]))
    return write_page("projects.html", "19. Practice projects", "".join(b))


def cheatsheet():
    b = [h1("Command cheat sheet",
            "One page you can print. Every command here appears with full context in the chapters.")]

    b.append(h2("Getting data"))
    b.append(code('''
prefetch SRR1553607 && fasterq-dump SRR1553607 --split-files -e 8
fastq-dump --split-files -X 100000 --gzip SRR1553607     # small test slice
wget ftp://ftp.ensembl.org/pub/release-111/fasta/homo_sapiens/dna/*.dna.primary_assembly.fa.gz
md5sum -c md5sums.txt
''', "bash"))

    b.append(h2("Inspecting files"))
    b.append(code('''
zcat r.fq.gz | head -8                       # peek at FASTQ
echo $(( $(zcat r.fq.gz | wc -l) / 4 ))      # count reads
seqkit stats *.fq.gz                          # read stats table
samtools view aln.bam chr1:1000-2000 | head  # peek at a BAM region
samtools view -H aln.bam                      # BAM header
bcftools view -h var.vcf.gz                   # VCF header
less -S big.gtf                               # page without wrapping
awk '{s+=$3-$2} END{print s}' regions.bed     # total bp in a BED
''', "bash"))

    b.append(h2("QC and trimming"))
    b.append(code('''
fastqc -t 8 -o qc/ *.fastq.gz
multiqc . -o qc/
fastp -i R1.fq.gz -I R2.fq.gz -o t1.fq.gz -O t2.fq.gz \\
      --detect_adapter_for_pe -q 20 -l 36 --trim_poly_g -w 8 -h qc/s.html -j qc/s.json

# Trimmomatic PE - 4 outputs; steps run in the order written
trimmomatic PE -threads 8 -phred33 \\
  R1.fq.gz R2.fq.gz \\
  R1.paired.fq.gz R1.unpaired.fq.gz R2.paired.fq.gz R2.unpaired.fq.gz \\
  ILLUMINACLIP:TruSeq3-PE-2.fa:2:30:10:2:True \\
  LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:36

# Trimmomatic SE
trimmomatic SE -threads 8 in.fq.gz out.fq.gz \\
  ILLUMINACLIP:TruSeq3-SE.fa:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:36

# Where conda keeps the adapter FASTAs
ls $CONDA_PREFIX/share/trimmomatic*/adapters/

trim_galore --paired --fastqc -o trim/ R1.fq.gz R2.fq.gz
cutadapt -a AGATCGGAAGAGC -A AGATCGGAAGAGC -q 20 -m 36 -o o1.fq.gz -p o2.fq.gz R1.fq.gz R2.fq.gz
''', "bash"))

    b.append(h2("Reference indexing"))
    b.append(code('''
samtools faidx genome.fa
gatk CreateSequenceDictionary -R genome.fa
bwa index genome.fa                    # or: bwa-mem2 index genome.fa
bowtie2-build genome.fa genome
hisat2-build genome.fa genome
STAR --runMode genomeGenerate --genomeDir star_idx --genomeFastaFiles genome.fa \\
     --sjdbGTFfile anno.gtf --sjdbOverhang 149 --runThreadN 16
salmon index -t gentrome.fa.gz -d decoys.txt -i salmon_idx -k 31 -p 16
''', "bash"))

    b.append(h2("Alignment"))
    b.append(code('''
bwa mem -t 16 -R '@RG\\tID:s1\\tSM:s1\\tPL:ILLUMINA' ref.fa r1.fq.gz r2.fq.gz | samtools sort -o s1.bam -
bowtie2 -x ref -1 r1.fq.gz -2 r2.fq.gz --very-sensitive -X 2000 -p 16 | samtools sort -o s1.bam -
hisat2 -x ref -1 r1.fq.gz -2 r2.fq.gz --rna-strandness RF -p 16 | samtools sort -o rna.bam -
STAR --genomeDir star_idx --readFilesIn r1.fq.gz r2.fq.gz --readFilesCommand zcat \\
     --outSAMtype BAM SortedByCoordinate --quantMode GeneCounts --runThreadN 16
minimap2 -ax map-ont -t 16 ref.fa ont.fq.gz | samtools sort -o ont.bam -
''', "bash"))

    b.append(h2("samtools"))
    b.append(code('''
samtools sort -@ 8 -o out.bam in.bam
samtools index out.bam
samtools view -b -q 30 -F 1804 -f 2 in.bam > filt.bam
samtools flagstat in.bam
samtools stats in.bam | grep ^SN
samtools idxstats in.bam
samtools depth -r chr1:1-1000 in.bam
samtools coverage in.bam
samtools merge merged.bam a.bam b.bam
samtools fastq -1 o1.fq.gz -2 o2.fq.gz -0 /dev/null -s /dev/null -n in.bam
samtools view -T ref.fa -C -o out.cram in.bam
samtools flags 99
''', "bash"))

    b.append(h2("Duplicates and recalibration"))
    b.append(code('''
gatk MarkDuplicates -I in.bam -O md.bam -M dup.txt --CREATE_INDEX true
samtools markdup -@ 8 pos.bam md.bam
gatk BaseRecalibrator -I md.bam -R ref.fa --known-sites dbsnp.vcf.gz -O recal.table
gatk ApplyBQSR -I md.bam -R ref.fa --bqsr-recal-file recal.table -O final.bam
''', "bash"))

    b.append(h2("Variant calling"))
    b.append(code('''
gatk HaplotypeCaller -R ref.fa -I in.bam -O s.g.vcf.gz -ERC GVCF
gatk GenotypeGVCFs -R ref.fa -V gendb://db -O cohort.vcf.gz
gatk Mutect2 -R ref.fa -I t.bam -I n.bam -normal N -O som.vcf.gz
bcftools mpileup -Ou -f ref.fa in.bam | bcftools call -mv -Oz -o calls.vcf.gz
freebayes -f ref.fa in.bam > calls.vcf
run_clair3.sh --bam_fn=ont.bam --ref_fn=ref.fa --platform=ont --model_path=M --output=out
''', "bash"))

    b.append(h2("bcftools"))
    b.append(code('''
bgzip -c in.vcf > in.vcf.gz && tabix -p vcf in.vcf.gz
bcftools norm -f ref.fa -m -both in.vcf.gz -Oz -o norm.vcf.gz
bcftools view -f PASS -v snps -i 'INFO/DP>20' in.vcf.gz -Oz -o out.vcf.gz
bcftools filter -s LOWQ -e 'QUAL<30 || DP<10' in.vcf.gz -Oz -o f.vcf.gz
bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%GT\\t%AD]\\n' in.vcf.gz
bcftools stats in.vcf.gz | grep ^SN
bcftools merge a.vcf.gz b.vcf.gz -Oz -o merged.vcf.gz
bcftools isec -p out_dir a.vcf.gz b.vcf.gz
bcftools concat chr*.vcf.gz -Oz -o all.vcf.gz
''', "bash"))

    b.append(h2("bedtools"))
    b.append(code('''
bedtools intersect -a a.bed -b b.bed -wa -wb
bedtools intersect -a a.bed -b b.bed -v            # NOT overlapping
bedtools merge -i sorted.bed -d 100
bedtools subtract -a a.bed -b b.bed
bedtools closest -a a.bed -b b.bed -d
bedtools slop -i a.bed -g genome.txt -b 2000
bedtools getfasta -fi ref.fa -bed a.bed -fo out.fa
bedtools genomecov -ibam in.bam -bg > cov.bedgraph
bedtools bamtobed -i in.bam > out.bed
sort -k1,1 -k2,2n in.bed > sorted.bed               # required by many subcommands
''', "bash"))

    b.append(h2("RNA-seq"))
    b.append(code('''
salmon quant -i idx -l A -1 r1.fq.gz -2 r2.fq.gz --validateMappings --gcBias -p 8 -o out
kallisto quant -i idx -o out -b 100 r1.fq.gz r2.fq.gz
featureCounts -T 8 -p --countReadPairs -a anno.gtf -t exon -g gene_id -s 2 -o counts.txt *.bam
htseq-count -f bam -r pos -s reverse -i gene_id in.bam anno.gtf > counts.txt
stringtie in.bam -G anno.gtf -o out.gtf -p 8
''', "bash"))

    b.append(h2("Peaks and signal"))
    b.append(code('''
macs3 callpeak -t chip.bam -c input.bam -f BAMPE -g hs -n name -q 0.05 --outdir peaks/
macs3 callpeak -t atac.bam -f BAMPE -g hs -n atac --nomodel --shift -75 --extsize 150 -q 0.01
macs3 callpeak -t k27me3.bam -c input.bam -f BAMPE -g hs -n broad --broad --broad-cutoff 0.1
bamCoverage -b in.bam -o out.bw --binSize 10 --normalizeUsing RPGC --effectiveGenomeSize 2913022398 -p 16
bamCompare -b1 chip.bam -b2 input.bam -o log2.bw --operation log2 -p 16
computeMatrix reference-point -S a.bw -R tss.bed --referencePoint TSS -a 2000 -b 2000 -o m.gz
plotHeatmap -m m.gz -out heatmap.png
idr --samples r1.narrowPeak r2.narrowPeak --input-file-type narrowPeak -o idr.txt
''', "bash"))

    b.append(h2("Long reads, assembly, metagenomics"))
    b.append(code('''
NanoPlot --fastq reads.fq.gz -o qc/ --threads 8
filtlong --min_length 1000 --keep_percent 90 in.fq.gz | gzip > filt.fq.gz
flye --nano-hq reads.fq.gz --out-dir asm --threads 16
hifiasm -o out -t 32 hifi.fq.gz
spades.py -1 r1.fq.gz -2 r2.fq.gz -o asm --isolate -t 16
unicycler -1 r1.fq.gz -2 r2.fq.gz -l ont.fq.gz -o asm -t 16
medaka_consensus -i reads.fq.gz -d asm.fa -o polished -t 16
quast.py asm.fa -o quast_out
busco -i asm.fa -l bacteria_odb10 -m genome -o busco -c 16
sniffles --input ont.bam --vcf sv.vcf.gz --reference ref.fa
kraken2 --db DB --paired r1.fq.gz r2.fq.gz --report k.report --threads 16
bracken -d DB -i k.report -o out.species -r 150 -l S
metaphlan r1.fq.gz --input_type fastq --nproc 16 -o profile.txt
''', "bash"))

    b.append(h2("Handy one-liners"))
    b.append(code('''
# Reads per chromosome
samtools idxstats in.bam | awk '{print $1,$3}'
# Mean read length in a FASTQ
zcat r.fq.gz | awk 'NR%4==2{s+=length($0);n++} END{print s/n}'
# GC content of a FASTA
awk '/^>/{next}{gc+=gsub(/[GCgc]/,"");t+=length($0)} END{printf "%.2f%%\\n",100*gc/t}' g.fa
# Variants per chromosome
zcat v.vcf.gz | grep -v ^# | cut -f1 | sort | uniq -c
# Strip 'chr' prefix from a GTF
sed 's/^chr//' in.gtf > out.gtf
# Run 4 samples in parallel
cat samples.txt | xargs -P 4 -I{} sh -c 'fastqc {}_R1.fq.gz -o qc/'
# Watch a job's memory on SLURM
sacct -j JOBID --format=JobID,MaxRSS,Elapsed,State
''', "bash"))
    return write_page("cheatsheet.html", "Cheat sheet", "".join(b))


def glossary():
    terms = [
        ("Adapter", "Short synthetic DNA ligated to fragments so they bind the flow cell and carry indexes."),
        ("Allele frequency (AF)", "Fraction of reads (or chromosomes in a population) carrying the alternate allele."),
        ("Alignment", "Placing a read at its most likely position on a reference genome."),
        ("Amplicon", "A PCR product; amplicon sequencing targets specific loci."),
        ("ASV", "Amplicon Sequence Variant &mdash; exact sequence resolved by denoising, replacing 97% OTUs."),
        ("BAM", "Binary compressed SAM alignment file."),
        ("Barcode", "Sample index, or in single-cell, the cell identifier."),
        ("BED", "0-based half-open interval format: chrom, start, end."),
        ("bigWig", "Indexed binary signal track for genome browsers."),
        ("Bisulfite conversion", "Chemistry converting unmethylated C to U (read as T), revealing methylation."),
        ("Blacklist", "Genomic regions producing artefactual signal; excluded from ChIP/ATAC analysis."),
        ("BQSR", "Base Quality Score Recalibration &mdash; empirical correction of reported base qualities."),
        ("Bridge amplification", "Illumina cluster generation on the flow cell surface."),
        ("BWA", "Burrows-Wheeler Aligner; BWA-MEM is the standard DNA short-read aligner."),
        ("CIGAR", "String describing how a read aligns: M, I, D, N, S, H."),
        ("Contig", "A contiguous assembled sequence."),
        ("Coverage / depth", "Number of reads overlapping a position (e.g. 30&times;)."),
        ("CPM", "Counts Per Million &mdash; library-size-normalised counts."),
        ("CRAM", "Reference-based compressed alignment format, smaller than BAM."),
        ("de Bruijn graph", "k-mer-based assembly graph, used by short-read assemblers."),
        ("Demultiplexing", "Splitting pooled reads back into per-sample files using indexes."),
        ("Dispersion", "Extra variance beyond Poisson in count data; key parameter in DESeq2/edgeR."),
        ("DMR", "Differentially Methylated Region."),
        ("Doublet", "Two cells captured in one droplet in single-cell experiments."),
        ("Duplicate", "PCR or optical copy of the same original fragment."),
        ("Effective genome size", "Mappable portion of a genome; needed by MACS and deepTools."),
        ("FASTQ", "Read format: header, sequence, +, quality string."),
        ("FDR", "False Discovery Rate; expected fraction of false positives among discoveries."),
        ("FLAG", "Bitwise field in SAM encoding read properties."),
        ("FPKM/RPKM", "Length- and depth-normalised expression; largely superseded by TPM."),
        ("FRiP", "Fraction of Reads in Peaks &mdash; ChIP/ATAC signal-to-noise metric."),
        ("GTF/GFF", "1-based annotation formats describing genes, transcripts and exons."),
        ("GVCF", "VCF variant that also records reference blocks, enabling joint genotyping."),
        ("Hard clipping", "CIGAR H &mdash; bases removed from the read sequence entirely."),
        ("Haplotype", "Set of alleles inherited together on one chromosome copy."),
        ("HiFi", "PacBio circular consensus reads: long and highly accurate."),
        ("Indel", "Insertion or deletion, conventionally &le;50 bp."),
        ("Insert size", "Length of the original DNA fragment in a paired-end library."),
        ("k-mer", "Substring of length k; the unit of de Bruijn assembly and pseudoalignment."),
        ("Library", "The prepared, adapter-ligated pool of fragments loaded on the sequencer."),
        ("Long read", "Read of thousands to millions of bases (ONT, PacBio)."),
        ("MAF", "Minor Allele Frequency, or Mutation Annotation Format &mdash; context decides."),
        ("MAG", "Metagenome-Assembled Genome."),
        ("MAPQ", "Mapping quality; Phred-scaled confidence in a read's placement."),
        ("Multi-mapping", "A read that aligns equally well to several loci; usually MAPQ 0."),
        ("Nanopore", "Sequencing by measuring ionic current as DNA passes through a pore."),
        ("narrowPeak", "BED6+4 peak format from MACS with signal, p, q and summit."),
        ("Normalisation", "Removing technical differences so biological comparison is valid."),
        ("N50", "Length such that half the assembly is in contigs at least this long."),
        ("Paired-end", "Sequencing both ends of a fragment."),
        ("Panel of Normals", "Set of normal samples used to filter recurrent artefacts in somatic calling."),
        ("Peak calling", "Identifying regions of read enrichment in ChIP/ATAC data."),
        ("Phasing", "Determining which variants lie on the same chromosome copy."),
        ("Phred score", "Q = -10 log10(error probability)."),
        ("Pileup", "Per-base stack of aligned reads."),
        ("Pseudobulk", "Summing single-cell counts per sample and cell type for valid DE testing."),
        ("Read group (@RG)", "SAM header tag identifying sample, library and platform unit."),
        ("Reference bias", "Tendency to over-detect reference alleles."),
        ("SAM", "Human-readable alignment text format."),
        ("Soft clipping", "CIGAR S &mdash; unaligned bases retained in the read; key SV evidence."),
        ("Spike-in", "Known exogenous material added to enable absolute normalisation."),
        ("SNV / SNP", "Single nucleotide variant / polymorphism."),
        ("Strandedness", "Whether a library preserves transcript strand of origin."),
        ("Structural variant", "Genomic rearrangement &gt;50 bp."),
        ("Tagmentation", "Simultaneous fragmentation and adapter insertion by Tn5 transposase."),
        ("TPM", "Transcripts Per Million &mdash; length-then-depth-normalised expression."),
        ("Trimming", "Removing adapters and low-quality bases from reads."),
        ("Trimmomatic", "Widely used Java read trimmer that applies an explicit, ordered list of steps (ILLUMINACLIP, LEADING, TRAILING, SLIDINGWINDOW, MINLEN)."),
        ("ILLUMINACLIP", "Trimmomatic's adapter-removal step; uses simple alignment plus palindrome mode to catch read-through in paired-end data."),
        ("Palindrome mode", "Adapter detection that aligns read 1 against the reverse complement of read 2, letting very short adapter fragments be found."),
        ("Orphan / unpaired read", "A read whose mate was discarded during trimming. Trimmomatic writes these to separate output files."),
        ("UMI", "Unique Molecular Identifier &mdash; random tag distinguishing true duplicates."),
        ("UMAP", "Non-linear dimensionality reduction used to visualise single-cell data."),
        ("VAF", "Variant Allele Fraction &mdash; proportion of reads supporting the alternate allele."),
        ("VCF", "Variant Call Format."),
        ("VQSR", "Variant Quality Score Recalibration; ML-based filtering for large cohorts."),
        ("Allopolyploid", "Polyploid formed by combining genomes from different species (e.g. bread wheat AABBDD)."),
        ("Autopolyploid", "Polyploid with multiple copies of the same genome (e.g. cultivated potato, 4x)."),
        ("Dosage", "In polyploids, the number of copies of an allele (simplex, duplex, triplex...), estimated from allele read fractions."),
        ("GBS", "Genotyping-by-Sequencing; restriction-enzyme reduced representation for cheap population-scale genotyping."),
        ("Genomic selection", "Predicting breeding values from genome-wide markers rather than selecting on individual QTLs."),
        ("Homoeologue", "Corresponding gene copy in a different subgenome of an allopolyploid; a major source of false SNPs."),
        ("LAI", "LTR Assembly Index; plant-specific measure of how well repetitive regions are assembled."),
        ("NUPT / NUMT", "Plastid or mitochondrial DNA integrated into the nuclear genome; causes false organellar variants."),
        ("Pangenome", "Representation of a species' full gene content across accessions, often as a graph reference."),
        ("PAV", "Presence/absence variation; genes entirely missing from some individuals of a species."),
        ("Plastome", "The chloroplast genome; ~150 kb, circular, usually maternally inherited."),
        ("Ploidy", "Number of chromosome sets. Must be set explicitly in variant callers for polyploids."),
        ("Subgenome", "One of the ancestral genomes within an allopolyploid."),
        ("WGBS", "Whole Genome Bisulfite Sequencing."),
        ("WGS / WES", "Whole Genome / Whole Exome Sequencing."),
    ]
    b = [h1("Glossary", "Every term used in this course, defined in one line. Use your browser's find (Ctrl+F).")]
    rows = [[f"<b>{t}</b>", d] for t, d in sorted(terms, key=lambda x: x[0].lower())]
    b.append(table(["Term", "Definition"], rows))
    return write_page("glossary.html", "Glossary", "".join(b))


def resources():
    b = [h1("Free resources", "Where to keep learning after this course &mdash; all of these are free.")]

    b.append(h2("Interactive courses and training"))
    b.append(table(["Resource", "What it is"], [
        ["<b>Galaxy Training Network</b> (training.galaxyproject.org)", "Hundreds of hands-on NGS tutorials with data; runs in a browser, no installation"],
        ["<b>Data Carpentry Genomics</b> (datacarpentry.org/genomics-workshop)", "The best structured introduction to the shell + genomics workflow"],
        ["<b>Bioconductor workflows</b> (bioconductor.org/help/workflows)", "Peer-reviewed R analysis walkthroughs (RNA-seq, single-cell, methylation)"],
        ["<b>EMBL-EBI Training</b> (ebi.ac.uk/training)", "Free courses and on-demand webinars on every EBI resource"],
        ["<b>Rosalind</b> (rosalind.info)", "Programming problems that teach bioinformatics algorithms"],
        ["<b>Biostar Handbook</b>", "Practical, opinionated NGS handbook (partially free)"],
        ["<b>Harvard Chan Bioinformatics Core</b> (hbctraining.github.io)", "Excellent open training materials for RNA-seq, scRNA-seq, ChIP-seq"],
        ["<b>Sanger / Wellcome Connecting Science</b>", "Free course materials from their global training programme"],
    ]))

    b.append(h2("Books and long-form references"))
    b.append(ul([
        "<b>Bioinformatics Data Skills</b> (Vince Buffalo) &mdash; the best book on the practical craft: shell, git, data pipelines.",
        "<b>Computational Genomics with R</b> (Altuna Akalin) &mdash; free online, covers statistics, RNA-seq, methylation, ChIP.",
        "<b>Orchestrating Single-Cell Analysis with Bioconductor</b> (OSCA) &mdash; free, authoritative single-cell reference.",
        "<b>Single-cell best practices</b> (sc-best-practices.org) &mdash; free, Python/Scanpy-focused and current.",
        "<b>Modern Statistics for Modern Biology</b> (Holmes &amp; Huber) &mdash; free online, the statistics you actually need.",
        "<b>GATK Best Practices documentation</b> &mdash; read the actual docs, not blog summaries of them.",
    ]))

    b.append(h2("Communities &mdash; where to ask questions"))
    b.append(table(["Community", "Best for"], [
        ["<b>Biostars</b> (biostars.org)", "The main Q&amp;A site; search before asking, most questions are answered already"],
        ["<b>SEQanswers</b>", "Wet-lab and platform-specific discussion"],
        ["<b>Bioconductor support</b> (support.bioconductor.org)", "R package questions, often answered by the package authors"],
        ["<b>r/bioinformatics</b>", "Career advice, general discussion"],
        ["<b>nf-core Slack</b>", "Pipeline help, very welcoming to newcomers"],
        ["<b>GitHub Issues</b>", "Tool bugs &mdash; but search closed issues first, and give a reproducible example"],
    ]))
    b.append(note("<p><b>How to ask a good question:</b> state what you ran (the exact command), what you expected, what "
                  "happened (the exact error), your tool versions, and a small reproducible example. Questions like "
                  "'my alignment doesn't work' get ignored; questions with a command and an error get answered in minutes.</p>", "tip"))

    b.append(h2("Key databases and browsers"))
    b.append(table(["Resource", "Contains"], [
        ["Ensembl / UCSC Genome Browser", "Genomes, annotation, comparative genomics, browsers"],
        ["NCBI (SRA, GEO, RefSeq, dbSNP, ClinVar)", "Reads, expression, references, variants, clinical interpretation"],
        ["gnomAD", "Population allele frequencies from 800k+ exomes/genomes"],
        ["ENCODE / Roadmap / IHEC", "Regulatory maps: ChIP, ATAC, methylation across cell types"],
        ["GTEx", "Tissue-specific expression and eQTLs in humans"],
        ["The Human Protein Atlas", "Protein expression and localisation"],
        ["COSMIC / cBioPortal / GDC", "Cancer mutations and multi-omic tumour data"],
        ["STRING / Reactome / KEGG / MSigDB", "Interaction networks, pathways, gene sets"],
        ["UniProt / InterPro / AlphaFold DB", "Protein sequence, domains, predicted structures"],
        ["JASPAR / HOCOMOCO", "Transcription factor binding motifs"],
        ["OMIM / HPO / PanelApp", "Disease genes, phenotype ontology, clinical gene panels"],
        ["Ensembl Plants / Phytozome / Gramene", "Plant genomes, annotation and comparative genomics"],
        ["TAIR, MaizeGDB, Sol Genomics, SNP-Seek", "Species-specific plant portals with germplasm and variation data"],
    ]))

    b.append(h2("Compute if you have none"))
    b.append(ul([
        "<b>Galaxy</b> (usegalaxy.org / .eu / .org.au) &mdash; free public servers with hundreds of tools and generous storage. "
        "The single best option for learning without a server.",
        "<b>Google Colab</b> &mdash; free notebooks with a GPU; excellent for the R/Python downstream steps and single-cell analysis.",
        "<b>Terra / AnVIL / Cancer Genomics Cloud</b> &mdash; cloud platforms with free credits for research and hosted controlled-access data.",
        "<b>Your institution's HPC</b> &mdash; almost always free to students; ask your IT or research computing team.",
        "<b>WSL2 on Windows</b> &mdash; a real Linux environment on your laptop; fine for bacterial genomes and all downstream analysis.",
    ]))

    b.append(h2("Staying current"))
    b.append(ul([
        "Follow the preprint servers (bioRxiv 'Bioinformatics' and 'Genomics' sections).",
        "Watch the release notes of the tools you depend on &mdash; defaults change and that changes your results.",
        "Read benchmarking papers before adopting a new tool; the newest is rarely the best.",
        "Track the GA4GH standards if you work clinically.",
        "Re-run one old analysis a year with current tools. It is humbling and educational.",
    ]))

    b.append(h2("About this site"))
    b.append(p("<b>NGS Tutorial by Ankur</b> is a static, dependency-free HTML site. Everything works offline: copy the folder to a USB stick, "
               "open <code>index.html</code> in any browser, and the whole course is available with no internet connection. "
               "You are free to use it for teaching, share it, print it, and modify it."))
    b.append(note("<p>All plots in this course are <b>simulated from realistic distributions</b> to illustrate what real tool "
                  "output looks like &mdash; each caption says so. They are teaching illustrations, not results from any "
                  "specific experiment. Schematic diagrams are labelled as such.</p>", "note", "About the figures"))
    b.append(note("<p>Commands in this course are teaching examples using common defaults. Tools evolve; always check the "
                  "current official documentation, and validate any pipeline against a truth set (such as Genome in a Bottle) "
                  "before using it for research conclusions or clinical work.</p>", "warn"))
    return write_page("resources.html", "Free resources", "".join(b))


if __name__ == "__main__":
    for f in (stats, pipelines, projects, cheatsheet, glossary, resources):
        print("wrote", f())
