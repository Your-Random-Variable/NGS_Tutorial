"""Chapters 9-10: bulk RNA-seq and single-cell."""
from engine import *


def rnaseq():
    b = [h1("9. Bulk RNA-seq",
            "From FASTQ to a defensible list of differentially expressed genes, with the statistics explained.")]

    b.append(h2("9.1 Design decisions before you sequence"))
    b.append(table(["Decision", "Options", "Guidance"], [
        ["Library type", "polyA selection vs rRNA depletion (Ribo-Zero)", "polyA for intact mRNA from good RNA; rRNA depletion for FFPE, degraded RNA, bacteria, or if you want lncRNA/pre-mRNA"],
        ["Strandedness", "Unstranded / stranded (dUTP, reverse)", "Always choose stranded &mdash; it resolves overlapping and antisense genes for no extra cost"],
        ["Read layout", "SE50&ndash;100 vs PE75&ndash;150", "SE is fine and cheaper for gene-level DE; PE for isoforms, fusions, novel transcripts"],
        ["Depth", "20&ndash;30 M reads for DE; 50&ndash;100 M for isoforms", "More replicates beat more depth, almost always"],
        ["Replicates", "&ge;3 biological per group; 5&ndash;6 is comfortable", "Technical replicates are unnecessary on Illumina"],
        ["Batch", "Randomise conditions across days, lanes, operators", "Never process all controls on Monday and all treated on Friday"],
    ]))
    b.append(note("<p><b>Biological vs technical replicate.</b> Three flasks of cells split from the same culture on the same day "
                  "are <i>not</i> three biological replicates &mdash; they measure pipetting noise, not biological variability. "
                  "Independent cultures, animals or patients are.</p>", "key"))

    b.append(h2("9.2 Two routes: alignment-based vs alignment-free"))
    b.append(flow("Route A &mdash; alignment-based (STAR/HISAT2 + featureCounts)", [
        ("QC + trim", "fastp / Trim Galore"),
        ("Align to genome", "STAR or HISAT2, splice-aware"),
        ("BAM QC", "flagstat, RSeQC, Qualimap rnaseq"),
        ("Count reads per gene", "featureCounts or htseq-count with a GTF"),
        ("Differential expression", "DESeq2 / edgeR in R"),
    ]))
    b.append(flow("Route B &mdash; alignment-free (Salmon/kallisto)", [
        ("QC + trim", "fastp"),
        ("Quantify against the transcriptome", "salmon quant &mdash; minutes, not hours"),
        ("Import + summarise to gene level", "tximport in R"),
        ("Differential expression", "DESeq2 / edgeR"),
    ]))
    b.append(p("Route B is faster, lighter and handles multi-mapping across isoforms properly, so it is the default for "
               "standard gene-level DE. Route A gives you a BAM &mdash; needed for genome browsers, novel transcript discovery, "
               "variant calling from RNA, or fusion detection. Many labs run both."))

    b.append(h2("9.3 Route A: STAR + featureCounts"))
    b.append(code('''
# --- Build the STAR index (once; needs ~32-40 GB RAM for human) ---
STAR --runMode genomeGenerate --runThreadN 16 \\
     --genomeDir refs/star_index \\
     --genomeFastaFiles refs/GRCh38.fa \\
     --sjdbGTFfile refs/gencode.v45.annotation.gtf \\
     --sjdbOverhang 149          # = read length - 1

# --- Align one sample ---
STAR --genomeDir refs/star_index \\
     --readFilesIn 02_trimmed/S1_R1.fq.gz 02_trimmed/S1_R2.fq.gz \\
     --readFilesCommand zcat \\
     --runThreadN 16 \\
     --outSAMtype BAM SortedByCoordinate \\
     --quantMode GeneCounts \\
     --outSAMattributes NH HI AS nM NM MD \\
     --outFilterMultimapNmax 20 \\
     --outFileNamePrefix 03_aligned/S1.

samtools index 03_aligned/S1.Aligned.sortedByCoord.out.bam
''', "bash"))
    b.append(out('''
                          Number of input reads |       24102887
                      Average input read length |       298
                            Uniquely mapped reads number |       21894412
                                 Uniquely mapped reads % |       90.84%
                   Number of splices: Total |       8412339
        Mismatch rate per base, % |       0.24%
        % of reads mapped to multiple loci |       6.71%
        % of reads unmapped: too short |       1.98%
'''))
    b.append(note("<p>Uniquely mapped &gt;80% is healthy for human RNA-seq. A high 'unmapped: too short' fraction usually means "
                  "adapter contamination or rRNA/contaminant reads. Check the <code>Log.final.out</code> file for every sample &mdash; "
                  "MultiQC collects them automatically.</p>", "tip"))
    b.append(h3("Counting reads per gene"))
    b.append(code('''
featureCounts -T 8 -p --countReadPairs \\
  -a refs/gencode.v45.annotation.gtf \\
  -t exon -g gene_id \\
  -s 2 \\
  -o 04_counts/counts.txt \\
  03_aligned/*.Aligned.sortedByCoord.out.bam
''', "bash"))
    b.append(details("Flag meanings", kv([
        ("-p --countReadPairs", "Data is paired-end; count fragments not reads."),
        ("-t exon -g gene_id", "Summarise exon features up to the gene_id attribute."),
        ("-s 0 / 1 / 2", "Strandedness: 0 unstranded, 1 forward-stranded, 2 reverse-stranded (the usual dUTP protocol)."),
        ("-M --fraction", "Optionally count multi-mapping reads fractionally (usually leave off for DE)."),
        ("-O", "Allow a read to count for multiple overlapping features."),
    ])))
    b.append(out('''
||    Total alignments : 21894412                                            ||
||    Successfully assigned alignments : 18742119 (85.6%)                    ||
||    Running time : 1.42 minutes                                            ||

>>> head -3 04_counts/counts.txt (after the comment line)
Geneid              Chr    Start   End     Strand  Length  S1.bam  S2.bam  S3.bam
ENSG00000223972.5   chr1   11869   14409   +       1735    3       1       0
ENSG00000186092.7   chr1   65419   71585   +       2618    0       0       2
ENSG00000284733.2   chr1   450703  451697  -       995     1041    988     1122
'''))
    b.append(note("<p><b>Assignment rate below ~70%?</b> The usual causes are: wrong strandedness (<code>-s</code>), "
                  "chromosome naming mismatch between BAM and GTF, or a lot of intronic/rRNA reads. "
                  "Run featureCounts with <code>-s 0</code>, <code>-s 1</code> and <code>-s 2</code> on one sample &mdash; the correct "
                  "setting is obvious from the assignment rate.</p>", "warn"))
    b.append(code('''
# Turn the featureCounts output into a clean matrix for R
tail -n +2 04_counts/counts.txt | cut -f1,7- \\
  | sed '1s|03_aligned/||g; 1s|.Aligned.sortedByCoord.out.bam||g' \\
  > 04_counts/count_matrix.tsv
head -3 04_counts/count_matrix.tsv
''', "bash"))
    b.append(out('''
Geneid              S1     S2     S3     S4     S5     S6
ENSG00000223972.5   3      1      0      2      0      1
ENSG00000186092.7   0      0      2      0      1      0
ENSG00000284733.2   1041   988    1122   1503   1488   1571
'''))

    b.append(h2("9.4 Route B: Salmon"))
    b.append(code('''
# --- Build a decoy-aware index (once) ---
grep "^>" refs/GRCh38.fa | cut -d " " -f1 | sed 's/>//g' > refs/decoys.txt
cat refs/gencode.v45.transcripts.fa refs/GRCh38.fa | gzip > refs/gentrome.fa.gz
salmon index -t refs/gentrome.fa.gz -d refs/decoys.txt -i refs/salmon_index -k 31 -p 16

# --- Quantify each sample ---
for s in S1 S2 S3 S4 S5 S6; do
  salmon quant -i refs/salmon_index -l A \\
    -1 02_trimmed/${s}_R1.fq.gz -2 02_trimmed/${s}_R2.fq.gz \\
    --validateMappings --gcBias --seqBias --threads 8 \\
    -o 04_counts/salmon/${s}
done
''', "bash"))
    b.append(details("Flag meanings", kv([
        ("-l A", "Automatically infer library type/strandedness &mdash; check the inferred type in the log!"),
        ("--validateMappings", "Selective alignment: much more accurate than pure k-mer counting. On by default in recent versions."),
        ("--gcBias --seqBias", "Correct fragment GC and random-hexamer priming bias. Cheap insurance."),
        ("decoy-aware index", "Includes the whole genome as decoy so genomic reads do not get falsely assigned to transcripts."),
    ])))
    b.append(out('''
[info] Automatically detected most likely library type as ISR
[info] Mapping rate = 89.4127%

>>> head -3 04_counts/salmon/S1/quant.sf
Name                 Length  EffectiveLength  TPM        NumReads
ENST00000456328.2    1657    1408.000         0.412331   4.921
ENST00000450305.2    632     383.000          0.000000   0.000
ENST00000488147.1    1351    1102.000         18.884210  176.483
'''))
    b.append(kv([
        ("TPM", "Transcripts Per Million &mdash; length-normalised then depth-normalised. Comparable <i>within</i> a sample."),
        ("NumReads", "Estimated (fractional) reads assigned to the transcript. This is what you feed to DESeq2, via tximport."),
        ("EffectiveLength", "Transcript length corrected for fragment length distribution."),
        ("ISR", "Inward, Stranded, Reverse &mdash; the typical dUTP paired-end library."),
    ]))
    b.append(note("<p>Never run DESeq2 on TPM or FPKM. Those are already normalised, which breaks the negative-binomial "
                  "count model. Always give DESeq2 raw or estimated <b>counts</b> (tximport handles this correctly, passing "
                  "the effective lengths as offsets).</p>", "warn"))

    b.append(h2("9.5 Normalisation: which unit when?"))
    b.append(table(["Unit", "Corrects for", "Use for", "Do NOT use for"], [
        ["Raw counts", "Nothing", "Input to DESeq2/edgeR", "Comparing genes or samples directly"],
        ["CPM", "Library size", "Filtering low-expression genes", "Comparing different genes"],
        ["TPM", "Length + composition", "Comparing genes within/between samples, heatmaps", "Statistical testing"],
        ["FPKM/RPKM", "Length + library size", "Legacy reporting", "Cross-sample comparison (not composition-corrected)"],
        ["DESeq2 median-of-ratios", "Library size + composition", "The DE model itself", "&mdash;"],
        ["edgeR TMM", "Library size + composition", "The DE model, and CPM-TMM for plotting", "&mdash;"],
        ["VST / rlog", "Variance stabilisation", "PCA, clustering, heatmaps", "Statistical testing"],
    ]))

    b.append(h2("9.6 Differential expression with DESeq2"))
    b.append(code('''
library(DESeq2)
library(tximport)
library(ggplot2)
library(pheatmap)

## ---- 1. Load metadata ----
samples <- read.table("metadata/samples.tsv", header = TRUE, sep = "\\t",
                      stringsAsFactors = FALSE)
rownames(samples) <- samples$sample_id
samples$condition <- factor(samples$condition, levels = c("control", "treated"))
samples$batch     <- factor(samples$batch)

## ---- 2a. Import Salmon output (Route B) ----
files <- file.path("04_counts/salmon", samples$sample_id, "quant.sf")
names(files) <- samples$sample_id
tx2gene <- read.csv("refs/tx2gene.gencode.v45.csv")   # transcript_id, gene_id
txi <- tximport(files, type = "salmon", tx2gene = tx2gene)
dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ batch + condition)

## ---- 2b. OR load a featureCounts matrix (Route A) ----
# cts <- as.matrix(read.delim("04_counts/count_matrix.tsv", row.names = 1))
# cts <- cts[, rownames(samples)]                    # ORDER MUST MATCH
# dds <- DESeqDataSetFromMatrix(cts, colData = samples, design = ~ batch + condition)

## ---- 3. Filter very low counts ----
keep <- rowSums(counts(dds) >= 10) >= 3      # >=10 reads in at least 3 samples
dds  <- dds[keep, ]
cat("Genes retained:", nrow(dds), "\\n")

## ---- 4. Run the model ----
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "treated", "control"), alpha = 0.05)

## ---- 5. Shrink log2 fold changes (better ranking & plots) ----
resLFC <- lfcShrink(dds, coef = "condition_treated_vs_control", type = "apeglm")

summary(res)
''', "r", "05_deseq2.R"))
    b.append(out('''
Genes retained: 16482

out of 16482 with nonzero total read count
adjusted p-value < 0.05
LFC > 0 (up)       : 1204, 7.3%
LFC < 0 (down)     : 1087, 6.6%
outliers [1]       : 12, 0.073%
low counts [2]     : 1917, 12%
(mean count < 5)
'''))
    b.append(figure("volcano.svg",
        "The volcano plot summarises a differential expression result: effect size on the x axis, statistical confidence on the y. Report both thresholds &mdash; with enough replicates a 5% change can be significant yet biologically meaningless.",
        note_=SIM, width=560))
    b.append(h3("Quality checks &mdash; do these before you trust any gene"))
    b.append(code('''
## Variance-stabilised data for visualisation
vsd <- vst(dds, blind = FALSE)

## PCA - the single most informative RNA-seq plot
p <- plotPCA(vsd, intgroup = c("condition", "batch")) +
     geom_text(aes(label = name), vjust = -1, size = 3) +
     theme_bw() + ggtitle("PCA of VST-transformed counts")
ggsave("05_results/pca.png", p, width = 7, height = 5, dpi = 300)

## Sample-to-sample distance heatmap
sampleDists <- dist(t(assay(vsd)))
pheatmap(as.matrix(sampleDists), clustering_distance_rows = sampleDists,
         clustering_distance_cols = sampleDists,
         filename = "05_results/sample_distances.png")

## Dispersion fit - should be a decreasing cloud hugging the red trend line
png("05_results/dispersion.png", 800, 600); plotDispEsts(dds); dev.off()

## MA plot
png("05_results/ma.png", 800, 600); plotMA(resLFC, ylim = c(-5, 5)); dev.off()
''', "r"))
    b.append(figure("pca_batch.svg",
        "PCA is the first plot to inspect. On the left, condition separates on PC1 &mdash; a clean "
        "design. On the right, batch and condition are perfectly confounded, so no statistical method can "
        "separate the treatment effect from the batch effect.",
        note_="Simulated from realistic distributions to illustrate what real output looks like.", width=700))
    b.append(note("<p><b>How to read the PCA.</b> Replicates of a condition should cluster. If PC1 separates by batch rather "
                  "than by condition, you must include batch in the design (<code>~ batch + condition</code>) or use "
                  "<code>sva</code>/RUVSeq. If one replicate sits far from its group, investigate it before deciding whether "
                  "to exclude it &mdash; and say so in your methods.</p>", "key"))
    b.append(h3("Exporting and plotting results"))
    b.append(code('''
## Order, annotate and save
resOrdered <- as.data.frame(resLFC[order(resLFC$padj), ])
resOrdered$gene_id <- rownames(resOrdered)

library(org.Hs.eg.db)
resOrdered$symbol <- mapIds(org.Hs.eg.db,
                            keys = sub("\\\\..*", "", resOrdered$gene_id),
                            column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")

write.csv(resOrdered, "05_results/DE_results_all.csv", row.names = FALSE)
sig <- subset(resOrdered, padj < 0.05 & abs(log2FoldChange) > 1)
write.csv(sig, "05_results/DE_results_significant.csv", row.names = FALSE)
head(sig[, c("symbol","baseMean","log2FoldChange","pvalue","padj")], 5)

## Volcano plot
library(ggrepel)
resOrdered$sig <- ifelse(resOrdered$padj < 0.05 & abs(resOrdered$log2FoldChange) > 1,
                         ifelse(resOrdered$log2FoldChange > 0, "Up", "Down"), "NS")
v <- ggplot(resOrdered, aes(log2FoldChange, -log10(padj), colour = sig)) +
  geom_point(alpha = 0.6, size = 1.4) +
  scale_colour_manual(values = c(Up = "#d1495b", Down = "#00798c", NS = "grey80")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text_repel(data = head(subset(resOrdered, sig != "NS"), 20),
                  aes(label = symbol), size = 3, max.overlaps = 30) +
  theme_bw() + labs(title = "Treated vs Control", x = "log2 fold change", y = "-log10 adjusted p")
ggsave("05_results/volcano.png", v, width = 8, height = 6, dpi = 300)

## Heatmap of the top 40 genes
top <- head(rownames(resOrdered), 40)
mat <- assay(vsd)[top, ]
mat <- mat - rowMeans(mat)
rownames(mat) <- resOrdered[top, "symbol"]
pheatmap(mat, annotation_col = as.data.frame(colData(dds)[, c("condition","batch")]),
         filename = "05_results/top40_heatmap.png", width = 8, height = 9)
''', "r"))
    b.append(out('''
        symbol  baseMean  log2FoldChange     pvalue       padj
ENSG..  IL6      2841.22        4.8213    2.14e-88   3.52e-84
ENSG..  CXCL8    5120.87        4.1109    8.03e-76   6.61e-72
ENSG..  MMP9      912.44       -3.2841    1.92e-54   1.05e-50
ENSG..  SOD2     3402.19        2.7712    4.41e-49   1.82e-45
ENSG..  CCL2     1877.03        3.9024    7.28e-47   2.40e-43
'''))
    b.append(h3("Understanding the result columns"))
    b.append(kv([
        ("baseMean", "Mean normalised count across all samples &mdash; a rough expression level."),
        ("log2FoldChange", "log2(treated / control). +1 = doubled, &minus;1 = halved."),
        ("lfcSE", "Standard error of that estimate."),
        ("stat", "Wald statistic = LFC / lfcSE."),
        ("pvalue", "Raw p-value &mdash; never use this for gene selection."),
        ("padj", "Benjamini&ndash;Hochberg FDR-adjusted p. <b>This is your significance column.</b> NA means the gene was filtered out by independent filtering or flagged as an outlier."),
    ]))
    b.append(note("<p>Report both a statistical and an effect-size threshold: <code>padj &lt; 0.05</code> AND "
                  "<code>|log2FC| &gt; 1</code>. With enough replicates, a 5% expression change can be statistically "
                  "significant and biologically meaningless.</p>", "tip"))

    b.append(h2("9.7 edgeR &mdash; the main alternative"))
    b.append(code('''
library(edgeR)
counts <- read.delim("04_counts/count_matrix.tsv", row.names = 1)
group  <- factor(c("ctrl","ctrl","ctrl","trt","trt","trt"))

y <- DGEList(counts = counts, group = group)
keep <- filterByExpr(y, group = group)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")          # composition normalisation

design <- model.matrix(~ group)
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design)                       # quasi-likelihood F test
qlf <- glmQLFTest(fit, coef = 2)

topTags(qlf, n = 5)
write.csv(topTags(qlf, n = Inf)$table, "05_results/edgeR_results.csv")
''', "r"))
    b.append(p("DESeq2 and edgeR usually agree on 85&ndash;95% of significant genes. DESeq2 is a little more conservative with "
               "few replicates; edgeR's quasi-likelihood pipeline has excellent FDR control. limma-voom is a third option, "
               "fastest for very large cohorts (&gt;50 samples)."))

    b.append(h2("9.8 Functional enrichment"))
    b.append(code('''
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)

## Over-representation of GO terms in significant genes
sig_genes <- sub("\\\\..*", "", rownames(subset(resOrdered, padj < 0.05 & log2FoldChange > 1)))
universe  <- sub("\\\\..*", "", rownames(resOrdered))

ego <- enrichGO(gene = sig_genes, universe = universe, OrgDb = org.Hs.eg.db,
                keyType = "ENSEMBL", ont = "BP",
                pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = TRUE)
head(as.data.frame(ego)[, c("Description","GeneRatio","p.adjust","Count")], 5)
ggsave("05_results/go_dotplot.png", dotplot(ego, showCategory = 20), width = 8, height = 8)

## GSEA - uses ALL genes ranked, no arbitrary cutoff (usually preferable)
ranks <- resOrdered$log2FoldChange
names(ranks) <- sub("\\\\..*", "", resOrdered$gene_id)
ranks <- sort(na.omit(ranks), decreasing = TRUE)
gse <- gseGO(ranks, OrgDb = org.Hs.eg.db, keyType = "ENSEMBL", ont = "BP",
             pvalueCutoff = 0.05, verbose = FALSE)
''', "r"))
    b.append(out('''
                        Description GeneRatio     p.adjust Count
1        inflammatory response        88/1204  2.41e-21     88
2   cytokine-mediated signaling      112/1204  5.83e-19    112
3        response to lipopolysaccharide 54/1204  1.02e-15     54
4        leukocyte chemotaxis          41/1204  8.77e-13     41
5        regulation of cell adhesion   76/1204  4.19e-11     76
'''))
    b.append(note("<p><b>Use the right universe.</b> The background gene set must be the genes that <i>could</i> have been "
                  "detected (i.e. the genes that survived filtering), not all genes in the genome. Getting this wrong is the "
                  "most common enrichment-analysis error and inflates significance dramatically.</p>", "warn"))

    b.append(h2("9.9 Beyond gene-level DE"))
    b.append(table(["Analysis", "Tools", "Question answered"], [
        ["Transcript/isoform DE", "DRIMSeq, DEXSeq, IsoformSwitchAnalyzeR, swish", "Which isoform changed, not just which gene?"],
        ["Differential exon usage", "DEXSeq", "Alternative splicing at exon resolution"],
        ["Splicing events", "rMATS, MAJIQ, SUPPA2", "Exon skipping, intron retention, A5SS/A3SS quantification"],
        ["Novel transcripts", "StringTie + gffcompare", "Assemble transcripts not in the annotation"],
        ["Fusion genes", "STAR-Fusion, Arriba, FusionCatcher", "Chimeric transcripts (cancer)"],
        ["Deconvolution", "CIBERSORTx, MuSiC, xCell", "Cell-type proportions from bulk tissue"],
        ["WGCNA", "WGCNA", "Co-expression modules correlated with traits"],
        ["Allele-specific expression", "phASER, WASP", "Imbalance between the two alleles"],
        ["Variant calling from RNA", "GATK RNAseq best practices (SplitNCigarReads)", "Expressed variants, RNA editing"],
    ]))
    b.append(code('''
# StringTie: assemble transcripts and merge across samples
stringtie 03_aligned/S1.bam -G refs/gencode.v45.annotation.gtf -o 04_counts/S1.gtf -p 8 -l S1
ls 04_counts/*.gtf > mergelist.txt
stringtie --merge -G refs/gencode.v45.annotation.gtf -o 04_counts/merged.gtf mergelist.txt
gffcompare -r refs/gencode.v45.annotation.gtf -o 04_counts/gffcmp 04_counts/merged.gtf

# Arriba fusion detection (needs a STAR BAM with chimeric output enabled)
arriba -x Aligned.out.bam -o fusions.tsv -O fusions.discarded.tsv \\
       -a refs/GRCh38.fa -g refs/gencode.v45.annotation.gtf \\
       -b blacklist.tsv -k known_fusions.tsv
''', "bash"))

    b.append(h2("9.10 Common RNA-seq mistakes"))
    b.append(ol([
        "Running DE on TPM/FPKM instead of counts.",
        "Wrong strandedness setting &rarr; counts collapse to ~40% of reality.",
        "Ignoring batch structure &rarr; PC1 is your batch, not your biology.",
        "Using raw p-values instead of padj.",
        "Two replicates per group &mdash; dispersion cannot be estimated reliably.",
        "Deduplicating standard RNA-seq without UMIs &mdash; you delete real signal from highly expressed genes.",
        "Mismatched annotation versions between counting and downstream ID mapping.",
        "Testing enrichment against the whole genome as the background.",
        "Comparing samples processed with different pipelines or references.",
        "Not looking at a genome browser view of your top hits &mdash; some are annotation artefacts.",
    ]))
    return write_page("rnaseq.html", "9. Bulk RNA-seq", "".join(b))


def scrnaseq():
    b = [h1("10. Single-cell RNA-seq",
            "10x Genomics from raw reads to annotated cell types, with the QC decisions that determine your answer.")]

    b.append(h2("10.1 How droplet single-cell works"))
    b.append(p("In 10x Chromium, single cells are co-encapsulated with barcoded gel beads in oil droplets. Inside each "
               "droplet, reverse transcription attaches two tags to every cDNA molecule: a <b>cell barcode</b> (identical for "
               "all molecules from that droplet) and a <b>UMI</b> (unique per original mRNA molecule). "
               "R1 carries the barcode + UMI; R2 carries the actual transcript sequence."))
    b.append(code('''
R1 (28 bp, 10x v3):  [16 bp cell barcode][12 bp UMI]
R2 (90 bp):          cDNA sequence of the transcript
I1 (8-10 bp):        sample index
''', "text", "10x read structure"))
    b.append(figure("tenx_barcoding.svg",
        "In droplet single-cell protocols, read 1 carries a cell barcode and a UMI while read 2 carries the transcript. The barcode says which cell, the UMI says which original molecule &mdash; so counts are molecules rather than reads.",
        note_="Schematic."))
    b.append(kv([
        ("Cell barcode", "Identifies the droplet. ~737k whitelisted barcodes for v3."),
        ("UMI", "Identifies the original molecule, so PCR duplicates collapse to one count. This is why scRNA-seq counts are integer molecule counts."),
        ("Doublet", "Two cells in one droplet &rarr; one barcode with a mixed transcriptome. ~0.8% per 1000 cells loaded."),
        ("Ambient RNA", "Free mRNA from lysed cells contaminating every droplet ('soup')."),
        ("Empty droplet", "A droplet with only ambient RNA &mdash; most barcodes are these."),
    ]))
    b.append(table(["Technology", "Type", "Cells", "Notes"], [
        ["10x Chromium 3&prime;/5&prime;", "Droplet", "500&ndash;20,000+ per lane", "Dominant platform; 5&prime; enables TCR/BCR"],
        ["Smart-seq2/3", "Plate", "96&ndash;384", "Full-length transcripts, high sensitivity, isoform-level, expensive per cell"],
        ["Parse / Evercode, BD Rhapsody", "Combinatorial / nanowell", "10k&ndash;1M", "No instrument (Parse); fixable samples"],
        ["snRNA-seq", "Nuclei", "same as above", "For frozen tissue, brain, adipose; more intronic reads &mdash; count introns!"],
        ["CITE-seq", "Droplet + antibody tags", "as 10x", "Simultaneous surface protein measurement"],
        ["Multiome / scATAC", "Droplet", "as 10x", "RNA + chromatin accessibility in the same cell"],
    ]))

    b.append(h2("10.2 The pipeline"))
    b.append(flow("Single-cell RNA-seq workflow", [
        ("Raw FASTQ (R1 barcode+UMI, R2 cDNA)", "from bcl2fastq / mkfastq"),
        ("Alignment + barcode/UMI counting", "Cell Ranger, STARsolo, Alevin-fry or kallisto|bustools"),
        ("Cell calling", "distinguish real cells from empty droplets (EmptyDrops)"),
        ("Count matrix (genes &times; cells)", "matrix.mtx + barcodes.tsv + features.tsv, or .h5"),
        ("QC filtering", "min genes, max mito %, doublet removal, ambient RNA correction"),
        ("Normalise + feature selection", "log-normalise or SCTransform; 2000 HVGs"),
        ("Dimensionality reduction", "PCA &rarr; neighbours &rarr; UMAP"),
        ("Clustering", "Leiden / Louvain at a chosen resolution"),
        ("Marker genes + cell type annotation", "rank_genes_groups, known markers, reference mapping"),
        ("Downstream", "DE between conditions, trajectories, cell-cell communication"),
    ]))

    b.append(h2("10.3 Getting a count matrix"))
    b.append(code('''
# Cell Ranger (10x official; needs ~64 GB RAM)
cellranger count --id=sample1 \\
  --transcriptome=/refs/refdata-gex-GRCh38-2024-A \\
  --fastqs=00_raw/sample1 \\
  --sample=sample1 \\
  --create-bam=true \\
  --localcores=16 --localmem=64

# STARsolo - open source, much faster, near-identical results
STAR --genomeDir refs/star_index \\
  --readFilesIn 00_raw/S1_R2.fastq.gz 00_raw/S1_R1.fastq.gz \\
  --readFilesCommand zcat --runThreadN 16 \\
  --soloType CB_UMI_Simple \\
  --soloCBwhitelist refs/3M-february-2018.txt \\
  --soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 12 \\
  --soloFeatures Gene GeneFull Velocyto \\
  --soloCellFilter EmptyDrops_CR \\
  --outFileNamePrefix 04_counts/S1.

# Alevin-fry - fastest, lowest memory
salmon alevin -i refs/salmon_splici_index -l ISR -1 R1.fq.gz -2 R2.fq.gz \\
  --chromiumV3 --sketch -o alevin_out -p 16
alevin-fry generate-permit-list -d fw -k -i alevin_out -o quant_out
alevin-fry collate -i quant_out -r alevin_out -t 16
alevin-fry quant -i quant_out -m t2g_3col.tsv -o counts -t 16 -r cr-like
''', "bash"))
    b.append(out('''
Cell Ranger web_summary.html key metrics
-----------------------------------------
Estimated Number of Cells              8,412
Mean Reads per Cell                   34,127
Median Genes per Cell                  2,184
Median UMI Counts per Cell             6,891
Sequencing Saturation                  62.4%
Reads Mapped Confidently to Transcriptome  71.2%
Fraction Reads in Cells                88.3%
Valid Barcodes                         97.1%
Q30 Bases in RNA Read                  94.2%
'''))
    b.append(table(["Metric", "Healthy", "If it is off"], [
        ["Fraction reads in cells", "&gt;70%", "Low = high ambient RNA / dead cells / poor cell calling"],
        ["Median genes per cell", "1000&ndash;5000 (cell-type dependent)", "Low = degraded RNA, shallow sequencing, or nuclei"],
        ["Sequencing saturation", "50&ndash;80%", "Very low = sequence deeper; very high = you are wasting reads"],
        ["Valid barcodes", "&gt;90%", "Low = wrong chemistry version specified"],
        ["Estimated cells", "Close to what you loaded", "Far off = clogging, poor viability, or cell-calling failure"],
    ]))
    b.append(note("<p><b>Nuclei (snRNA-seq) must be counted with introns</b> (<code>--include-introns</code> in Cell Ranger, "
                  "<code>GeneFull</code> in STARsolo). Nuclear RNA is largely unspliced; without introns you lose most of your data.</p>", "warn"))

    b.append(h2("10.4 Analysis with Scanpy (Python)"))
    b.append(code('''
import scanpy as sc
import numpy as np
import pandas as pd

sc.settings.set_figure_params(dpi=100, facecolor="white")
sc.settings.figdir = "05_results/"

# ---- 1. Load ----
adata = sc.read_10x_mtx("04_counts/S1/outs/filtered_feature_bc_matrix/",
                        var_names="gene_symbols", cache=True)
adata.var_names_make_unique()
print(adata)
''', "python"))
    b.append(out('''
AnnData object with n_obs x n_vars = 8412 x 36601
    var: 'gene_ids', 'feature_types'
'''))
    b.append(h3("QC metrics and filtering"))
    b.append(code('''
# ---- 2. QC ----
adata.var["mt"]   = adata.var_names.str.startswith("MT-")
adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
adata.var["hb"]   = adata.var_names.str.contains(r"^HB[^(P)]")

sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"],
                           percent_top=None, log1p=False, inplace=True)

sc.pl.violin(adata, ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
             jitter=0.4, multi_panel=True, save="_qc_violin.png")
sc.pl.scatter(adata, x="total_counts", y="pct_counts_mt", save="_mt_vs_counts.png")

print(adata.obs[["n_genes_by_counts", "total_counts", "pct_counts_mt"]].describe())
''', "python"))
    b.append(out('''
       n_genes_by_counts  total_counts  pct_counts_mt
count        8412.000000   8412.000000    8412.000000
mean         2241.883738   8104.412030       8.412291
std          1102.417291   5821.774102       6.883104
min            201.000000    502.000000       0.104120
25%          1488.000000   4211.000000       4.221008
50%          2184.000000   6891.000000       6.914203
75%          2871.000000  10412.000000      10.882914
max          9214.000000  88412.000000      92.114201
'''))
    b.append(figure("sc_qc_violin.svg",
        "Single-cell QC distributions. Set thresholds from your own data, not from a tutorial: mitochondrial cutoffs that suit PBMCs (5&ndash;15%) would discard most cardiomyocytes or hepatocytes, which are legitimately mitochondria-rich.",
        note_=SIM, width=700))
    b.append(code('''
# ---- 3. Filter (ALWAYS look at the distributions first, do not blindly copy thresholds) ----
sc.pp.filter_cells(adata, min_genes=200)     # remove empty/dying droplets
sc.pp.filter_genes(adata, min_cells=3)       # remove genes seen in almost no cells
adata = adata[adata.obs.n_genes_by_counts < 6000, :]   # likely doublets
adata = adata[adata.obs.pct_counts_mt < 15, :]         # dying cells
print(f"After QC: {adata.n_obs} cells x {adata.n_vars} genes")

# ---- 4. Doublet detection ----
sc.pp.scrublet(adata)     # adds obs['doublet_score'] and obs['predicted_doublet']
adata = adata[~adata.obs.predicted_doublet].copy()
print(f"After doublet removal: {adata.n_obs} cells")
''', "python"))
    b.append(out('''
After QC: 7684 cells x 21418 genes
Running Scrublet
    detected doublet rate = 5.8%
    estimated detectable doublet fraction = 51.2%
After doublet removal: 7238 cells
'''))
    b.append(note("<p><b>Mitochondrial percentage thresholds are tissue-dependent.</b> 5% is common for PBMCs, but cardiomyocytes, "
                  "hepatocytes and muscle legitimately have 20&ndash;40% mitochondrial transcripts. Plot the distribution and cut "
                  "at the tail, not at a number you read in a tutorial. For nuclei, mito% should be near zero &mdash; anything "
                  "high indicates cytoplasmic contamination.</p>", "warn"))
    b.append(h3("Normalisation, HVGs, PCA, clustering"))
    b.append(code('''
# ---- 5. Normalise ----
adata.layers["counts"] = adata.X.copy()          # keep raw counts for DE later
sc.pp.normalize_total(adata, target_sum=1e4)     # counts per 10k
sc.pp.log1p(adata)
adata.raw = adata                                # store log-normalised all-gene matrix

# ---- 6. Highly variable genes ----
sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key=None)
sc.pl.highly_variable_genes(adata, save="_hvg.png")
adata = adata[:, adata.var.highly_variable].copy()

# ---- 7. Regress out unwanted variation, scale ----
sc.pp.regress_out(adata, ["total_counts", "pct_counts_mt"])
sc.pp.scale(adata, max_value=10)

# ---- 8. PCA ----
sc.tl.pca(adata, svd_solver="arpack", n_comps=50)
sc.pl.pca_variance_ratio(adata, n_pcs=50, log=True, save="_elbow.png")

# ---- 9. Neighbourhood graph, UMAP, clustering ----
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30)
sc.tl.umap(adata)
sc.tl.leiden(adata, resolution=0.5, key_added="leiden_0.5", flavor="igraph", n_iterations=2)

sc.pl.umap(adata, color=["leiden_0.5", "total_counts", "pct_counts_mt"],
           wspace=0.4, save="_clusters.png")
print(adata.obs.leiden_0.5.value_counts())
''', "python"))
    b.append(out('''
0    1682
1    1204
2     998
3     841
4     722
5     611
6     428
7     319
8     241
9     122
10     70
Name: leiden_0.5, dtype: int64
'''))
    b.append(note("<p><b>Resolution is a knob, not a truth.</b> Higher resolution = more clusters. Try 0.2, 0.5, 1.0 and check "
                  "stability (clustree, or whether markers remain distinct). Clusters are hypotheses about cell states; "
                  "validate them with markers you trust.</p>", "key"))
    b.append(h3("Marker genes and annotation"))
    b.append(code('''
# ---- 10. Marker genes per cluster ----
sc.tl.rank_genes_groups(adata, "leiden_0.5", method="wilcoxon", use_raw=True)
sc.pl.rank_genes_groups(adata, n_genes=20, sharey=False, save="_markers.png")

markers = sc.get.rank_genes_groups_df(adata, group=None)
markers = markers[(markers.pvals_adj < 0.05) & (markers.logfoldchanges > 1)]
markers.to_csv("05_results/cluster_markers.csv", index=False)
print(markers.groupby("group").head(3)[["group","names","logfoldchanges","pvals_adj"]].head(9))
''', "python"))
    b.append(out('''
  group    names  logfoldchanges     pvals_adj
0     0     IL7R          3.2841  1.204000e-88
1     0    CCR7           2.9912  4.410000e-71
2     0    LEF1           2.7014  8.820000e-64
3     1   LYZ             6.1122  0.000000e+00
4     1   CD14            4.8841  2.140000e-201
5     1   S100A8          5.9014  1.020000e-188
6     2   MS4A1           5.4412  0.000000e+00
7     2   CD79A           5.1203  0.000000e+00
8     2   CD79B           4.2214  3.410000e-154
'''))
    b.append(figure("umap_pbmc.svg",
        "The end product of a single-cell analysis: clusters embedded in two dimensions and annotated by marker genes. Remember that UMAP distances and cluster shapes are not quantitatively meaningful &mdash; use it to communicate, not to conclude.",
        note_=SIM, width=560))
    b.append(code('''
# ---- 11. Annotate using canonical markers ----
canonical = {
    "T cells (CD4+)":   ["IL7R", "CCR7", "CD3D", "LEF1"],
    "T cells (CD8+)":   ["CD8A", "CD8B", "GZMK", "CCL5"],
    "NK cells":         ["GNLY", "NKG7", "KLRD1", "NCAM1"],
    "B cells":          ["MS4A1", "CD79A", "CD79B"],
    "Plasma cells":     ["MZB1", "JCHAIN", "XBP1"],
    "CD14+ monocytes":  ["CD14", "LYZ", "S100A8", "S100A9"],
    "CD16+ monocytes":  ["FCGR3A", "MS4A7"],
    "Dendritic cells":  ["FCER1A", "CST3", "CLEC9A"],
    "Platelets":        ["PPBP", "PF4"],
    "Erythrocytes":     ["HBB", "HBA1"],
}
sc.pl.dotplot(adata, canonical, groupby="leiden_0.5", dendrogram=True,
              standard_scale="var", save="_canonical.png")

cluster_names = {
    "0": "CD4+ T", "1": "CD14+ Mono", "2": "B", "3": "CD8+ T", "4": "NK",
    "5": "CD16+ Mono", "6": "DC", "7": "Naive CD4+ T", "8": "Platelet",
    "9": "Plasma", "10": "Erythrocyte",
}
adata.obs["cell_type"] = adata.obs["leiden_0.5"].map(cluster_names).astype("category")
sc.pl.umap(adata, color="cell_type", legend_loc="on data",
           frameon=False, title="Annotated cell types", save="_annotated.png")

adata.write("05_results/sample1_processed.h5ad")
''', "python"))
    b.append(p("Automated annotation is a good cross-check: <code>celltypist</code>, <code>SingleR</code>, "
               "<code>Azimuth</code> (reference mapping) or <code>scANVI</code>. Never trust automated labels blindly &mdash; "
               "confirm with markers and biology."))
    b.append(code('''
import celltypist
from celltypist import models
models.download_models(model="Immune_All_Low.pkl")
pred = celltypist.annotate(adata, model="Immune_All_Low.pkl", majority_voting=True)
adata.obs["celltypist"] = pred.predicted_labels.majority_voting
''', "python"))

    b.append(h2("10.5 The same analysis in Seurat (R)"))
    b.append(code('''
library(Seurat); library(dplyr); library(ggplot2)

counts <- Read10X("04_counts/S1/outs/filtered_feature_bc_matrix/")
so <- CreateSeuratObject(counts, project = "S1", min.cells = 3, min.features = 200)
so[["percent.mt"]] <- PercentageFeatureSet(so, pattern = "^MT-")

VlnPlot(so, features = c("nFeature_RNA","nCount_RNA","percent.mt"), ncol = 3)
so <- subset(so, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 15)

so <- NormalizeData(so) |>
      FindVariableFeatures(nfeatures = 2000) |>
      ScaleData(vars.to.regress = c("nCount_RNA","percent.mt")) |>
      RunPCA(npcs = 50)

ElbowPlot(so, ndims = 50)
so <- FindNeighbors(so, dims = 1:30) |>
      FindClusters(resolution = 0.5) |>
      RunUMAP(dims = 1:30)

DimPlot(so, label = TRUE) + NoLegend()

markers <- FindAllMarkers(so, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
markers |> group_by(cluster) |> slice_max(avg_log2FC, n = 5) |> print(n = 25)

new.ids <- c("CD4+ T","CD14+ Mono","B","CD8+ T","NK","CD16+ Mono","DC","Naive CD4+ T","Platelet")
names(new.ids) <- levels(so)
so <- RenameIdents(so, new.ids)
saveRDS(so, "05_results/S1_seurat.rds")
''', "r"))

    b.append(h2("10.6 Multiple samples: integration"))
    b.append(p("When you combine samples/donors/batches, technical differences make the same cell type form separate clusters. "
               "Integration corrects that while preserving biological differences."))
    b.append(code('''
import scanpy as sc
import scanpy.external as sce

adatas = {s: sc.read_10x_mtx(f"04_counts/{s}/outs/filtered_feature_bc_matrix/") for s in ["S1","S2","S3","S4"]}
adata = sc.concat(adatas, label="sample", index_unique="-")
adata.obs["condition"] = adata.obs["sample"].map({"S1":"ctrl","S2":"ctrl","S3":"trt","S4":"trt"})

# ... standard QC + normalise + HVG (use batch_key="sample" for HVG selection) ...
sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="sample")
sc.tl.pca(adata, n_comps=50)

# Harmony: fast, robust, the usual first choice
sce.pp.harmony_integrate(adata, key="sample")
sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=15)
sc.tl.umap(adata); sc.tl.leiden(adata, resolution=0.5)
sc.pl.umap(adata, color=["sample","condition","leiden"], save="_integrated.png")
''', "python"))
    b.append(table(["Method", "Strength", "Note"], [
        ["Harmony", "Fast, works well, preserves biology", "The default recommendation"],
        ["scVI / scANVI", "Deep generative model, handles complex batches, gives a denoised latent space", "Needs GPU for speed; scANVI uses labels"],
        ["Seurat CCA/RPCA", "Well documented, anchor-based", "RPCA for large or very different datasets"],
        ["BBKNN", "Extremely fast graph correction", "Good for very large atlases"],
        ["scanorama, LIGER", "Alternatives with different assumptions", "Benchmark on your own data"],
    ]))
    b.append(note("<p><b>Do not over-integrate.</b> If your conditions genuinely contain different cell states (e.g. a disease-specific "
                  "population), aggressive integration can merge them away. Always check what the correction did &mdash; "
                  "compare UMAPs before and after, and use benchmarking metrics (scIB: kBET, LISI, ARI).</p>", "warn"))

    b.append(h2("10.7 Differential expression between conditions"))
    b.append(p("Comparing conditions in single-cell data is statistically subtle. Testing every cell as an independent "
               "replicate hugely inflates significance &mdash; cells within a donor are correlated. The current best practice "
               "is <b>pseudobulk</b>: sum counts per cell type per sample, then use DESeq2/edgeR on those."))
    b.append(code('''
import numpy as np, pandas as pd, scanpy as sc

# Build a pseudobulk matrix: sum raw counts per (sample, cell_type)
adata.X = adata.layers["counts"]
pb = []
for (sample, ctype), sub in adata.obs.groupby(["sample", "cell_type"], observed=True):
    if len(sub) < 10:              # skip tiny groups
        continue
    expr = np.asarray(adata[sub.index].X.sum(axis=0)).ravel()
    pb.append(pd.Series(expr, index=adata.var_names, name=f"{sample}_{ctype}"))
pseudobulk = pd.DataFrame(pb).T.astype(int)
pseudobulk.to_csv("05_results/pseudobulk_counts.csv")
print(pseudobulk.iloc[:3, :4])
''', "python"))
    b.append(out('''
        S1_CD4+ T  S1_CD14+ Mono  S2_CD4+ T  S2_CD14+ Mono
IL7R         8412            122       7981            141
LYZ           241          48812        302          51204
MS4A1          88             41         74             55
'''))
    b.append(p("Then run DESeq2 on that matrix exactly as in chapter 9, with cell type as a subset and condition as the contrast."))

    b.append(h2("10.8 Where to go next"))
    b.append(table(["Analysis", "Tools", "Question"], [
        ["Trajectory / pseudotime", "scVelo, Monocle3, PAGA, Palantir, CellRank", "What is the differentiation ordering?"],
        ["RNA velocity", "scVelo (needs spliced/unspliced counts from velocyto or STARsolo)", "Which direction are cells moving?"],
        ["Cell-cell communication", "CellPhoneDB, CellChat, NicheNet, LIANA", "Which ligand-receptor pairs connect cell types?"],
        ["Gene regulatory networks", "SCENIC / pySCENIC", "Which transcription factors drive each state?"],
        ["Copy number from scRNA", "inferCNV, CopyKAT", "Which cells are malignant?"],
        ["Compositional analysis", "scCODA, propeller, milo", "Did cell-type proportions really change?"],
        ["Spatial transcriptomics", "Squidpy, Seurat spatial, cell2location", "Where are these cells in the tissue?"],
        ["Multi-omics", "MuData, Seurat WNN, MOFA+", "Combine RNA + ATAC + protein"],
    ]))
    b.append(note("<p><b>Reality check on cluster counts.</b> A UMAP is a 2-D cartoon of a 30-dimensional space. Distances "
                  "between clusters in a UMAP are not meaningful, and neither are the exact shapes. Use it to communicate, "
                  "not to conclude.</p>", "key"))
    return write_page("scrnaseq.html", "10. Single-cell RNA-seq", "".join(b))


if __name__ == "__main__":
    for f in (rnaseq, scrnaseq):
        print("wrote", f())
