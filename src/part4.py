"""Chapters 11-15: epigenomics, methylation, metagenomics, long reads, assembly."""
from engine import *


def epigenomics():
    b = [h1("11. ChIP-seq, ATAC-seq &amp; CUT&amp;RUN",
            "Finding where proteins bind and where chromatin is open: peak calling, controls, signal tracks and motifs.")]

    b.append(h2("11.1 The assays compared"))
    b.append(table(["Assay", "Measures", "Input cells", "Control needed", "Signal shape"], [
        ["<b>ChIP-seq (TF)</b>", "Where a transcription factor binds", "10&ndash;20 M", "Input chromatin or IgG", "Sharp peaks (~200&ndash;500 bp)"],
        ["<b>ChIP-seq (histone)</b>", "Histone modification distribution", "10&ndash;20 M", "Input", "Sharp (H3K4me3, H3K27ac) or broad (H3K27me3, H3K9me3, H3K36me3)"],
        ["<b>ATAC-seq</b>", "Open/accessible chromatin", "500&ndash;50,000", "None strictly; a genomic DNA control helps", "Sharp peaks at regulatory elements"],
        ["<b>CUT&amp;RUN</b>", "Protein-DNA binding, targeted nuclease", "100&ndash;500,000", "IgG control", "Very sharp, very low background"],
        ["<b>CUT&amp;Tag</b>", "Same, with Tn5 tagmentation", "as few as 60", "IgG", "Sharp, low depth needed (3&ndash;8 M reads)"],
        ["<b>DNase-seq / MNase-seq</b>", "Accessibility / nucleosome positions", "millions", "Naked DNA", "Footprints / nucleosome arrays"],
    ]))
    b.append(note("<p><b>The control is not optional for ChIP-seq.</b> Chromatin fragmentation is not uniform: open chromatin "
                  "shears more, and some regions pile up reads regardless of the antibody. Without an input control you will "
                  "call hundreds of false peaks at these 'hyper-ChIPable' regions.</p>", "key"))

    b.append(figure("chip_input.svg",
        "Chromatin does not fragment uniformly, so some regions accumulate reads regardless of the antibody. Comparing ChIP against a matched input control is what separates true binding sites from these hyper-ChIPable artefacts.",
        note_="Schematic."))
    b.append(h2("11.2 The pipeline"))
    b.append(flow("ChIP/ATAC analysis workflow", [
        ("QC + trim", "fastp; Nextera adapters for ATAC/CUT&amp;Tag"),
        ("Align", "Bowtie2 end-to-end, -X 2000 for ATAC"),
        ("Filter", "remove duplicates, mitochondrial reads, low MAPQ, blacklist regions"),
        ("(ATAC) Tn5 shift", "+4 on the plus strand, -5 on the minus strand"),
        ("QC metrics", "FRiP, TSS enrichment, fragment size distribution, cross-correlation"),
        ("Peak calling", "MACS3 narrow or broad, with control"),
        ("Signal tracks", "bamCoverage &rarr; bigWig, CPM/RPGC normalised"),
        ("Downstream", "annotation, differential binding, motifs, heatmaps"),
    ]))

    b.append(note("<p>If your pipeline uses Trimmomatic rather than fastp, remember to point ILLUMINACLIP at the "
                  "<b>Nextera</b> adapter file, not TruSeq &mdash; ATAC-seq and CUT&amp;Tag libraries are made with Tn5:<br>"
                  "<code>ILLUMINACLIP:NexteraPE-PE.fa:2:30:10:2:True</code></p>", "tip"))

    b.append(h2("11.3 Alignment and filtering"))
    b.append(code('''
SAMPLE=H3K27ac_rep1
bowtie2 -x refs/GRCh38 -1 trim/${SAMPLE}_R1.fq.gz -2 trim/${SAMPLE}_R2.fq.gz \\
  --very-sensitive -X 2000 --no-mixed --no-discordant -p 16 \\
  2> logs/${SAMPLE}.bt2.log \\
| samtools sort -@ 4 -o bam/${SAMPLE}.raw.bam -
samtools index bam/${SAMPLE}.raw.bam

# Mark and remove duplicates
gatk MarkDuplicates -I bam/${SAMPLE}.raw.bam -O bam/${SAMPLE}.md.bam \\
  -M qc/${SAMPLE}.dup.txt --REMOVE_DUPLICATES true
samtools index bam/${SAMPLE}.md.bam

# Remove chrM, unplaced contigs, low MAPQ, non-primary alignments
samtools view -b -q 30 -F 1804 -f 2 bam/${SAMPLE}.md.bam \\
  $(seq 1 22 | sed 's/^/chr/') chrX chrY \\
  > bam/${SAMPLE}.filt.bam
samtools index bam/${SAMPLE}.filt.bam

# Remove ENCODE blacklist regions (essential - these produce artefact peaks everywhere)
bedtools intersect -v -abam bam/${SAMPLE}.filt.bam -b refs/hg38-blacklist.v2.bed \\
  > bam/${SAMPLE}.final.bam
samtools index bam/${SAMPLE}.final.bam

# How much was mitochondrial? (ATAC often loses 20-50% here)
samtools idxstats bam/${SAMPLE}.md.bam | awk '{t+=$3} $1=="chrM"{m=$3} END{printf "chrM: %.1f%%\\n", 100*m/t}'
''', "bash"))
    b.append(out('''
-F 1804 removes: unmapped, mate unmapped, not primary, failed QC, duplicate
chrM: 31.4%
'''))
    b.append(h3("The ATAC Tn5 shift"))
    b.append(p("Tn5 inserts two adapters 9 bp apart, so the true cut site is offset. Correct it before footprinting or "
               "base-resolution work (peak calling is fairly insensitive to it)."))
    b.append(code('''
alignmentSieve --bam bam/ATAC.final.bam --ATACshift \\
  --numberOfProcessors 8 -o bam/ATAC.shifted.bam
samtools sort -@4 -o bam/ATAC.shifted.sorted.bam bam/ATAC.shifted.bam
samtools index bam/ATAC.shifted.sorted.bam
''', "bash"))

    b.append(h2("11.4 Assay-specific QC"))
    b.append(code('''
# Fragment size distribution - the ATAC fingerprint
deeptools bamPEFragmentSize -b bam/ATAC.final.bam \\
  --histogram qc/ATAC_fragsize.png --maxFragmentLength 1000 -T "ATAC fragment sizes"

# TSS enrichment - the best single ATAC quality metric
computeMatrix reference-point -S bw/ATAC.bw -R refs/tss.bed \\
  --referencePoint TSS -a 2000 -b 2000 --skipZeros -o mat_tss.gz -p 8
plotHeatmap -m mat_tss.gz -out qc/ATAC_tss_heatmap.png --colorMap Blues
plotProfile -m mat_tss.gz -out qc/ATAC_tss_profile.png

# Cross-correlation (ChIP): NSC and RSC quality scores
Rscript run_spp.R -c=bam/ChIP.final.bam -i=bam/Input.final.bam -savp -out=qc/ChIP_spp.txt

# Replicate correlation
multiBigwigSummary bins -b bw/*.bw -o qc/summary.npz -p 8
plotCorrelation -in qc/summary.npz --corMethod spearman --whatToPlot heatmap \\
  --plotNumbers -o qc/replicate_correlation.png
''', "bash"))
    b.append(out('''
Fragment size distribution (healthy ATAC):
  ~50-100 bp   nucleosome-free  <-- strong peak, this is your signal
  ~180-250 bp  mononucleosome   <-- clear second peak
  ~350-450 bp  dinucleosome     <-- visible third peak
  Clear ~10.5 bp periodicity within peaks (DNA helical pitch)
'''))
    b.append(figure("atac_fragments.svg",
        "The ATAC-seq fragment size histogram is an instant pass/fail check. A successful experiment shows a large nucleosome-free peak below ~100 bp followed by a decaying nucleosome ladder at roughly 200 bp intervals.",
        note_=SIM, width=600))
    b.append(table(["Metric", "Good", "Meaning"], [
        ["FRiP (fraction of reads in peaks)", "&gt;0.3 ATAC, &gt;0.01&ndash;0.05 TF ChIP, &gt;0.2 CUT&amp;RUN", "Signal-to-noise"],
        ["TSS enrichment score", "&gt;7 (ENCODE ideal &gt;10) for ATAC", "The strongest ATAC quality indicator"],
        ["NSC / RSC (ChIP)", "NSC &gt;1.05, RSC &gt;0.8", "Cross-correlation-based enrichment"],
        ["chrM fraction (ATAC)", "&lt;20% (Omni-ATAC gets &lt;5%)", "Mitochondrial contamination wastes reads"],
        ["Duplicate rate", "&lt;30%", "Library complexity"],
        ["Fragment periodicity", "Visible nucleosome ladder", "Successful transposition"],
        ["Replicate Spearman", "&gt;0.8 on peak signal", "Reproducibility"],
    ]))

    b.append(figure("tss_enrichment.svg",
        "TSS enrichment is the single most useful ATAC quality metric. Accessible chromatin concentrates sharply at transcription start sites; a flat profile means the transposition or the nuclei preparation failed.",
        note_=SIM, width=560))
    b.append(h2("11.5 Peak calling with MACS3"))
    b.append(code('''
# --- Sharp peaks: TF ChIP-seq with input control ---
macs3 callpeak \\
  -t bam/CTCF_ChIP.final.bam \\
  -c bam/Input.final.bam \\
  -f BAMPE -g hs \\
  -n CTCF --outdir peaks/ \\
  -q 0.05 --keep-dup all

# --- Broad marks: H3K27me3, H3K9me3, H3K36me3 ---
macs3 callpeak -t bam/H3K27me3.final.bam -c bam/Input.final.bam \\
  -f BAMPE -g hs -n H3K27me3 --outdir peaks/ \\
  --broad --broad-cutoff 0.1

# --- ATAC-seq (no control; model the cut sites, not fragments) ---
macs3 callpeak -t bam/ATAC.shifted.sorted.bam \\
  -f BAMPE -g hs -n ATAC --outdir peaks/ \\
  -q 0.01 --nomodel --shift -75 --extsize 150 --keep-dup all

wc -l peaks/*.narrowPeak
head -3 peaks/CTCF_peaks.narrowPeak
''', "bash"))
    b.append(details("Flag meanings", kv([
        ("-t / -c", "Treatment and control BAM."),
        ("-f BAMPE", "Use the real fragment from paired ends (better than modelling)."),
        ("-g hs", "Effective genome size: hs=2.7e9, mm=1.87e9, ce=9e7, dm=1.2e8, or a number."),
        ("-q 0.05", "FDR cutoff."),
        ("--broad", "Merge nearby enriched regions into broad domains; produces .broadPeak + .gappedPeak."),
        ("--nomodel --shift -75 --extsize 150", "Skip fragment modelling and centre a 150 bp window on each cut site &mdash; the classic ATAC setting."),
        ("--keep-dup all", "Use if you already removed duplicates yourself (otherwise MACS removes them again)."),
    ])))
    b.append(out('''
   42817 peaks/ATAC_peaks.narrowPeak
   38104 peaks/CTCF_peaks.narrowPeak
   12488 peaks/H3K27me3_peaks.broadPeak

chr1  778329  779102  CTCF_peak_1  412  .  12.41883  45.21004  41.20114  388
chr1  827441  828015  CTCF_peak_2  289  .   9.88210  32.14092  28.90112  301
chr1  904118  904890  CTCF_peak_3  671  .  18.20411  71.88203  67.41029  402
'''))
    b.append(table(["narrowPeak column", "Content"], [
        ["1&ndash;3", "chrom, start, end"],
        ["4", "peak name"],
        ["5", "integer score (int(-10*log10 qvalue))"],
        ["6", "strand (.)"],
        ["7", "fold enrichment over control"],
        ["8", "-log10(p-value)"],
        ["9", "-log10(q-value)"],
        ["10", "summit position, relative to peak start (narrowPeak only)"],
    ]))
    b.append(h3("Reproducible peaks: IDR"))
    b.append(p("A single replicate's peak list contains noise. The ENCODE standard is <b>IDR</b> (Irreproducible Discovery Rate), "
               "which keeps peaks that are consistently ranked across replicates."))
    b.append(code('''
# Call peaks per replicate with a relaxed threshold first
macs3 callpeak -t rep1.bam -c input.bam -f BAMPE -g hs -n rep1 -p 1e-3 --outdir idr/
macs3 callpeak -t rep2.bam -c input.bam -f BAMPE -g hs -n rep2 -p 1e-3 --outdir idr/

sort -k8,8nr idr/rep1_peaks.narrowPeak > idr/rep1.sorted
sort -k8,8nr idr/rep2_peaks.narrowPeak > idr/rep2.sorted

idr --samples idr/rep1.sorted idr/rep2.sorted \\
    --input-file-type narrowPeak --rank p.value \\
    --output-file idr/CTCF_idr.txt --plot --log-output-file idr/CTCF_idr.log

# Keep peaks with IDR < 0.05  (column 5 >= 540 in the scaled score)
awk '$5 >= 540' idr/CTCF_idr.txt | wc -l
''', "bash"))
    b.append(out('''
Initial parameter values: [0.10 1.00 0.20 0.50]
Number of reported peaks - 31204/38104 (81.9%)
31204
'''))

    b.append(h2("11.6 Signal tracks and visualisation"))
    b.append(code('''
# Normalised bigWig for genome browsers
bamCoverage -b bam/ATAC.final.bam -o bw/ATAC.bw \\
  --binSize 10 --normalizeUsing RPGC --effectiveGenomeSize 2913022398 \\
  --extendReads --ignoreForNormalization chrX chrM -p 16

# ChIP vs input ratio track
bamCompare -b1 bam/ChIP.final.bam -b2 bam/Input.final.bam -o bw/ChIP_log2ratio.bw \\
  --operation log2 --binSize 20 --normalizeUsing CPM -p 16

# Heatmap over peak regions
computeMatrix reference-point -S bw/H3K27ac.bw bw/H3K4me3.bw bw/ATAC.bw \\
  -R peaks/ATAC_peaks.narrowPeak --referencePoint center \\
  -a 3000 -b 3000 --skipZeros -o matrix_peaks.gz -p 16
plotHeatmap -m matrix_peaks.gz -out figs/peak_heatmap.png \\
  --colorMap Reds Blues Greens --sortUsing mean \\
  --samplesLabel "H3K27ac" "H3K4me3" "ATAC" --heatmapHeight 12
''', "bash"))
    b.append(kv([
        ("RPKM / CPM", "Simple depth normalisation."),
        ("RPGC (1&times; coverage)", "Scales so mean genome coverage is 1&times; &mdash; best for comparing samples."),
        ("BPM", "Like TPM, for bins."),
        ("--extendReads", "Extend single-end reads to the fragment length; automatic for paired-end."),
    ]))

    b.append(h2("11.7 Peak annotation and motifs"))
    b.append(code('''
# HOMER: annotate peaks + find enriched motifs in one toolkit
annotatePeaks.pl peaks/CTCF_peaks.narrowPeak hg38 \\
  -annStats qc/CTCF_annstats.txt > peaks/CTCF_annotated.txt

findMotifsGenome.pl peaks/CTCF_peaks.narrowPeak hg38 motifs/CTCF/ \\
  -size 200 -p 8 -mask

# MEME-ChIP alternative
bedtools getfasta -fi refs/GRCh38.fa -bed peaks/CTCF_summits_200bp.bed -fo peaks/CTCF.fa
meme-chip -oc motifs/memechip -meme-nmotifs 5 -dna peaks/CTCF.fa
''', "bash"))
    b.append(out('''
Annotation      Number of peaks  Total size (bp)  Log2 Enrichment
Promoter-TSS             6104          2.1e+07           2.412
Intron                  15882          9.8e+08          -0.221
Intergenic              12417          1.2e+09          -0.882
Exon                     2841          1.1e+08           0.412

HOMER Known Motif Enrichment (top 3)
Motif        P-value     % of Targets  % of Background  Fold
CTCF         1e-4821     68.42%         2.11%           32.4
BORIS        1e-3914     61.20%         2.88%           21.3
CTCFL        1e-2011     44.11%         3.02%           14.6
'''))
    b.append(p("A TF ChIP-seq experiment that does not recover the TF's own known motif as the top hit has probably failed "
               "&mdash; check the antibody, the control and the peak set before interpreting anything."))
    b.append(code('''
# ChIPseeker in R - annotation plots and GO of peak-associated genes
library(ChIPseeker); library(TxDb.Hsapiens.UCSC.hg38.knownGene); library(clusterProfiler)
txdb  <- TxDb.Hsapiens.UCSC.hg38.knownGene
peaks <- readPeakFile("peaks/CTCF_peaks.narrowPeak")
anno  <- annotatePeak(peaks, tssRegion = c(-3000, 3000), TxDb = txdb, annoDb = "org.Hs.eg.db")
plotAnnoPie(anno); plotDistToTSS(anno)
ego <- enrichGO(unique(as.data.frame(anno)$geneId), OrgDb = "org.Hs.eg.db",
                keyType = "ENTREZID", ont = "BP")
''', "r"))

    b.append(h2("11.8 Differential binding / accessibility"))
    b.append(code('''
# Build a consensus peak set, then count reads per peak per sample
cat peaks/*_peaks.narrowPeak | sort -k1,1 -k2,2n | bedtools merge -i - > peaks/consensus.bed
awk 'BEGIN{OFS="\\t"}{print $1,$2,$3,"peak_"NR,".","."}' peaks/consensus.bed > peaks/consensus.saf.bed

featureCounts -T 8 -p --countReadPairs -F SAF \\
  -a <(awk 'BEGIN{OFS="\\t";print "GeneID","Chr","Start","End","Strand"}
            {print "peak_"NR,$1,$2+1,$3,"."}' peaks/consensus.bed) \\
  -o counts/peak_counts.txt bam/*.final.bam
''', "bash"))
    b.append(p("Then feed <code>peak_counts.txt</code> to DESeq2 exactly as in chapter 9 &mdash; peaks behave like genes. "
               "Dedicated alternatives: <code>DiffBind</code> (R, wraps DESeq2/edgeR for ChIP), <code>csaw</code> (window-based, "
               "good for broad marks), and <code>THOR</code>."))
    b.append(note("<p><b>Normalisation warning.</b> If your treatment globally changes chromatin (e.g. a HDAC inhibitor), "
                  "standard library-size normalisation will hide it, because it assumes most regions are unchanged. "
                  "Use spike-in normalisation (add a fixed amount of Drosophila chromatin) for global-change experiments.</p>", "warn"))
    return write_page("epigenomics.html", "11. ChIP / ATAC", "".join(b))


def methylation():
    b = [h1("12. DNA methylation",
            "Bisulfite sequencing, Bismark alignment, methylation calling and differentially methylated regions.")]

    b.append(h2("12.1 The biology and the trick"))
    b.append(p("DNA methylation (5-methylcytosine) at CpG dinucleotides regulates gene expression, imprinting, X-inactivation "
               "and is heavily disrupted in cancer and ageing. Sequencing cannot see a methyl group directly, so "
               "<b>bisulfite treatment</b> converts unmethylated cytosine to uracil (read as thymine), while methylated cytosine "
               "is protected and stays C. Methylation therefore becomes a C/T difference you can read."))
    b.append(code('''
Original DNA:      5'- A C G T A C G T m-C G A -3'      (m-C = methylated)
After bisulfite:   5'- A U G T A U G T   C G A -3'
After PCR/read:    5'- A T G T A T G T   C G A -3'

Read a C at a CpG  ->  that molecule was METHYLATED
Read a T at a CpG  ->  that molecule was UNMETHYLATED
Methylation level  =  C / (C + T)   per site, per strand
''', "text", "the bisulfite logic"))
    b.append(note("<p>Bisulfite conversion destroys most sequence complexity (three-base genome), so mapping is harder and "
                  "you need ~2&times; the depth of a normal WGS experiment. It is also harsh chemistry that fragments DNA. "
                  "<b>Enzymatic methyl-seq (EM-seq)</b> achieves the same conversion enzymatically with less damage and is now "
                  "often preferred. Nanopore and PacBio detect 5mC natively with no conversion at all.</p>", "note"))

    b.append(figure("bisulfite.svg",
        "Bisulfite treatment converts unmethylated cytosine to uracil, which is read as thymine, while methylated cytosine is protected. Methylation therefore becomes a C/T difference that ordinary sequencing can measure.",
        note_="Schematic."))
    b.append(h2("12.2 Choosing a method"))
    b.append(table(["Method", "Coverage of CpGs", "Cost", "Best for"], [
        ["<b>WGBS</b>", "~28 M CpGs (all)", "High (30&times; needed)", "Discovery, non-model organisms, complete maps"],
        ["<b>EM-seq</b>", "All, better uniformity", "High", "Same as WGBS but higher quality; now the default choice"],
        ["<b>RRBS</b>", "~1&ndash;3 M CpGs (CpG islands)", "Low", "Large cohorts, promoter-focused, cheap screening"],
        ["<b>Targeted / capture</b>", "Panel-defined", "Low&ndash;medium", "Clinical panels, specific loci"],
        ["<b>Arrays (EPIC v2)</b>", "~935k CpGs", "Very low", "Epidemiology, clocks, huge cohorts (not sequencing, but dominant in the field)"],
        ["<b>Nanopore / PacBio</b>", "All, plus phasing", "Medium", "Long-range haplotype methylation, imprinting, repeats"],
    ]))

    b.append(h2("12.3 Bismark workflow"))
    b.append(flow("WGBS/RRBS analysis with Bismark", [
        ("QC + trim", "Trim Galore; RRBS needs --rrbs to handle the MspI fill-in"),
        ("Prepare bisulfite genome", "bismark_genome_preparation &mdash; makes C&rarr;T and G&rarr;A converted indexes"),
        ("Align", "bismark &mdash; maps to all four converted strands"),
        ("Deduplicate", "deduplicate_bismark (skip for RRBS!)"),
        ("Extract methylation calls", "bismark_methylation_extractor &rarr; per-cytosine coverage files"),
        ("QC report", "bismark2report / bismark2summary; check conversion efficiency"),
        ("Differential methylation", "methylKit, DSS or metilene &rarr; DMCs and DMRs"),
        ("Annotate &amp; interpret", "CpG islands, promoters, enhancers, gene overlap"),
    ]))
    b.append(code('''
# 1. Trim (bisulfite libraries need extra end-trimming to remove fill-in bias)
trim_galore --paired --fastqc --clip_R1 10 --clip_R2 10 \\
  --three_prime_clip_R1 10 --three_prime_clip_R2 10 \\
  -o trim/ raw/S1_R1.fastq.gz raw/S1_R2.fastq.gz

# 2. Prepare the bisulfite genome (once)
bismark_genome_preparation --bowtie2 --parallel 8 refs/genome/

# 3. Align
bismark --genome refs/genome/ \\
  -1 trim/S1_R1_val_1.fq.gz -2 trim/S1_R2_val_2.fq.gz \\
  --bowtie2 -p 4 --multicore 4 -o bam/ --temp_dir /tmp

# 4. Deduplicate (WGBS only - NEVER for RRBS, where all reads share MspI start sites)
deduplicate_bismark --bam --paired bam/S1_R1_val_1_bismark_bt2_pe.bam

# 5. Extract methylation
bismark_methylation_extractor --paired-end --comprehensive --merge_non_CpG \\
  --bedGraph --cytosine_report --genome_folder refs/genome/ \\
  --gzip --multicore 8 -o meth/ bam/S1_..._pe.deduplicated.bam

# 6. Reports
bismark2report --dir meth/
bismark2summary
''', "bash"))
    b.append(out('''
Final Alignment report
======================
Sequence pairs analysed in total:            42104881
Number of paired-end alignments with a unique best hit:  30112448
Mapping efficiency:  71.5%
Sequence pairs with no alignments under any condition:   7412009
Sequence pairs did not map uniquely:                     4580424

Cytosine methylation:
C methylated in CpG context:    78.4%
C methylated in CHG context:     0.6%
C methylated in CHH context:     0.5%
C methylated in Unknown context: 1.2%
'''))
    b.append(note("<p><b>Read the CHH number first.</b> In mammals, non-CpG methylation is nearly absent (except in neurons and "
                  "stem cells), so the CHH figure is effectively your <b>bisulfite non-conversion rate</b>. It should be "
                  "&lt;1&ndash;2%. If CHH is 5%, conversion failed and every methylation value you compute is inflated. "
                  "Adding an unmethylated lambda-phage spike-in lets you measure this directly.</p>", "key"))
    b.append(p("Mapping efficiency of 60&ndash;80% is normal for bisulfite data &mdash; much lower than the &gt;95% you expect "
               "from standard WGS, because of the reduced complexity."))

    b.append(h2("12.4 The output files"))
    b.append(code('''
# .bedGraph.gz - percentage methylation per cytosine
chr1    10468   10469   75.000000
chr1    10470   10471   80.000000
chr1    10483   10484   66.666667

# .cov.gz - the format methylKit/DSS want
chr1    10469   10469   75.000000   6   2
chr1    10471   10471   80.000000   8   2
chr1    10484   10484   66.666667   4   2
# columns: chrom  start  end  %meth  count_methylated  count_unmethylated

# CpG_report.txt.gz - every cytosine in the genome, both strands
chr1    10469   +   6   2   CG   CGG
chr1    10470   -   5   1   CG   CGA
''', "text", "Bismark outputs"))

    b.append(figure("methylation_bimodal.svg",
        "Genome-wide CpG methylation is strongly bimodal: most sites are either almost fully methylated or almost fully unmethylated. Intermediate values usually indicate a mixture of cell types or allele-specific methylation.",
        note_=SIM, width=580))
    b.append(h2("12.5 Differential methylation with methylKit"))
    b.append(code('''
library(methylKit)

file.list <- list("meth/C1.cov.gz","meth/C2.cov.gz","meth/C3.cov.gz",
                  "meth/T1.cov.gz","meth/T2.cov.gz","meth/T3.cov.gz")

myobj <- methRead(file.list,
                  sample.id = list("C1","C2","C3","T1","T2","T3"),
                  assembly  = "hg38",
                  treatment = c(0,0,0,1,1,1),
                  pipeline  = "bismarkCoverage",
                  mincov    = 10)

## QC
getMethylationStats(myobj[[1]], plot = TRUE, both.strands = FALSE)
getCoverageStats(myobj[[1]], plot = TRUE)

## Filter extremes: too-low coverage is noise, too-high is PCR/repeat artefact
filtered <- filterByCoverage(myobj, lo.count = 10, lo.perc = NULL,
                             hi.count = NULL, hi.perc = 99.9)
normed   <- normalizeCoverage(filtered, method = "median")

## Merge to CpGs covered in ALL samples
meth <- unite(normed, destrand = TRUE)
cat("CpGs analysed:", nrow(meth), "\\n")

## Sample relationships
getCorrelation(meth, plot = TRUE)
clusterSamples(meth, dist = "correlation", method = "ward", plot = TRUE)
PCASamples(meth)

## Differentially methylated cytosines (DMCs)
myDiff <- calculateDiffMeth(meth, mc.cores = 8)
dmc <- getMethylDiff(myDiff, difference = 25, qvalue = 0.01)
cat("Significant DMCs:", nrow(dmc), "\\n")
head(getData(dmc), 4)

## Region-level (tiling) analysis - usually more robust than single CpGs
tiles <- tileMethylCounts(normed, win.size = 1000, step.size = 1000, cov.bases = 10)
methT <- unite(tiles, destrand = FALSE)
diffT <- calculateDiffMeth(methT, mc.cores = 8)
dmr   <- getMethylDiff(diffT, difference = 20, qvalue = 0.01)
write.csv(getData(dmr), "results/DMRs.csv", row.names = FALSE)
''', "r"))
    b.append(out('''
CpGs analysed: 18412094
Significant DMCs: 42817

    chr    start      end strand      pvalue      qvalue  meth.diff
1  chr1  1041882  1041882      *  2.1400e-12  8.4100e-10   -38.4128
2  chr1  2288104  2288104      *  4.8800e-11  1.2200e-08    41.2004
3  chr2   441209   441209      *  9.1200e-10  1.8800e-07   -33.8811
4  chr3 10248817 10248817      *  1.4400e-09  2.4100e-07    29.4102
'''))
    b.append(p("<code>meth.diff</code> is the percentage-point difference (treatment minus control). Negative = hypomethylated "
               "in treatment. A difference of 25 percentage points with q &lt; 0.01 is a common, reasonably strict threshold."))
    b.append(code('''
# DSS - a strong alternative using a beta-binomial model, better for few replicates
library(DSS)
BSobj    <- makeBSseqData(list(dat1,dat2,dat3,dat4), c("C1","C2","T1","T2"))
dmlTest  <- DMLtest(BSobj, group1 = c("C1","C2"), group2 = c("T1","T2"), smoothing = TRUE)
dmls     <- callDML(dmlTest, p.threshold = 0.001)
dmrs     <- callDMR(dmlTest, p.threshold = 0.01, minlen = 100, minCG = 5, delta = 0.2)
head(dmrs)
''', "r"))

    b.append(h2("12.6 Annotating DMRs"))
    b.append(code('''
# Where do the DMRs fall relative to genes and CpG islands?
awk 'NR>1{print $1"\\t"$2"\\t"$3}' results/DMRs.csv | tr -d '"' | sort -k1,1 -k2,2n > dmr.bed

bedtools intersect -a dmr.bed -b refs/cpgIslands.bed -wa -u | wc -l
bedtools intersect -a dmr.bed -b refs/promoters_2kb.bed -wa -wb | cut -f1-3,7 | head
bedtools closest -a dmr.bed -b refs/tss.sorted.bed -d | awk '$NF < 5000' | wc -l
''', "bash"))
    b.append(out('''
1842      # DMRs overlapping CpG islands
chr1  1041500  1042100  PRDM16
chr2   441000   441800  ID2
chr3 10248500 10249200  ATP2B2
2914      # DMRs within 5 kb of a TSS
'''))
    b.append(ul([
        "<b>Promoter CpG island hypermethylation</b> usually silences the gene &mdash; the classic tumour-suppressor mechanism.",
        "<b>Gene body methylation</b> often correlates <i>positively</i> with expression &mdash; do not assume 'methylation = off'.",
        "<b>Global hypomethylation</b> with focal hypermethylation is the signature cancer methylome.",
        "<b>Always cross-check with expression data</b> if you have it. Methylation change without expression change may be passenger.",
    ]))

    b.append(h2("12.7 Methylation from long reads (no bisulfite)"))
    b.append(code('''
# Nanopore: Dorado basecalls 5mC/5hmC directly into MM/ML BAM tags
dorado basecaller sup,5mCG_5hmCG pod5_dir/ --reference refs/GRCh38.fa > calls.bam
samtools sort -@8 -o calls.sorted.bam calls.bam && samtools index calls.sorted.bam

# Summarise per-site methylation
modkit pileup calls.sorted.bam methyl.bed --ref refs/GRCh38.fa --preset traditional

# Haplotype-resolved methylation (imprinting!) after phasing with whatshap
modkit pileup calls.sorted.bam methyl_hp.bed --partition-tag HP --ref refs/GRCh38.fa
''', "bash"))
    b.append(out('''
chr1  10468  10469  m  32  +  10468  10469  255,0,0  32  78.12  25  7  0  1  0  0
# columns: chrom start end mod_code score strand ... Nvalid %modified Nmod Ncanonical ...
'''))
    b.append(note("<p>The killer feature of long-read methylation is <b>phasing</b>: because a single read spans many CpGs and "
                  "many SNPs, you can assign methylation to maternal vs paternal haplotypes. That makes imprinting disorders, "
                  "allele-specific methylation and repeat-expansion methylation directly observable &mdash; impossible with "
                  "short-read bisulfite data.</p>", "tip"))
    return write_page("methylation.html", "12. Methylation", "".join(b))


def metagenomics():
    b = [h1("13. Metagenomics &amp; microbiome",
            "16S amplicon and shotgun metagenomics: who is there, what are they doing, and how to compare communities.")]

    b.append(h2("13.1 Two very different approaches"))
    b.append(table(["", "16S/ITS amplicon", "Shotgun metagenomics"], [
        ["What is sequenced", "One marker gene (16S rRNA for bacteria, ITS for fungi)", "All DNA in the sample"],
        ["Resolution", "Genus, sometimes species", "Species/strain, plus genes"],
        ["Function", "Only predicted (PICRUSt2)", "Directly measured"],
        ["Host DNA", "Excluded by primers", "Can dominate (&gt;90% in tissue) &mdash; must be removed"],
        ["Cost per sample", "Low (~$20&ndash;50)", "High (~$100&ndash;500)"],
        ["Depth needed", "20&ndash;50 k reads", "5&ndash;20 Gbp"],
        ["Viruses/plasmids", "Invisible", "Detectable"],
        ["Best for", "Large cohorts, community structure screening", "Mechanism, strain tracking, novel genomes"],
    ]))
    b.append(note("<p><b>Controls are non-negotiable in microbiome work.</b> Include a negative extraction control (kit reagents "
                  "carry their own bacteria &mdash; the 'kitome') and a mock community of known composition. Low-biomass samples "
                  "(skin, lung, tissue, blood) are especially vulnerable to contamination, and many published low-biomass results "
                  "are contamination.</p>", "warn"))

    b.append(h2("13.2 16S amplicon analysis (QIIME 2 / DADA2)"))
    b.append(flow("16S workflow with ASVs", [
        ("Demultiplexed FASTQ per sample", "know which primer pair / region (V3-V4, V4, V1-V3)"),
        ("Remove primers", "cutadapt &mdash; leaving primers in corrupts ASV inference"),
        ("Quality profile inspection", "decide truncation lengths from the plots"),
        ("DADA2 denoising", "error model &rarr; exact amplicon sequence variants (ASVs), not 97% OTUs"),
        ("Merge pairs + remove chimeras", "chimeras are PCR artefacts, typically 5-20% of reads"),
        ("Assign taxonomy", "SILVA / GTDB / Greengenes2 classifier"),
        ("Build phylogeny", "for UniFrac distances"),
        ("Diversity + statistics", "alpha, beta, differential abundance"),
    ]))
    b.append(code('''
# --- QIIME 2 ---
qiime tools import --type 'SampleData[PairedEndSequencesWithQuality]' \\
  --input-path manifest.tsv --output-path demux.qza \\
  --input-format PairedEndFastqManifestPhred33V2

qiime cutadapt trim-paired --i-demultiplexed-sequences demux.qza \\
  --p-front-f CCTACGGGNGGCWGCAG --p-front-r GACTACHVGGGTATCTAATCC \\
  --o-trimmed-sequences trimmed.qza

qiime demux summarize --i-data trimmed.qza --o-visualization qual.qzv   # LOOK at this

qiime dada2 denoise-paired --i-demultiplexed-seqs trimmed.qza \\
  --p-trunc-len-f 270 --p-trunc-len-r 220 \\
  --p-trim-left-f 0 --p-trim-left-r 0 --p-n-threads 16 \\
  --o-table table.qza --o-representative-sequences rep-seqs.qza \\
  --o-denoising-stats stats.qza

qiime feature-classifier classify-sklearn \\
  --i-classifier silva-138-99-nb-classifier.qza \\
  --i-reads rep-seqs.qza --o-classification taxonomy.qza

qiime taxa barplot --i-table table.qza --i-taxonomy taxonomy.qza \\
  --m-metadata-file metadata.tsv --o-visualization taxa-bar.qzv

qiime diversity core-metrics-phylogenetic --i-phylogeny rooted-tree.qza \\
  --i-table table.qza --p-sampling-depth 10000 \\
  --m-metadata-file metadata.tsv --output-dir core-metrics/
''', "bash"))
    b.append(out('''
DADA2 denoising stats
sample-id  input   filtered  denoised  merged  non-chimeric  %retained
S01        48211   41204     40882     36114   33201         68.9%
S02        52104   45881     45402     41208   38914         74.7%
S03        39112   33204     32881     28104   26012         66.5%
'''))
    b.append(note("<p><b>Truncation length is the key DADA2 decision.</b> Truncate where quality drops, but you must leave "
                  "enough overlap for the pairs to merge (&ge;20 bp plus the biological length). For V3-V4 (~460 bp) with "
                  "2&times;300 reads, 270/220 works. If your merged percentage collapses, your truncation was too aggressive.</p>", "tip"))
    b.append(code('''
# --- Or pure R with DADA2 ---
library(dada2)
fnFs <- sort(list.files("raw", pattern="_R1.fastq.gz", full.names=TRUE))
fnRs <- sort(list.files("raw", pattern="_R2.fastq.gz", full.names=TRUE))
plotQualityProfile(fnFs[1:2])

filtFs <- file.path("filtered", basename(fnFs)); filtRs <- file.path("filtered", basename(fnRs))
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen=c(270,220),
                     maxN=0, maxEE=c(2,2), truncQ=2, rm.phix=TRUE, multithread=16)

errF <- learnErrors(filtFs, multithread=16); errR <- learnErrors(filtRs, multithread=16)
dadaFs <- dada(filtFs, err=errF, multithread=16); dadaRs <- dada(filtRs, err=errR, multithread=16)
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs)
seqtab  <- makeSequenceTable(mergers)
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=16)
taxa <- assignTaxonomy(seqtab.nochim, "silva_nr99_v138.1_train_set.fa.gz", multithread=16)
cat("ASVs:", ncol(seqtab.nochim), " Reads kept:", sum(seqtab.nochim)/sum(seqtab), "\\n")
''', "r"))

    b.append(h2("13.3 Shotgun metagenomics"))
    b.append(flow("Shotgun workflow", [
        ("QC + trim", "fastp"),
        ("Remove host reads", "map to human/mouse genome, keep the unmapped &mdash; also an ethics requirement"),
        ("Taxonomic profiling", "Kraken2+Bracken (k-mer, fast) or MetaPhlAn (marker gene, precise)"),
        ("Functional profiling", "HUMAnN 3 &rarr; gene families, pathways"),
        ("(Optional) Assembly", "MEGAHIT / metaSPAdes &rarr; contigs"),
        ("(Optional) Binning", "MetaBAT2 / CONCOCT &rarr; MAGs; check with CheckM2"),
        ("Statistics", "diversity, differential abundance, correlation with metadata"),
    ]))
    b.append(code('''
# 1. Trim
fastp -i raw/S1_R1.fq.gz -I raw/S1_R2.fq.gz -o t/S1_R1.fq.gz -O t/S1_R2.fq.gz \\
      --detect_adapter_for_pe -l 50 -w 8 -h qc/S1.html

# 2. Remove host reads
bowtie2 -x refs/GRCh38 -1 t/S1_R1.fq.gz -2 t/S1_R2.fq.gz -p 16 --very-sensitive \\
  | samtools view -b -f 12 -F 256 - \\
  | samtools sort -n -@4 - \\
  | samtools fastq -1 clean/S1_R1.fq.gz -2 clean/S1_R2.fq.gz -
# -f 12 = read unmapped AND mate unmapped  ->  keeps the non-host pairs

# 3. Taxonomic profiling with Kraken2 + Bracken
kraken2 --db /db/k2_standard --paired clean/S1_R1.fq.gz clean/S1_R2.fq.gz \\
  --threads 16 --report kraken/S1.report --output /dev/null --confidence 0.1
bracken -d /db/k2_standard -i kraken/S1.report -o bracken/S1.species -r 150 -l S -t 10

# 4. MetaPhlAn (marker-based; better precision, no false positives from k-mer noise)
metaphlan clean/S1_R1.fq.gz,clean/S1_R2.fq.gz --input_type fastq \\
  --bowtie2out S1.bt2.bz2 --nproc 16 -o metaphlan/S1_profile.txt
merge_metaphlan_tables.py metaphlan/*_profile.txt > merged_abundance.txt

# 5. Functional profiling
humann --input clean/S1_R1.fq.gz --output humann/S1 --threads 16 \\
       --taxonomic-profile metaphlan/S1_profile.txt
humann_renorm_table --input humann/S1/S1_pathabundance.tsv --units cpm \\
       --output humann/S1_pathabundance_cpm.tsv
''', "bash"))
    b.append(out('''
>>> bracken/S1.species (top rows)
name                            taxonomy_id  taxonomy_lvl  kraken_assigned_reads  added_reads  new_est_reads  fraction_total_reads
Bacteroides vulgatus                  821    S             1204882                412009       1616891        0.18412
Faecalibacterium prausnitzii          853    S              988104                301882       1289986        0.14688
Escherichia coli                      562    S              412009                102884        514893        0.05864
Prevotella copri              165179          S              288104                 88201        376305        0.04285

>>> humann pathway abundance (CPM)
# Pathway                                                          S1
UNMAPPED                                                      112044.2
PWY-7219: adenosine ribonucleotides de novo biosynthesis        4821.4
PWY-6737: starch degradation V                                  3914.8
PWY-5100: pyruvate fermentation to acetate and lactate II        3204.1
'''))
    b.append(note("<p><b>Kraken2 vs MetaPhlAn.</b> Kraken2 classifies every read against a huge k-mer database &mdash; sensitive "
                  "but prone to false positives at low abundance (always run Bracken afterwards to re-estimate abundances, and "
                  "use <code>--confidence</code>). MetaPhlAn uses clade-specific marker genes &mdash; fewer false positives, but "
                  "it only sees organisms in its database. Reporting a species at 0.01% abundance from Kraken alone is a "
                  "classic error.</p>", "warn"))

    b.append(h2("13.4 Assembly and MAGs"))
    b.append(code('''
# Assemble
megahit -1 clean/S1_R1.fq.gz -2 clean/S1_R2.fq.gz -o assembly/S1 -t 16 --min-contig-len 1000
# or: metaspades.py -1 ... -2 ... -o assembly/S1 -t 16 -m 250

# Map reads back to get per-contig coverage (needed for binning)
bwa index assembly/S1/final.contigs.fa
bwa mem -t 16 assembly/S1/final.contigs.fa clean/S1_R1.fq.gz clean/S1_R2.fq.gz \\
  | samtools sort -@4 -o bins/S1.bam - && samtools index bins/S1.bam

# Bin contigs into metagenome-assembled genomes
jgi_summarize_bam_contig_depths --outputDepth bins/depth.txt bins/S1.bam
metabat2 -i assembly/S1/final.contigs.fa -a bins/depth.txt -o bins/bin -t 16 -m 1500

# Assess bin quality and assign taxonomy
checkm2 predict --threads 16 --input bins/ --output-directory checkm2_out -x fa
gtdbtk classify_wf --genome_dir bins/ --out_dir gtdbtk_out --cpus 16 -x fa
''', "bash"))
    b.append(out('''
Name     Completeness  Contamination  Genome_Size  GC_Content  Total_Coding_Sequences
bin.1        98.42          0.81        4128841       0.42            3914
bin.2        94.11          2.42        2884102       0.51            2712
bin.3        62.08          8.14        1204881       0.38            1188
'''))
    b.append(p("MIMAG standards: a <b>high-quality MAG</b> is &gt;90% complete with &lt;5% contamination; "
               "<b>medium-quality</b> is &ge;50% complete with &lt;10% contamination. bin.3 above is only medium quality."))

    b.append(figure("microbiome.svg",
        "Two standard microbiome views: stacked relative abundance per sample, and an ordination of between-sample dissimilarity. PERMANOVA tests whether groups separate; R&sup2; values are typically small because individual variation dominates.",
        note_=SIM, width=700))
    b.append(h2("13.5 Diversity and statistics"))
    b.append(kv([
        ("Alpha diversity", "Diversity <i>within</i> a sample. Observed richness, Shannon (richness + evenness), Simpson, Faith's PD (phylogenetic)."),
        ("Beta diversity", "Dissimilarity <i>between</i> samples. Bray&ndash;Curtis (abundance), Jaccard (presence), UniFrac (phylogeny-aware)."),
        ("Rarefaction", "Subsampling all samples to equal depth. Standard but debated &mdash; it discards data."),
        ("Compositionality", "Microbiome data are proportions: if one taxon rises, all others must appear to fall. Use CLR transforms (ALDEx2, ANCOM-BC) rather than naive tests."),
    ]))
    b.append(code('''
library(phyloseq); library(vegan); library(ggplot2)

ps <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows = FALSE),
               sample_data(metadata), tax_table(taxa))

## Filter and inspect
ps <- prune_taxa(taxa_sums(ps) > 10, ps)
ps_rel <- transform_sample_counts(ps, function(x) x / sum(x))

## Alpha diversity
plot_richness(ps, x = "group", measures = c("Observed","Shannon","Simpson")) +
  geom_boxplot(alpha = 0.4) + theme_bw()
alpha <- estimate_richness(ps, measures = "Shannon")
wilcox.test(alpha$Shannon ~ sample_data(ps)$group)

## Beta diversity + PERMANOVA
ord <- ordinate(ps_rel, method = "PCoA", distance = "bray")
plot_ordination(ps_rel, ord, color = "group") + stat_ellipse() + theme_bw()

bc <- phyloseq::distance(ps_rel, "bray")
adonis2(bc ~ group + age + sex, data = data.frame(sample_data(ps)), permutations = 999)

## Differential abundance, compositionality-aware
library(ANCOMBC)
res <- ancombc2(data = ps, fix_formula = "group", p_adj_method = "BH",
                group = "group", struc_zero = TRUE)
''', "r"))
    b.append(out('''
Permutation test for adonis under reduced model
adonis2(formula = bc ~ group + age + sex, data = meta, permutations = 999)
          Df SumOfSqs      R2      F Pr(>F)
group      1   1.8412 0.08214 5.2841  0.001 ***
age        1   0.4211 0.01879 1.2088  0.214
sex        1   0.2884 0.01287 0.8277  0.612
Residual  57  19.8814 0.88620
Total     60  22.4321 1.00000
'''))
    b.append(p("Read that as: group explains 8.2% of the variance in community composition and is highly significant "
               "(p = 0.001); age and sex do not contribute significantly. R&sup2; values in microbiome studies are usually "
               "small &mdash; individual variation dominates."))
    b.append(note("<p><b>Do not use standard DESeq2 defaults on microbiome counts without thought.</b> Microbiome data are "
                  "sparse and compositional. Prefer ANCOM-BC2, ALDEx2, LinDA or MaAsLin2, and report effect sizes, not just "
                  "p-values. And always check whether your 'signal' is driven by two samples.</p>", "warn"))
    return write_page("metagenomics.html", "13. Metagenomics", "".join(b))


def longread():
    b = [h1("14. Long-read sequencing",
            "Nanopore and PacBio: basecalling, alignment, variant calling, phasing and full-length transcripts.")]

    b.append(h2("14.1 What changes with long reads"))
    b.append(ul([
        "<b>Mappability:</b> a 20 kb read anchors uniquely even in repeats, so previously invisible regions become accessible.",
        "<b>Structural variants:</b> the whole event usually fits inside one read, including insertions.",
        "<b>Phasing:</b> one read spans many heterozygous sites, giving long haplotype blocks and true diploid assemblies.",
        "<b>Base modifications:</b> read natively during sequencing &mdash; no bisulfite.",
        "<b>Isoforms:</b> a single read is a full-length transcript &mdash; no assembly guesswork.",
        "<b>New failure modes:</b> DNA extraction quality now limits read length; error profile is indel-heavy (ONT); "
        "tools must be long-read-aware.",
    ]))

    b.append(h2("14.2 Nanopore from signal to sequence"))
    b.append(flow("ONT pipeline", [
        ("Raw signal", "POD5 files (the older FAST5 is being retired)"),
        ("Basecalling", "Dorado &mdash; fast / hac / sup models; sup is slowest and most accurate"),
        ("Demultiplex", "dorado demux, if barcoded"),
        ("Read QC", "NanoPlot / pycoQC &mdash; N50, yield, quality over time, pore occupancy"),
        ("Alignment", "minimap2 -ax map-ont"),
        ("Analysis", "SNVs (Clair3), SVs (Sniffles2), methylation (modkit), assembly (Flye)"),
    ]))
    b.append(code('''
# Basecalling with modified bases, output aligned BAM directly
dorado basecaller sup,5mCG_5hmCG pod5_pass/ \\
  --reference refs/GRCh38.fa --device cuda:all > calls.bam

# Or unaligned, then align separately
dorado basecaller sup pod5_pass/ --emit-fastq > reads.fastq
dorado demux --output-dir demux/ --kit-name SQK-NBD114-24 calls.bam

# Read-level QC
NanoPlot --fastq reads.fastq.gz -o qc/nanoplot --threads 8 --plots dot --N50
''', "bash"))
    b.append(out('''
General summary:
Mean read length:                 14,882.4
Mean read quality:                    16.2
Median read length:                8,412.0
Median read quality:                  17.1
Number of reads:                 4,102,884
Read length N50:                  28,104.0
Total bases:                61,082,441,208

>Top 5 longest reads and their mean basecall quality score
1. 1,204,882 (14.2)
2.   988,412 (15.1)
3.   882,104 (16.0)
'''))
    b.append(kv([
        ("Read N50", "Half your bases are in reads longer than this. The headline length metric."),
        ("Mean read quality", "Q16 &asymp; 97.5% accuracy; Q20+ is achievable with R10.4.1 + sup basecalling."),
        ("Yield", "For human WGS at 30&times; you need ~90&ndash;100 Gb, i.e. 1&ndash;2 PromethION flow cells."),
        ("Pore occupancy over time", "A steep decline means the flow cell is dying &mdash; often from contaminated DNA."),
    ]))
    b.append(note("<p><b>Read length is set at the bench, not by the sequencer.</b> Use wide-bore tips, avoid vortexing, "
                  "avoid column-based extraction kits (they shear DNA), and prefer HMW protocols (Nanobind, phenol-chloroform). "
                  "You cannot bioinformatically recover length you destroyed during extraction.</p>", "key"))

    b.append(h2("14.3 Alignment"))
    b.append(code('''
# ONT genomic
minimap2 -ax map-ont -t 16 --MD -Y refs/GRCh38.fa reads.fq.gz \\
  | samtools sort -@ 4 -o ont.bam - && samtools index ont.bam

# PacBio HiFi
minimap2 -ax map-hifi -t 16 refs/GRCh38.fa hifi.fq.gz | samtools sort -@4 -o hifi.bam -

# Spliced alignment (cDNA / direct RNA / Iso-Seq)
minimap2 -ax splice -uf -k14 -t 16 refs/GRCh38.fa direct_rna.fq.gz | samtools sort -o rna.bam -

# Read-to-read overlap (for assembly)
minimap2 -x ava-ont -t 16 reads.fq.gz reads.fq.gz | gzip > overlaps.paf.gz
''', "bash"))
    b.append(table(["Preset", "For"], [
        ["<code>map-ont</code>", "Nanopore genomic reads"],
        ["<code>map-hifi</code>", "PacBio HiFi/CCS"],
        ["<code>map-pb</code>", "PacBio CLR (legacy)"],
        ["<code>splice</code>", "Spliced long RNA reads (add <code>-uf</code> for stranded direct RNA)"],
        ["<code>asm5 / asm10 / asm20</code>", "Assembly-to-reference, at ~5/10/20% divergence"],
        ["<code>ava-ont / ava-pb</code>", "All-vs-all read overlaps"],
    ]))

    b.append(h2("14.4 Variant calling from long reads"))
    b.append(code('''
# SNVs/indels - Clair3 (deep learning, ONT-aware)
run_clair3.sh --bam_fn=ont.bam --ref_fn=refs/GRCh38.fa \\
  --threads=16 --platform="ont" \\
  --model_path="/models/r1041_e82_400bps_sup_v430" \\
  --output=clair3_out --enable_phasing

# Or DeepVariant with the right model
run_deepvariant --model_type=PACBIO --ref=refs/GRCh38.fa \\
  --reads=hifi.bam --output_vcf=hifi.vcf.gz --num_shards=16

# Structural variants
sniffles --input ont.bam --vcf sv.vcf.gz --reference refs/GRCh38.fa --threads 16

# Phasing into haplotypes
whatshap phase -o phased.vcf.gz --reference refs/GRCh38.fa clair3_out/merge_output.vcf.gz ont.bam
whatshap stats --gtf=phased.gtf phased.vcf.gz
whatshap haplotag -o tagged.bam --reference refs/GRCh38.fa phased.vcf.gz ont.bam
''', "bash"))
    b.append(out('''
whatshap stats output
---------------------
Variants in VCF:            4,821,004
Heterozygous:               2,104,882
Phased:                     2,088,411   (99.2%)
Blocks:                         2,014
Block N50:                  8,412,004 bp
Largest block:             41,208,114 bp
'''))
    b.append(p("A phase block N50 of 8.4 Mb means most of each chromosome arm is resolved into two haplotypes &mdash; "
               "you can now say which variants are on the same chromosome copy, which matters enormously for compound "
               "heterozygous diagnoses."))
    b.append(note("<p><b>Do not use GATK HaplotypeCaller on nanopore data.</b> Its error model assumes Illumina-like "
                  "substitution errors and will drown in ONT indels. Use Clair3, DeepVariant (with the ONT/PacBio model), "
                  "or PEPPER-Margin-DeepVariant.</p>", "warn"))

    b.append(h2("14.5 Long-read RNA (Iso-Seq / direct RNA)"))
    b.append(code('''
# PacBio Iso-Seq
isoseq3 refine movie.subreads.bam primers.fasta flnc.bam --require-polya
isoseq3 cluster flnc.bam clustered.bam --verbose --use-qvs
pbmm2 align refs/GRCh38.fa clustered.hq.bam aligned.bam --preset ISOSEQ --sort
isoseq3 collapse aligned.bam collapsed.gff

# ONT cDNA/direct RNA transcript discovery and quantification
minimap2 -ax splice -uf -k14 refs/GRCh38.fa reads.fq | samtools sort -o rna.bam -
stringtie -L -G refs/gencode.v45.gtf -o novel.gtf rna.bam       # -L = long read mode
# or:
bambu   # R package: discovery + quantification designed for long reads
flair align -g refs/GRCh38.fa -r reads.fq.gz -o flair.aligned
''', "bash"))
    b.append(ul([
        "<b>Direct RNA sequencing</b> reads the native RNA molecule: no reverse transcription, no PCR bias, and poly(A) tail "
        "length plus RNA modifications (m6A) are measurable.",
        "<b>Iso-Seq</b> gives near-perfect full-length isoform sequences thanks to HiFi accuracy.",
        "<b>Quantification is less precise</b> than short-read counting at the same cost, so a common design is long reads "
        "to build the isoform catalogue plus short reads to quantify it.",
    ]))

    b.append(h2("14.6 When are long reads worth the cost?"))
    b.append(table(["Question", "Verdict"], [
        ["Differential gene expression", "No &mdash; short reads are cheaper and more precise"],
        ["Germline SNVs in easy regions", "No &mdash; short reads are excellent and cheaper"],
        ["Structural variants", "<b>Yes</b> &mdash; roughly 2&times; the sensitivity, especially insertions"],
        ["De novo assembly", "<b>Yes</b> &mdash; transformative; near-complete genomes are now routine"],
        ["Repeat expansions (HD, FXS, C9orf72, RFC1)", "<b>Yes</b> &mdash; short reads simply cannot span them"],
        ["Phasing / compound heterozygotes", "<b>Yes</b>"],
        ["Pharmacogenes (CYP2D6), HLA, immunoglobulin loci", "<b>Yes</b> &mdash; segmental duplications defeat short reads"],
        ["Methylation with haplotype resolution", "<b>Yes</b>"],
        ["Full-length isoform discovery", "<b>Yes</b>"],
        ["Rapid clinical WGS (hours to diagnosis)", "<b>Yes</b> &mdash; real-time streaming analysis"],
        ["Microbial genomes / plasmids / AMR context", "<b>Yes</b> &mdash; closed circular genomes from one flow cell"],
    ]))
    return write_page("longread.html", "14. Long reads", "".join(b))


def assembly():
    b = [h1("15. De novo genome assembly",
            "Building a genome without a reference: graphs, assemblers, polishing and how to know if it worked.")]

    b.append(h2("15.1 The core problem"))
    b.append(p("Assembly is reconstructing a genome from overlapping fragments. It is fundamentally limited by "
               "<b>repeats</b>: if a repeat is longer than your reads, you cannot tell how many copies there are or what "
               "order the unique flanking sequences go in. That single fact explains why long reads revolutionised assembly."))
    b.append(kv([
        ("Overlap-Layout-Consensus (OLC)", "Find all read overlaps, build a layout graph, derive a consensus. Used by long-read assemblers (Canu, Flye, Hifiasm)."),
        ("de Bruijn graph (DBG)", "Break reads into k-mers, build a graph of k-mer overlaps. Memory-efficient for huge numbers of short reads (SPAdes, MEGAHIT, Velvet)."),
        ("String graph", "A cleaned-up OLC graph with redundant edges removed."),
        ("k-mer", "A substring of length k. Choice of k trades off sensitivity (small k) against repeat resolution (large k)."),
    ]))
    b.append(note("<p><b>Assembly quality is set at the bench.</b> High-molecular-weight DNA, no contamination, "
                  "adequate coverage. No assembler recovers what the extraction destroyed.</p>", "key"))

    b.append(figure("repeat_problem.svg",
        "Assembly is limited by repeats, not by coverage. If a repeat is longer than your reads, the assembler cannot determine how many copies exist or how the unique flanks connect &mdash; which is exactly the problem long reads solve.",
        note_="Schematic."))
    b.append(h2("15.2 Choosing an assembler"))
    b.append(table(["Assembler", "Data", "Target", "Notes"], [
        ["<b>SPAdes</b>", "Illumina (&plusmn; long)", "Bacteria, small eukaryotes", "Excellent, includes error correction; <code>--isolate</code>, <code>--meta</code>, <code>--plasmid</code> modes"],
        ["<b>Unicycler</b>", "Illumina + ONT/PacBio", "Bacteria", "Hybrid; produces closed circular chromosomes and plasmids"],
        ["<b>MEGAHIT</b>", "Illumina", "Metagenomes", "Very low memory, fast"],
        ["<b>Flye</b>", "ONT / PacBio", "Bacteria to large eukaryotes", "Fast, robust; <code>--nano-hq</code>, <code>--pacbio-hifi</code>, <code>--meta</code>"],
        ["<b>Hifiasm</b>", "PacBio HiFi (&plusmn; Hi-C, ONT-UL)", "Large genomes", "The current gold standard; produces haplotype-resolved assemblies"],
        ["<b>Canu</b>", "ONT / PacBio", "Any", "Older, thorough, slow; strong correction"],
        ["<b>Verkko</b>", "HiFi + ONT-UL", "Telomere-to-telomere", "The T2T-consortium approach"],
        ["<b>Trycycler</b>", "Long reads", "Bacteria", "Consensus of multiple assemblies &mdash; the most reliable bacterial route"],
    ]))

    b.append(h2("15.3 A bacterial genome, start to finish"))
    b.append(flow("Bacterial hybrid assembly", [
        ("QC reads", "fastp for Illumina, NanoPlot + Filtlong for ONT"),
        ("Estimate genome size &amp; ploidy", "k-mer histogram: jellyfish + GenomeScope2"),
        ("Assemble", "Flye (long) or Unicycler (hybrid) or SPAdes (short only)"),
        ("Polish", "Medaka (ONT consensus) then Polypolish/Pilon with Illumina"),
        ("Assess", "QUAST (contiguity), BUSCO (completeness), CheckM2, coverage uniformity"),
        ("Decontaminate", "BLAST/Kraken the contigs; blobtools plots"),
        ("Annotate", "Bakta or Prokka &rarr; GFF/GenBank"),
    ]))
    b.append(code('''
# --- 1. Read QC and filtering ---
fastp -i illumina_R1.fq.gz -I illumina_R2.fq.gz -o r1.fq.gz -O r2.fq.gz -w 8 -l 50
NanoPlot --fastq ont.fq.gz -o qc/nano
filtlong --min_length 1000 --keep_percent 90 --target_bases 500000000 ont.fq.gz | gzip > ont.filt.fq.gz

# --- 2. Genome size estimate before assembling ---
jellyfish count -C -m 21 -s 1G -t 8 <(zcat r1.fq.gz r2.fq.gz) -o reads.jf
jellyfish histo -t 8 reads.jf > reads.histo
# upload reads.histo to GenomeScope2, or: genomescope2 -i reads.histo -o gs_out -k 21

# --- 3. Assemble ---
flye --nano-hq ont.filt.fq.gz --out-dir asm_flye --threads 16 --genome-size 5m
# hybrid alternative:
unicycler -1 r1.fq.gz -2 r2.fq.gz -l ont.filt.fq.gz -o asm_unicycler -t 16

# --- 4. Polish ---
medaka_consensus -i ont.filt.fq.gz -d asm_flye/assembly.fasta \\
  -o polish_medaka -t 16 -m r1041_e82_400bps_sup_v4.3.0

bwa index polish_medaka/consensus.fasta
bwa mem -t 16 -a polish_medaka/consensus.fasta r1.fq.gz > aln1.sam
bwa mem -t 16 -a polish_medaka/consensus.fasta r2.fq.gz > aln2.sam
polypolish polish_medaka/consensus.fasta aln1.sam aln2.sam > final.fasta

# --- 5. Assess ---
quast.py final.fasta -r reference.fasta -o quast_out --threads 8
busco -i final.fasta -l bacteria_odb10 -m genome -o busco_out -c 16

# --- 6. Annotate ---
bakta --db /db/bakta --output annot --prefix mystrain --threads 16 final.fasta
''', "bash"))
    b.append(out('''
>>> Flye
Total length:   5,102,884
Fragments:      3
Fragments N50:  4,912,004
Largest frg:    4,912,004
Mean coverage:  118

>>> QUAST
Assembly                    final.fasta
# contigs (>= 0 bp)         3
Total length                5102884
GC (%)                      50.71
N50                         4912004
L50                         1
# misassemblies             2
# mismatches per 100 kbp    1.42
# indels per 100 kbp        0.31
Genome fraction (%)         99.412

>>> BUSCO
C:99.2%[S:98.8%,D:0.4%],F:0.4%,M:0.4%,n:124
'''))
    b.append(p("Three contigs with an N50 of 4.9 Mb means one closed chromosome plus two plasmids &mdash; a complete bacterial "
               "genome. BUSCO 99.2% complete with only 0.4% duplicated confirms it is neither missing genes nor artificially "
               "duplicated."))

    b.append(figure("assembly_nx.svg",
        "Nx curves compare contiguity across data types. Adding long reads raises contig length by orders of magnitude &mdash; but contiguity must always be reported alongside correctness metrics such as BUSCO and Merqury QV.",
        note_=SIM, width=560))
    b.append(h2("15.4 Assembly quality metrics"))
    b.append(table(["Metric", "Meaning", "What to aim for"], [
        ["N50", "Half the assembly is in contigs at least this long", "As large as possible; for bacteria, ~genome size"],
        ["L50", "Number of contigs needed to reach 50% of the assembly", "As small as possible (1 for a closed genome)"],
        ["NG50", "N50 relative to the <i>expected</i> genome size", "Fairer than N50 when assembly sizes differ"],
        ["Number of contigs", "Fragmentation", "Fewer is better, but not at the cost of misassembly"],
        ["Total length", "Assembly size", "Should match the k-mer/flow-cytometry estimate"],
        ["BUSCO completeness", "% of expected single-copy orthologues found", "&gt;95% complete, low duplication"],
        ["Duplicated BUSCOs", "Haplotype duplication (a common long-read artefact)", "&lt;5%; fix with purge_dups"],
        ["Misassemblies (QUAST)", "Structural disagreements with a reference", "Few; only meaningful if a good reference exists"],
        ["QV (Merqury)", "k-mer-based consensus accuracy, Phred-scaled", "&gt;Q40 for a good assembly; T2T-grade is Q60+"],
        ["Coverage uniformity", "Map reads back &mdash; even depth?", "Spikes = collapsed repeats; gaps = missing sequence"],
    ]))
    b.append(note("<p><b>N50 is not quality.</b> You can trivially raise N50 by concatenating contigs incorrectly. "
                  "Always pair contiguity metrics with <i>correctness</i> metrics (BUSCO, Merqury QV, read-back mapping). "
                  "A fragmented but correct assembly beats a contiguous but chimeric one.</p>", "warn"))
    b.append(code('''
# Merqury: reference-free QV and completeness from k-mers
meryl count k=21 output reads.meryl r1.fq.gz r2.fq.gz
merqury.sh reads.meryl final.fasta out_prefix

# Purge haplotype duplication in a diploid long-read assembly
minimap2 -x map-hifi -t 16 asm.fasta hifi.fq.gz | gzip > aln.paf.gz
pbcstat aln.paf.gz && calcuts PB.stat > cutoffs
purge_dups -2 -T cutoffs -c PB.base.cov asm.split.self.paf.gz > dups.bed
get_seqs -e dups.bed asm.fasta
''', "bash"))
    b.append(out('''
Merqury output
--------------
final.fasta   45182   5102884   Q47.8412   1.6e-05
Completeness: 98.9142%
'''))

    b.append(h2("15.5 Scaling to a eukaryotic genome"))
    b.append(code('''
# Hifiasm - haplotype-resolved assembly from HiFi (+ Hi-C for full phasing)
hifiasm -o sample.asm -t 32 hifi.fq.gz
hifiasm -o sample.asm -t 32 --h1 hic_R1.fq.gz --h2 hic_R2.fq.gz hifi.fq.gz
awk '/^S/{print ">"$2"\\n"$3}' sample.asm.bp.p_ctg.gfa > primary.fa

# Scaffold to chromosome level with Hi-C
bwa mem -5SP -t 32 primary.fa hic_R1.fq.gz hic_R2.fq.gz | samtools view -bh - > hic.bam
yahs primary.fa hic.bam -o scaffolds

# Assess with the standard vertebrate/plant lineage
busco -i scaffolds_scaffolds_final.fa -l vertebrata_odb10 -m genome -c 32 -o busco_scaf
''', "bash"))
    b.append(flow("Modern reference-quality assembly recipe", [
        ("PacBio HiFi ~30&times;", "the accurate backbone"),
        ("ONT ultra-long &ge;15&times;", "spans the hardest repeats (centromeres, rDNA)"),
        ("Hi-C", "chromosome-scale scaffolding and haplotype phasing"),
        ("Hifiasm / Verkko", "assemble into two haplotypes"),
        ("purge_dups, YaHS, manual curation", "remove duplication, scaffold, fix with PretextView"),
        ("Merqury + BUSCO + read-back", "validate before annotating"),
    ]))

    b.append(h2("15.6 Annotating an assembly"))
    b.append(code('''
# Prokaryotes - fast and standardised
bakta --db /db/bakta --output annot --prefix strain1 --threads 16 final.fasta
prokka --outdir annot_prokka --prefix strain1 --cpus 16 final.fasta

# Eukaryotes - repeat mask first, then evidence-driven gene prediction
BuildDatabase -name mydb final.fasta && RepeatModeler -database mydb -threads 32
RepeatMasker -lib mydb-families.fa -pa 16 -xsmall final.fasta

braker.pl --genome=final.fasta.masked --bam=rnaseq.bam --threads=32 --species=myspecies
# or the newer combined pipeline:
# braker.pl --genome=... --prot_seq=orthodb_proteins.fa --rnaseq_sets_ids=...

# Functional annotation
eggnog-mapper -i proteins.faa -o eggnog --cpu 16
interproscan.sh -i proteins.faa -f TSV -goterms -pa
''', "bash"))
    b.append(out('''
Bakta summary
-------------
Length:           5102884
Contigs:          3
GC:               50.7%
CDSs:             4821
tRNAs:            86
rRNAs:            22
ncRNAs:           64
CRISPR arrays:    2
Hypothetical:     1204 (25.0%)
'''))
    return write_page("assembly.html", "15. De novo assembly", "".join(b))


if __name__ == "__main__":
    for f in (epigenomics, methylation, metagenomics, longread, assembly):
        print("wrote", f())
