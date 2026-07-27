"""Explanatory detail panels for every interactive flowchart step.

Keyed by (flowchart title, step index). Consumed automatically by engine.flow().
Keep each entry short: why the step exists, the decision, and the command.
"""


def cmd(c):
    return f'<div class="fd-cmd">{c}</div>'


D = {}


def add(title, items):
    for i, html in items.items():
        D[(title, i)] = html


# ---------------------------------------------------------------- chapter 1
add("Universal NGS analysis skeleton", {
    0: "<p>The only stage you cannot fix later. Decide replicate number, sequencing depth, read length and "
       "controls <b>before</b> any sample is sequenced. Confounded designs (all controls in batch 1, all treated "
       "in batch 2) are mathematically unrecoverable.</p>",
    1: "<p>What comes off the instrument: one or two FASTQ files per sample plus a sample sheet mapping barcodes "
       "to sample names. Immediately checksum them and make them read-only.</p>" +
       cmd("md5sum -c md5sums.txt\nchmod 444 00_raw/*.fastq.gz"),
    2: "<p>Ask three questions: is the base quality acceptable, is there adapter contamination, and does anything "
       "look different between samples? MultiQC puts every sample on one axis so outliers are obvious.</p>" +
       cmd("fastqc -t 8 -o 01_qc 00_raw/*.fastq.gz\nmultiqc 01_qc -o 01_qc"),
    3: "<p>Remove adapters (always), trim low-quality tails (gently), and drop reads that became too short. "
       "Over-trimming biases variant calling, so prefer the lightest touch that removes the artefact.</p>" +
       cmd("fastp -i R1.fq.gz -I R2.fq.gz -o t1.fq.gz -O t2.fq.gz \\\n  --detect_adapter_for_pe -l 36 -w 8"),
    4: "<p>Place each read on the reference genome, or quantify against a transcriptome, or assemble de novo when "
       "no reference exists. The choice of aligner is dictated by the assay: splice-aware for RNA, "
       "long-read-aware for ONT/PacBio.</p>" +
       cmd("bwa mem -t 16 ref.fa R1.fq.gz R2.fq.gz | samtools sort -o out.bam -"),
    5: "<p>The step that differs per assay. DNA gives variants, RNA gives counts, ChIP/ATAC gives peaks, "
       "bisulfite gives methylation ratios, metagenomics gives taxa. Everything before this point was "
       "essentially identical.</p>",
    6: "<p>Statistics, annotation, enrichment and visualisation &mdash; turning a table of numbers into a claim "
       "about biology. Always finish by inspecting your top hits in a genome browser.</p>",
})

add("Generic Illumina library preparation", {
    0: "<p>Input quality sets the ceiling for everything. Check integrity (RIN for RNA, gDNA on a TapeStation) "
       "and quantify with a fluorometric method (Qubit), not a spectrophotometer &mdash; A260 measures "
       "nucleotides, not intact molecules.</p>",
    1: "<p>Break DNA to the target insert size. Sonication is random and unbiased; enzymatic digestion is "
       "cheaper; tagmentation (Tn5) fragments and adds adapters simultaneously, needing far less input.</p>",
    2: "<p>Fragmentation leaves ragged ends. They are blunted, 5&prime;-phosphorylated, and given a single "
       "3&prime; A overhang so the T-tailed adapters ligate in the right orientation and do not self-ligate.</p>",
    3: "<p>Adapters carry the flow-cell binding sites, the sequencing primer sites and the sample index. "
       "Dual unique indexes are strongly preferred: they let you detect and discard index hopping, which "
       "otherwise leaks reads between samples.</p>",
    4: "<p>Optional but decisive. Hybrid capture with biotinylated probes selects an exome or gene panel; "
       "for RNA you either polyA-select (intact mRNA) or rRNA-deplete (degraded/FFPE RNA, and keeps lncRNA).</p>",
    5: "<p>Amplifies the library to loadable amounts, but every cycle adds PCR duplicates, GC bias and "
       "polymerase errors. Use the fewest cycles that give enough material; PCR-free protocols are best "
       "for WGS if you have enough input DNA.</p>",
    6: "<p>Confirm the fragment size distribution (a clean peak, no adapter dimer at ~120 bp), quantify by "
       "qPCR, then pool samples equimolar so each gets the intended share of reads.</p>",
})

add("Which technology should I use?", {
    0: "<p><b>Counting applications</b> need many cheap, accurate reads rather than long ones. Gene expression, "
       "peak height, allele fraction and taxon abundance are all statistical counting problems.</p>",
    1: "<p><b>Structure</b> means the arrangement of sequence, not its identity. Short reads cannot span a repeat "
       "longer than the read, so assemblies fragment and insertions go undetected.</p>",
    2: "<p>Both ONT and PacBio measure base modifications during sequencing, so you skip bisulfite conversion "
       "entirely &mdash; no DNA damage, no reduced complexity, and you get methylation phased to haplotype.</p>",
    3: "<p>A long read <i>is</i> a full-length transcript, so isoforms are observed rather than inferred. "
       "Short-read isoform reconstruction is an under-determined problem and remains error-prone.</p>",
    4: "<p>MinION runs off a laptop USB port with no infrastructure, and data streams in real time &mdash; "
       "used for outbreak surveillance, biodiversity fieldwork and rapid clinical sequencing.</p>",
    5: "<p>The common production compromise: long reads provide contiguity and structure, short reads provide "
       "cheap accurate depth for polishing, quantification and variant confirmation.</p>",
})

# ---------------------------------------------------------------- chapter 5
add("Raw reads to analysis-ready reads", {
    0: "<p>Confirm the transfer was not truncated and that R1 and R2 contain the same number of reads. "
       "A mismatched pair count breaks every downstream aligner.</p>" +
       cmd("md5sum -c md5sums.txt\npaste <(zcat R1.fq.gz|wc -l) <(zcat R2.fq.gz|wc -l)"),
    1: "<p>Generates per-module diagnostics: quality by cycle, adapter content, duplication, GC and "
       "overrepresented sequences. Judge each module against your assay &mdash; several always fail "
       "legitimately for RNA-seq or amplicons.</p>" + cmd("fastqc -t 8 -o 01_qc 00_raw/*.fastq.gz"),
    2: "<p>Aggregates every report into one page so you compare samples rather than inspecting them "
       "individually. This is where batch effects and failed libraries reveal themselves.</p>" +
       cmd("multiqc 01_qc -o 01_qc -n raw_multiqc_report"),
    3: "<p>Decide from the evidence, not habit. Adapter content means trim adapters; a quality cliff means "
       "trim tails; two-colour chemistry means check for poly-G; short inserts mean expect read-through.</p>",
    4: "<p>fastp does adapter detection, quality trimming, poly-G removal and length filtering in one pass "
       "and writes its own report. Trimmomatic is the classic alternative: slower and it needs an explicit "
       "adapter FASTA, but every step is spelled out in the command, which is why so many published pipelines "
       "use it. Keep the log either way &mdash; it is your record of what was removed.</p>" +
       cmd("fastp -i R1.fq.gz -I R2.fq.gz -o t1.fq.gz -O t2.fq.gz \\\n  --detect_adapter_for_pe --cut_tail -l 36 \\\n  --trim_poly_g -w 8 -j qc/s.json -h qc/s.html") +
       cmd("trimmomatic PE -threads 8 R1.fq.gz R2.fq.gz \\\n  R1.paired.fq.gz R1.unpaired.fq.gz R2.paired.fq.gz R2.unpaired.fq.gz \\\n  ILLUMINACLIP:TruSeq3-PE-2.fa:2:30:10:2:True \\\n  LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:36"),
    5: "<p>Verify the artefact is gone and that you have not over-trimmed: read length should still be mostly "
       "intact and you should retain &gt;95% of reads in a healthy library.</p>",
    6: "<p>Optional but cheap. Screen a subsample against a microbial or multi-genome database to catch "
       "mycoplasma, E. coli, mouse-in-human xenografts or index hopping.</p>" +
       cmd("kraken2 --db k2_standard --threads 8 --report screen.report sub.fq.gz"),
})

# ---------------------------------------------------------------- chapter 6
add("From raw BAM to analysis-ready BAM", {
    0: "<p>Coordinate sorting is required by nearly every downstream tool and by indexing. Pipe alignment "
       "straight into sorting to avoid writing a huge intermediate SAM.</p>" +
       cmd("bwa mem -t 16 ref.fa R1.fq.gz R2.fq.gz | samtools sort -@4 -o s.bam -"),
    1: "<p>If a sample was split across lanes or flow cells, merge now &mdash; but keep a distinct @RG per lane "
       "so duplicate marking and base recalibration can model each unit separately.</p>" +
       cmd("samtools merge -@8 merged.bam lane1.bam lane2.bam"),
    2: "<p>Flags reads that are PCR or optical copies of the same original molecule. Mark, do not remove: "
       "callers skip them automatically and you keep the option to re-evaluate.</p>" +
       cmd("gatk MarkDuplicates -I in.bam -O md.bam -M dup.txt --CREATE_INDEX true"),
    3: "<p>Builds an empirical error model from mismatches at non-variant sites and corrects systematic bias in "
       "the reported qualities. Needs a trustworthy known-sites VCF, so it is often skipped for non-model "
       "organisms.</p>" +
       cmd("gatk BaseRecalibrator -I md.bam -R ref.fa --known-sites dbsnp.vcf.gz -O recal.table\ngatk ApplyBQSR -I md.bam -R ref.fa --bqsr-recal-file recal.table -O final.bam"),
    4: "<p>The .bai index enables random access, which is what lets IGV and region-restricted tools work "
       "without reading the whole file.</p>" + cmd("samtools index final.bam"),
    5: "<p>Confirm the alignment succeeded before spending hours on analysis: mapping rate &gt;95%, properly "
       "paired &gt;90%, duplicates &lt;20%, and coverage where you expect it.</p>" +
       cmd("samtools flagstat final.bam\nmosdepth --by 1000 -t 4 qc/sample final.bam"),
})

# ---------------------------------------------------------------- chapter 7
add("Germline short variant discovery", {
    0: "<p>The output of chapter 6: aligned, coordinate-sorted, duplicate-marked and (ideally) recalibrated, "
       "with correct read groups. GATK refuses to run without @RG tags.</p>",
    1: "<p>GVCF mode emits a record for <i>every</i> position, including reference blocks with their confidence. "
       "That distinction between 'confidently homozygous reference' and 'no data' is what makes correct joint "
       "genotyping possible later.</p>" +
       cmd("gatk HaplotypeCaller -R ref.fa -I final.bam -O s.g.vcf.gz -ERC GVCF"),
    2: "<p>Combines per-sample GVCFs into one queryable store. GenomicsDBImport scales to thousands of samples; "
       "CombineGVCFs is simpler but only practical for small cohorts.</p>" +
       cmd("gatk GenomicsDBImport --genomicsdb-workspace-path gdb -L chr1 \\\n  --sample-name-map map.txt --batch-size 50"),
    3: "<p>Genotypes all samples together at every site. Joint calling raises sensitivity for low-coverage "
       "samples because evidence is shared across the cohort.</p>" +
       cmd("gatk GenotypeGVCFs -R ref.fa -V gendb://gdb -O cohort.vcf.gz"),
    4: "<p>VQSR trains a model against known truth sets and needs a large cohort. With one or a few samples use "
       "hard filters instead, and always filter SNPs and indels with separate thresholds.</p>" +
       cmd("gatk VariantFiltration -V snps.vcf.gz -O snps.filt.vcf.gz \\\n  -filter \"QD < 2.0\" --filter-name QD2 \\\n  -filter \"FS > 60.0\" --filter-name FS60"),
    5: "<p>Splits multiallelic records and left-aligns indels so the same variant is always written the same way. "
       "Skip this and identical variants will fail to match between VCFs.</p>" +
       cmd("bcftools norm -f ref.fa -m -both in.vcf.gz -Oz -o norm.vcf.gz"),
    6: "<p>Adds consequence, gene, population frequency and clinical significance &mdash; the information you "
       "actually filter on.</p>" +
       cmd("vep -i norm.vcf.gz -o annotated.vcf --vcf --cache --offline \\\n  --assembly GRCh38 --everything --fork 8"),
    7: "<p>Filter by frequency, predicted impact and inheritance model, intersect with a phenotype-driven gene "
       "list, then inspect every surviving candidate in IGV before believing it.</p>",
})

add("Somatic short variant workflow (GATK Mutect2)", {
    0: "<p>Process tumour and normal identically: same reference, same aligner, same pipeline version. Any "
       "asymmetry between them becomes a false somatic call.</p>",
    1: "<p>A panel of normals captures recurrent technical artefacts of your specific assay and instrument. "
       "Build it from many normal samples processed the same way &mdash; it is the single most effective "
       "false-positive filter.</p>",
    2: "<p>Calls variants present in the tumour but not the normal, using a germline resource to recognise "
       "population variants and the PoN to recognise artefacts.</p>" +
       cmd("gatk Mutect2 -R ref.fa -I tumour.bam -I normal.bam -normal NORMAL \\\n  --germline-resource af-only-gnomad.vcf.gz --panel-of-normals pon.vcf.gz \\\n  --f1r2-tar-gz f1r2.tar.gz -O unfiltered.vcf.gz"),
    3: "<p>Estimates how much of the tumour sample is actually contaminating DNA from another individual, "
       "which otherwise appears as low-fraction somatic variants.</p>" +
       cmd("gatk GetPileupSummaries -I tumour.bam -V common.vcf.gz -L common.vcf.gz -O pileups.table\ngatk CalculateContamination -I pileups.table -O contamination.table"),
    4: "<p>Models orientation bias artefacts: FFPE deamination produces spurious C&gt;T, and oxidative damage "
       "during shearing produces G&gt;T. Both appear on only one read orientation.</p>" +
       cmd("gatk LearnReadOrientationModel -I f1r2.tar.gz -O read-orientation-model.tar.gz"),
    5: "<p>Applies every model above to populate the FILTER column. Only then take PASS variants.</p>" +
       cmd("gatk FilterMutectCalls -R ref.fa -V unfiltered.vcf.gz \\\n  --contamination-table contamination.table \\\n  --ob-priors read-orientation-model.tar.gz -O filtered.vcf.gz"),
    6: "<p>Annotate for clinical actionability (OncoKB, CIViC, COSMIC) and manually review every variant you "
       "intend to report. Somatic calling has a higher false-positive rate than germline &mdash; visual "
       "confirmation is mandatory.</p>",
})

# ---------------------------------------------------------------- chapter 8
add("How callers find a structural variant", {
    0: "<p>If a deletion sits between two mates, they map further apart than the library's insert distribution "
       "predicts. Inversions flip a mate's orientation from FR to FF or RR. Cheap to detect but imprecise.</p>",
    1: "<p>A read crossing the breakpoint aligns in two pieces, appearing as soft clips in the CIGAR "
       "(e.g. <code>60S90M</code>). Clustered soft clips at one coordinate give base-pair resolution.</p>",
    2: "<p>Coverage is proportional to copy number, so a deletion halves depth and a duplication raises it. "
       "This is the only signal that works for very large events and is the basis of all CNV calling.</p>",
    3: "<p>Assembling the locus and aligning the contig back to the reference resolves the exact sequence, "
       "including novel insertions. The most accurate approach and the slowest; Manta and Delly use it "
       "locally around candidate breakpoints.</p>",
})

# ---------------------------------------------------------------- chapter 9
add("Route A &mdash; alignment-based (STAR/HISAT2 + featureCounts)", {
    0: "<p>Adapter and light quality trimming. Aggressive trimming measurably reduces quantification accuracy, "
       "so keep it gentle for RNA-seq.</p>",
    1: "<p>RNA reads cross exon&ndash;exon junctions, so the aligner must be able to place one read across an "
       "intron (CIGAR N operation). STAR is the most sensitive; HISAT2 uses far less memory.</p>" +
       cmd("STAR --genomeDir star_idx --readFilesIn R1.fq.gz R2.fq.gz --readFilesCommand zcat \\\n  --outSAMtype BAM SortedByCoordinate --quantMode GeneCounts --runThreadN 16"),
    2: "<p>Check uniquely-mapped percentage (&gt;80% is healthy for human), junction counts, and duplication. "
       "RSeQC additionally infers strandedness and gene body coverage uniformity.</p>",
    3: "<p>Assigns each read or fragment to a gene using the GTF. The strandedness flag must match your library "
       "or you will lose most of your counts.</p>" +
       cmd("featureCounts -T 8 -p --countReadPairs -a anno.gtf -t exon -g gene_id -s 2 -o counts.txt *.bam"),
    4: "<p>Model raw counts with a negative binomial and shrink dispersions across genes. Never feed TPM or "
       "FPKM into DESeq2.</p>",
})

add("Route B &mdash; alignment-free (Salmon/kallisto)", {
    0: "<p>Same adapter trimming as route A; nothing assay-specific.</p>",
    1: "<p>Selective alignment against the transcriptome rather than the genome. Runs in minutes on a laptop "
       "and handles reads shared between isoforms probabilistically instead of discarding them.</p>" +
       cmd("salmon quant -i salmon_idx -l A -1 R1.fq.gz -2 R2.fq.gz \\\n  --validateMappings --gcBias --seqBias -p 8 -o quant/S1"),
    2: "<p>tximport sums transcript estimates to gene level and passes effective lengths to DESeq2 as offsets, "
       "which correctly accounts for isoform-length differences between conditions.</p>" +
       cmd("txi <- tximport(files, type='salmon', tx2gene=tx2gene)\ndds <- DESeqDataSetFromTximport(txi, colData=samples, design=~batch+condition)"),
    3: "<p>Identical statistics to route A from here onward.</p>",
})

# ---------------------------------------------------------------- chapter 10
add("Single-cell RNA-seq workflow", {
    0: "<p>R1 carries the cell barcode and UMI; R2 carries the cDNA. Getting the chemistry version wrong "
       "(v2 vs v3) means the wrong barcode length and near-zero valid barcodes.</p>",
    1: "<p>Aligns R2, corrects barcodes against the whitelist, and collapses UMIs so each count is one original "
       "molecule rather than one read.</p>" +
       cmd("cellranger count --id=S1 --transcriptome=refdata-gex-GRCh38 \\\n  --fastqs=00_raw/S1 --localcores=16 --localmem=64"),
    2: "<p>Most barcodes are empty droplets containing only ambient RNA. EmptyDrops separates real cells from "
       "the background by testing each barcode against the ambient profile.</p>",
    3: "<p>A sparse matrix of genes &times; cells. Nuclei require intron-inclusive counting, otherwise you "
       "discard most of the signal.</p>",
    4: "<p>Remove dying cells (high mitochondrial fraction), empty droplets (few genes) and doublets. Set "
       "thresholds from your own distributions &mdash; tissue-appropriate mito cutoffs vary from 5% to 40%.</p>" +
       cmd("sc.pp.filter_cells(adata, min_genes=200)\nadata = adata[adata.obs.pct_counts_mt < 15]\nsc.pp.scrublet(adata)"),
    5: "<p>Normalise for sequencing depth per cell, log-transform, then select the ~2000 most variable genes so "
       "downstream structure is driven by biology rather than noise.</p>",
    6: "<p>PCA compresses to ~30&ndash;50 informative components; the neighbour graph and UMAP are built from "
       "those. UMAP is for visualisation only &mdash; distances between clusters are not meaningful.</p>",
    7: "<p>Leiden partitions the neighbour graph. Resolution is a tunable knob, not a truth: try several and "
       "check that clusters remain distinguishable by markers.</p>",
    8: "<p>Rank genes per cluster, then assign identities with canonical markers. Automated tools "
       "(CellTypist, SingleR, Azimuth) are a good cross-check but must be verified.</p>",
    9: "<p>Condition comparisons should use pseudobulk (sum counts per sample per cell type) rather than "
       "treating individual cells as replicates, which massively inflates significance.</p>",
})

# ---------------------------------------------------------------- chapter 11
add("ChIP/ATAC analysis workflow", {
    0: "<p>ATAC and CUT&amp;Tag use Tn5, so the adapters are Nextera, not TruSeq. Auto-detection in fastp "
       "handles this, but check the report.</p>",
    1: "<p>Bowtie2 end-to-end with a raised maximum fragment length so real long fragments are not discarded "
       "as discordant.</p>" +
       cmd("bowtie2 -x ref -1 R1.fq.gz -2 R2.fq.gz --very-sensitive -X 2000 \\\n  --no-mixed --no-discordant -p 16 | samtools sort -o raw.bam -"),
    2: "<p>The filtering here determines your peak quality. Remove duplicates, mitochondrial reads (which can "
       "be 30&ndash;50% of an ATAC library), MAPQ&lt;30, and ENCODE blacklist regions that generate artefact "
       "signal in every experiment.</p>" +
       cmd("samtools view -b -q 30 -F 1804 -f 2 md.bam > filt.bam\nbedtools intersect -v -abam filt.bam -b blacklist.bed > final.bam"),
    3: "<p>Tn5 inserts two adapters 9 bp apart, so cut sites are offset by +4/&minus;5. Correct this for "
       "footprinting and base-resolution work.</p>" + cmd("alignmentSieve --bam final.bam --ATACshift -o shifted.bam -p 8"),
    4: "<p>TSS enrichment is the single best ATAC quality metric (aim &gt;7). The fragment size histogram should "
       "show a nucleosome ladder; FRiP measures signal-to-noise.</p>",
    5: "<p>Sharp marks and TFs use narrow mode with an input control; H3K27me3/H3K9me3 need broad mode. ATAC uses "
       "<code>--nomodel --shift -75 --extsize 150</code> to model cut sites rather than fragments.</p>" +
       cmd("macs3 callpeak -t chip.bam -c input.bam -f BAMPE -g hs -n TF -q 0.05\nmacs3 callpeak -t atac.bam -f BAMPE -g hs -n ATAC --nomodel --shift -75 --extsize 150"),
    6: "<p>Normalised bigWigs let you compare samples in a browser. RPGC (1&times; genome coverage) is the most "
       "comparable normalisation across libraries of different depth.</p>" +
       cmd("bamCoverage -b final.bam -o out.bw --binSize 10 --normalizeUsing RPGC \\\n  --effectiveGenomeSize 2913022398 -p 16"),
    7: "<p>Annotate peaks relative to genes, find enriched motifs (a TF ChIP must recover its own motif), and "
       "test differential binding with DESeq2 on a consensus peak set.</p>",
})

# ---------------------------------------------------------------- chapter 12
add("WGBS/RRBS analysis with Bismark", {
    0: "<p>Bisulfite libraries need extra end trimming because the end-repair fill-in introduces artificial "
       "methylation states. RRBS needs <code>--rrbs</code> to handle MspI sites correctly.</p>" +
       cmd("trim_galore --paired --clip_R1 10 --clip_R2 10 \\\n  --three_prime_clip_R1 10 --three_prime_clip_R2 10 -o trim/ R1.fq.gz R2.fq.gz"),
    1: "<p>Creates C&rarr;T and G&rarr;A converted copies of the genome and indexes both, so reads from all four "
       "bisulfite strands can be mapped. Run once per reference.</p>" +
       cmd("bismark_genome_preparation --bowtie2 --parallel 8 refs/genome/"),
    2: "<p>Maps to all converted strands and picks the best unique hit. Expect only 60&ndash;80% mapping "
       "efficiency &mdash; bisulfite conversion reduces sequence complexity to three bases.</p>" +
       cmd("bismark --genome refs/genome/ -1 t1.fq.gz -2 t2.fq.gz --bowtie2 -p 4 -o bam/"),
    3: "<p>Standard for WGBS. <b>Never deduplicate RRBS</b>: MspI digestion makes all reads start at the same "
       "sites by design, so position-based deduplication would delete real data.</p>" +
       cmd("deduplicate_bismark --bam --paired bam/sample_pe.bam"),
    4: "<p>Counts methylated and unmethylated calls per cytosine and writes coverage files in the format "
       "methylKit and DSS expect.</p>" +
       cmd("bismark_methylation_extractor --paired-end --comprehensive --bedGraph \\\n  --cytosine_report --genome_folder refs/genome/ --gzip --multicore 8 -o meth/ in.bam"),
    5: "<p>Check the CHH methylation figure first: in mammals it should be &lt;1&ndash;2%, so it effectively "
       "measures your bisulfite non-conversion rate. A lambda spike-in measures it directly.</p>",
    6: "<p>Test per-cytosine (DMC) or per-region (DMR). Region-level analysis is usually more robust because it "
       "aggregates evidence across neighbouring CpGs.</p>" +
       cmd("myDiff <- calculateDiffMeth(meth, mc.cores=8)\ndmc <- getMethylDiff(myDiff, difference=25, qvalue=0.01)"),
    7: "<p>Promoter CpG island hypermethylation usually silences a gene; gene-body methylation often correlates "
       "positively with expression. Cross-check with RNA-seq wherever possible.</p>",
})

# ---------------------------------------------------------------- chapter 13
add("16S workflow with ASVs", {
    0: "<p>Know your primer pair and hypervariable region (V4, V3&ndash;V4, V1&ndash;V3) &mdash; it determines "
       "truncation lengths, expected amplicon size and taxonomic resolution.</p>",
    1: "<p>Primers must be removed before denoising. Leaving them in creates systematic errors that DADA2 "
       "interprets as real biological variants.</p>" +
       cmd("qiime cutadapt trim-paired --i-demultiplexed-sequences demux.qza \\\n  --p-front-f CCTACGGGNGGCWGCAG --p-front-r GACTACHVGGGTATCTAATCC \\\n  --o-trimmed-sequences trimmed.qza"),
    2: "<p>The key manual decision: truncate where quality falls, but leave at least 20 bp of overlap plus the "
       "biological amplicon length or your pairs will fail to merge.</p>",
    3: "<p>DADA2 learns a run-specific error model and resolves exact sequences (ASVs) rather than clustering at "
       "97% identity. ASVs are reproducible across studies; OTUs are not.</p>" +
       cmd("qiime dada2 denoise-paired --i-demultiplexed-seqs trimmed.qza \\\n  --p-trunc-len-f 270 --p-trunc-len-r 220 --p-n-threads 16 \\\n  --o-table table.qza --o-representative-sequences rep-seqs.qza"),
    4: "<p>Chimeras are PCR artefacts joining two parents and typically account for 5&ndash;20% of reads. "
       "Removing them is essential or you will report organisms that do not exist.</p>",
    5: "<p>A naive Bayes classifier trained on SILVA, GTDB or Greengenes2. 16S generally resolves to genus; "
       "species-level claims from short 16S regions are usually overreach.</p>",
    6: "<p>Needed for UniFrac distances, which weight community differences by evolutionary relatedness rather "
       "than treating all taxa as equally distinct.</p>",
    7: "<p>Alpha diversity within samples, beta diversity between them, PERMANOVA for group effects, and "
       "compositionality-aware differential abundance (ANCOM-BC2, ALDEx2).</p>",
})

add("Shotgun workflow", {
    0: "<p>Standard adapter and quality trimming, with a minimum length of ~50 bp so reads remain "
       "taxonomically informative.</p>",
    1: "<p>Host DNA can exceed 90% in tissue or saliva samples. Removing it saves compute and is usually an "
       "ethical and data-sharing requirement for human studies.</p>" +
       cmd("bowtie2 -x GRCh38 -1 R1.fq.gz -2 R2.fq.gz -p 16 --very-sensitive \\\n  | samtools view -b -f 12 -F 256 - | samtools fastq -1 c1.fq.gz -2 c2.fq.gz -"),
    2: "<p>Kraken2 is k-mer based: fast and sensitive, but needs Bracken to re-estimate abundances and a "
       "confidence threshold to control false positives. MetaPhlAn uses marker genes: more precise, "
       "limited to its database.</p>" +
       cmd("kraken2 --db k2_standard --paired c1.fq.gz c2.fq.gz --threads 16 \\\n  --report k.report --confidence 0.1\nbracken -d k2_standard -i k.report -o out.species -r 150 -l S"),
    3: "<p>HUMAnN maps reads to gene families and pathways, giving measured rather than predicted function &mdash; "
       "the main advantage of shotgun over 16S.</p>" +
       cmd("humann --input c1.fq.gz --output humann/S1 --threads 16"),
    4: "<p>Assembly recovers genes and genomes absent from reference databases. MEGAHIT is memory-efficient; "
       "metaSPAdes generally produces better contigs at higher cost.</p>",
    5: "<p>Binning groups contigs into putative genomes using coverage and composition. Always assess bins with "
       "CheckM2: a high-quality MAG is &gt;90% complete with &lt;5% contamination.</p>",
    6: "<p>Diversity metrics, PERMANOVA, and compositionality-aware differential abundance. Include negative "
       "controls &mdash; the reagent 'kitome' contaminates low-biomass samples.</p>",
})

# ---------------------------------------------------------------- chapter 14
add("ONT pipeline", {
    0: "<p>POD5 files store the raw ionic current trace. Keep them if you may want to re-basecall later with an "
       "improved model &mdash; accuracy has improved substantially with each release.</p>",
    1: "<p>Dorado translates current to bases with a neural network. The <code>sup</code> (super-accurate) model "
       "is slowest but materially better; add a modification model to call 5mC natively.</p>" +
       cmd("dorado basecaller sup,5mCG_5hmCG pod5_pass/ --reference ref.fa > calls.bam"),
    2: "<p>Splits barcoded runs into per-sample files. Nanopore barcode misassignment is higher than Illumina, "
       "so use the strictest kit-appropriate settings.</p>",
    3: "<p>Report read N50 and total yield, and watch pore occupancy over time &mdash; a rapid decline usually "
       "means contaminated or degraded DNA.</p>" + cmd("NanoPlot --fastq reads.fq.gz -o qc/ --threads 8 --N50"),
    4: "<p>minimap2 with the platform-appropriate preset. Use <code>map-ont</code> for genomic DNA and "
       "<code>splice</code> for cDNA or direct RNA.</p>" +
       cmd("minimap2 -ax map-ont -t 16 --MD ref.fa reads.fq.gz | samtools sort -@4 -o ont.bam -"),
    5: "<p>Use long-read-aware tools throughout: Clair3 or DeepVariant for SNVs, Sniffles2 for SVs, modkit for "
       "methylation, Flye for assembly. GATK HaplotypeCaller will fail on ONT indel error profiles.</p>",
})

# ---------------------------------------------------------------- chapter 15
add("Bacterial hybrid assembly", {
    0: "<p>Filter long reads by length and quality, keeping roughly the best 90% and targeting ~100&times; "
       "coverage. More is not better &mdash; excess low-quality reads slow assembly and add errors.</p>" +
       cmd("filtlong --min_length 1000 --keep_percent 90 --target_bases 500000000 ont.fq.gz | gzip > filt.fq.gz"),
    1: "<p>A k-mer histogram from the short reads gives an independent genome size and heterozygosity estimate. "
       "If your assembly length differs greatly from this, something is wrong.</p>" +
       cmd("jellyfish count -C -m 21 -s 1G -t 8 <(zcat r1.fq.gz r2.fq.gz) -o reads.jf\njellyfish histo -t 8 reads.jf > reads.histo"),
    2: "<p>Flye assembles long reads directly; Unicycler combines short and long for the most reliable closed "
       "bacterial chromosomes and plasmids.</p>" +
       cmd("flye --nano-hq filt.fq.gz --out-dir asm_flye --threads 16 --genome-size 5m"),
    3: "<p>Polishing fixes residual indels, especially in homopolymers. Medaka uses the long reads; Polypolish "
       "or Pilon then applies accurate short reads. Order matters: long-read polish first.</p>" +
       cmd("medaka_consensus -i filt.fq.gz -d asm_flye/assembly.fasta -o polish -t 16\npolypolish polish/consensus.fasta aln1.sam aln2.sam > final.fasta"),
    4: "<p>Contiguity (QUAST N50) and correctness (BUSCO completeness, Merqury QV) must be reported together. "
       "A high N50 alone can hide a chimeric assembly.</p>" +
       cmd("quast.py final.fasta -o quast_out --threads 8\nbusco -i final.fasta -l bacteria_odb10 -m genome -c 16 -o busco_out"),
    5: "<p>Screen contigs for contamination from other organisms, adapters or the host. Blobtools plots of GC "
       "against coverage make foreign contigs obvious.</p>",
    6: "<p>Bakta and Prokka predict genes, rRNAs, tRNAs and CRISPR arrays and produce GFF/GenBank output ready "
       "for submission.</p>" + cmd("bakta --db /db/bakta --output annot --prefix strain1 --threads 16 final.fasta"),
})

add("Modern reference-quality assembly recipe", {
    0: "<p>HiFi reads are both long (15&ndash;25 kb) and accurate (Q30+), which makes them the ideal backbone: "
       "long enough to resolve most repeats, accurate enough to avoid a separate polishing stage.</p>",
    1: "<p>Ultra-long ONT reads (100 kb+) span the few remaining hard repeats &mdash; centromeric satellite, "
       "rDNA arrays and segmental duplications &mdash; that even HiFi cannot cross.</p>",
    2: "<p>Hi-C captures physical proximity within the nucleus, which lets you order and orient contigs into "
       "chromosomes and separate maternal from paternal haplotypes.</p>",
    3: "<p>Hifiasm and Verkko produce two haplotype-resolved assemblies rather than one collapsed mosaic, which "
       "is what modern reference standards require.</p>" +
       cmd("hifiasm -o sample.asm -t 32 --h1 hic_R1.fq.gz --h2 hic_R2.fq.gz hifi.fq.gz"),
    4: "<p>purge_dups removes false duplication from unresolved haplotypes; YaHS scaffolds with Hi-C; manual "
       "curation in PretextView fixes the remaining misjoins that no algorithm catches.</p>",
    5: "<p>Validate before annotating: Merqury QV for consensus accuracy, BUSCO for gene completeness, and "
       "read-back mapping for coverage uniformity. Annotating a broken assembly wastes months.</p>",
})


# ---------------------------------------------------------------- chapter 16 (plants)
add("Plant genome assembly", {
    0: "<p>Do this <b>before</b> spending money on sequencing. A k-mer histogram tells you the genome size, "
       "heterozygosity and (with Smudgeplot) the ploidy. Those three numbers determine your whole strategy &mdash; "
       "and whether the project is affordable at all.</p>" +
       cmd("jellyfish count -C -m 21 -s 4G -t 16 <(zcat R1.fq.gz R2.fq.gz) -o r.jf\n"
           "jellyfish histo -t 16 r.jf > r.histo\n"
           "genomescope2 -i r.histo -o gs_out -k 21 -p 2"),
    1: "<p>Assembly quality is decided at the bench. Use young etiolated (dark-grown) leaf to reduce starch and "
       "secondary metabolites, and isolate nuclei to cut the organellar fraction. Polysaccharides and phenolics "
       "inhibit library prep and shear DNA, which caps your read length.</p>",
    2: "<p>The modern standard is ~30&ndash;40&times; PacBio HiFi for the backbone, optional ONT ultra-long reads to "
       "cross the hardest repeats, and Hi-C for chromosome-scale scaffolding and haplotype phasing.</p>",
    3: "<p>Hifiasm with Hi-C integration produces two separate haplotype assemblies rather than one collapsed "
       "mosaic. For a heterozygous or clonally propagated crop this is essential &mdash; a collapsed assembly "
       "misrepresents the genome.</p>" +
       cmd("hifiasm -o crop.asm -t 48 --h1 hic_R1.fq.gz --h2 hic_R2.fq.gz hifi.fq.gz"),
    4: "<p>In heterozygous genomes the assembler often emits both haplotypes of a region as separate 'primary' "
       "contigs, inflating assembly size and duplicating BUSCOs. purge_dups detects and removes them using "
       "read-depth and self-alignment.</p>" +
       cmd("minimap2 -x map-hifi -t 32 primary.fa hifi.fq.gz | gzip > aln.paf.gz\n"
           "pbcstat aln.paf.gz && calcuts PB.stat > cutoffs\n"
           "purge_dups -2 -T cutoffs -c PB.base.cov primary.split.self.paf.gz > dups.bed"),
    5: "<p>Hi-C contact frequency decays with genomic distance, so it orders and orients contigs into "
       "chromosomes. Always validate the result against an independent genetic map or synteny with a "
       "close relative &mdash; Hi-C scaffolding does produce misjoins.</p>" +
       cmd("bwa mem -5SP -t 32 hap1.fa hic_R1.fq.gz hic_R2.fq.gz | samtools view -bh - > hic.bam\n"
           "yahs hap1.fa hic.bam -o scaffolds"),
    6: "<p>Identify and set aside plastid and mitochondrial contigs (very high coverage, distinctive GC), and "
       "screen for microbial contamination with blobtools. Leaving organellar contigs in a nuclear assembly "
       "corrupts gene counts and BUSCO scores.</p>",
    7: "<p>Repeat-mask <i>before</i> gene prediction, or the predictor will annotate transposon ORFs as genes. "
       "EDTA builds a species-specific TE library; then BRAKER3 or Helixer predicts genes using RNA-seq and "
       "protein evidence.</p>" +
       cmd("EDTA.pl --genome scaffolds.fa --species others --step all --anno 1 --threads 32\n"
           "braker.pl --genome=scaffolds.fa.masked --bam=rnaseq.bam --threads=32"),
    8: "<p>Report contiguity and correctness together: BUSCO against embryophyta_odb10, Merqury QV, and the "
       "plant-specific LTR Assembly Index. Interpret duplicated BUSCOs against the expected ploidy &mdash; in a "
       "polyploid, duplication is the biology, not an error.</p>" +
       cmd("busco -i scaffolds.fa -l embryophyta_odb10 -m genome -c 32 -o busco_out\n"
           "LAI -genome scaffolds.fa -intact intact.gff3 -all raw.out"),
})
