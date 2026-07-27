"""Chapter 16: Plant & crop genomics."""
from engine import *


def plants():
    b = [h1("16. Plant &amp; crop genomics",
            "Why plant genomes break human-centric pipelines &mdash; polyploidy, huge repetitive genomes, "
            "heterozygosity and organelles &mdash; and the tools and designs that handle them.")]

    b.append(note("<p>Almost every default in mainstream NGS software assumes a small, diploid, "
                  "repeat-poor, well-annotated genome. Plants violate all four assumptions at once. "
                  "This chapter is about what changes, and what to do instead. Everything in chapters 1&ndash;15 "
                  "still applies &mdash; this is the delta.</p>", "key", "Why a separate chapter"))

    b.append(h2("16.1 What makes plant genomes hard"))
    b.append(table(["Property", "Human", "Typical plant", "Consequence for analysis"], [
        ["Genome size", "3.1 Gb", "125 Mb (<i>Arabidopsis</i>) to 16 Gb (wheat) to 150 Gb (<i>Paris japonica</i>)",
         "Compute and storage scale accordingly; some genomes are simply infeasible to assemble cheaply"],
        ["Ploidy", "Diploid (2n)", "Diploid, tetraploid, hexaploid, or higher",
         "Genotype models that assume 0/1 heterozygotes are wrong"],
        ["Repeat content", "~50%", "60&ndash;85% (maize ~85%, wheat ~85%)",
         "Short reads multi-map; assemblies fragment; alignment MAPQ collapses"],
        ["Heterozygosity", "~0.1%", "0.1% (inbred lines) to &gt;5% (outcrossing, clonal crops)",
         "High heterozygosity breaks collapsed assemblies into duplicated haplotigs"],
        ["Organelles", "Mitochondria only", "Chloroplast + mitochondrion, at very high copy number",
         "Can be 5&ndash;30% of total reads; also NUMTs/NUPTs confuse variant callers"],
        ["Gene families", "Moderate", "Massively expanded (NLR resistance genes, P450s)",
         "Paralogues masquerade as alleles; reference bias is severe"],
        ["Structural variation", "Moderate", "Extensive presence/absence variation (PAV)",
         "A single reference genome cannot represent the species &rarr; pangenomes"],
        ["Annotation quality", "Excellent", "Variable, often fragmentary",
         "RNA-seq quantification depends on annotation you may have to build yourself"],
    ]))

    b.append(figure("plant_genome_sizes.svg",
        "Plant genome size spans two orders of magnitude, and the large ones are overwhelmingly repetitive. "
        "Bread wheat is roughly five times the human genome and 85% repeat &mdash; which is why short reads alone "
        "cannot assemble it.",
        note_="Approximate published values.", width=620))

    b.append(h2("16.2 Ploidy: the central complication"))
    b.append(p("Ploidy determines the genotype model, and getting it wrong silently corrupts variant calls. "
               "In a diploid, a heterozygous site shows ~50% alternate reads. In an autotetraploid, the possible "
               "allele dosages are 0, 0.25, 0.5, 0.75 and 1 &mdash; so a caller restricted to diploid genotypes will "
               "force a 25% site to either hom-ref or het, both of which are wrong."))
    b.append(kv([
        ("Diploid (2n)", "<i>Arabidopsis</i>, rice, grape, tomato, maize. Standard tools work."),
        ("Autopolyploid", "Multiple copies of the <i>same</i> genome &mdash; potato (4x), alfalfa (4x), sugarcane (up to 12x). "
                          "Alleles segregate among all copies; dosage matters."),
        ("Allopolyploid", "Combined genomes from different species &mdash; bread wheat (AABBDD, 6x), cotton (AADD), "
                          "oilseed rape (AACC). Each subgenome is nearly a separate species."),
        ("Homoeologue", "A gene copy in a different subgenome of an allopolyploid. The commonest source of "
                        "false variants: reads from subgenome B mismapping to subgenome A."),
        ("Dosage / allele balance", "In polyploids the fraction of alt reads estimates copy number, not just presence."),
    ]))
    b.append(note("<p><b>The allopolyploid trap.</b> In wheat, the A, B and D subgenomes are ~95&ndash;98% identical in "
                  "coding regions. A short read from the D genome will happily align to the A genome with a couple of "
                  "mismatches, producing a confident-looking heterozygous SNP that is actually a fixed difference "
                  "between subgenomes &mdash; a <b>homoeologous SNP</b>. Filter hard on MAPQ, use the full reference "
                  "including all subgenomes, and treat sites with ~33%/67% allele fractions with suspicion.</p>",
                  "warn"))
    b.append(figure("ploidy_allele_fraction.svg",
        "Why ploidy must be set explicitly. A diploid heterozygote sits at 50% alternate reads, but a tetraploid "
        "has three possible dosages and a hexaploid five. A caller locked to a diploid model forces every one of "
        "them to 0/1 or 0/0.",
        note_=SIM, width=700))

    b.append(h3("Calling variants with the correct ploidy"))
    b.append(code('''
# GATK - set sample ploidy explicitly (default is 2)
gatk HaplotypeCaller \\
  -R refs/potato_DM_v6.1.fa \\
  -I 03_aligned/sample1.markdup.bam \\
  -O 04_variants/sample1.vcf.gz \\
  -ploidy 4                      # autotetraploid potato

# bcftools - same idea
bcftools mpileup -f refs/genome.fa sample.bam -Ou \\
  | bcftools call -m --ploidy 4 -v -Oz -o calls.vcf.gz

# FreeBayes - explicit ploidy, and pooled samples if needed
freebayes -f refs/genome.fa --ploidy 4 sample.bam > calls.vcf
freebayes -f refs/genome.fa --ploidy 2 --pooled-discrete \\
          --min-alternate-fraction 0.05 pool.bam > pool.vcf

# Polyploid-aware dosage callers
# updog / fitPoly / polyRAD (R) estimate allele dosage from read counts
''', "bash"))
    b.append(out('''
# Diploid call at an autotetraploid locus (WRONG)
chr01  184023  .  G  A  912  PASS  DP=88  GT:AD:DP  0/1:66,22:88

# Same site called with -ploidy 4 (CORRECT: one alt copy of four = simplex)
chr01  184023  .  G  A  902  PASS  DP=88  GT:AD:DP  0/0/0/1:66,22:88
'''))
    b.append(p("The read support (66 ref, 22 alt &asymp; 25%) is the giveaway. Only the tetraploid model can express "
               "'one copy in four'. Downstream, dosage genotypes are what GWAS and genomic selection in polyploid "
               "crops actually need."))

    b.append(h2("16.3 Reference genomes and annotation"))
    b.append(p("There is no Ensembl-for-everything in the plant world, but the resources are good and free. "
               "Always record the exact assembly version &mdash; plant references are revised frequently and "
               "coordinates shift between releases far more than in human."))
    b.append(table(["Resource", "What it holds", "URL"], [
        ["<b>Ensembl Plants</b>", "Genomes, annotation, variation, comparative genomics for ~150 species", "plants.ensembl.org"],
        ["<b>Phytozome</b> (JGI)", "Curated plant genomes with gene families and expression", "phytozome-next.jgi.doe.gov"],
        ["<b>NCBI Genome / RefSeq</b>", "Assemblies and annotation for most sequenced plants", "ncbi.nlm.nih.gov/genome"],
        ["<b>Gramene</b>", "Comparative genomics and pathways for crops", "gramene.org"],
        ["<b>TAIR / Araport</b>", "<i>Arabidopsis thaliana</i> gold-standard annotation", "arabidopsis.org"],
        ["<b>MaizeGDB, Sol Genomics, URGI, Rice SNP-Seek</b>", "Species/clade-specific portals with germplasm data",
         "maizegdb.org &middot; solgenomics.net &middot; urgi.versailles.inrae.fr"],
        ["<b>Plant Pangenomes</b>", "Graph references capturing presence/absence variation", "e.g. the maize NAM, tomato, rice pangenomes"],
    ]))
    b.append(code('''
# Download a reference from Ensembl Plants (rice example)
BASE=ftp://ftp.ensemblgenomes.org/pub/plants/release-58
wget ${BASE}/fasta/oryza_sativa/dna/Oryza_sativa.IRGSP-1.0.dna.toplevel.fa.gz
wget ${BASE}/gtf/oryza_sativa/Oryza_sativa.IRGSP-1.0.58.gtf.gz
gunzip *.gz

samtools faidx Oryza_sativa.IRGSP-1.0.dna.toplevel.fa
cut -f1,2 Oryza_sativa.IRGSP-1.0.dna.toplevel.fa.fai
''', "bash"))
    b.append(out('''
1       43270923
2       35937250
3       36413819
...
Mt      490520
Pt      134525
'''))
    b.append(note("<p>Note <code>Mt</code> and <code>Pt</code> &mdash; the mitochondrion and plastid (chloroplast). "
                  "Keep them in the reference so organellar reads have somewhere correct to map, then exclude them "
                  "from nuclear analyses. If you omit them, those reads scatter across the nuclear genome as "
                  "false variants.</p>", "tip"))

    b.append(h2("16.4 Organelles: a feature, not just noise"))
    b.append(p("A leaf cell contains one nucleus but hundreds of chloroplasts. Total-DNA sequencing of leaf tissue "
               "therefore yields a large organellar fraction &mdash; wasteful if you want nuclear variants, but a free "
               "gift if you want phylogenetics or barcoding."))
    b.append(code('''
# How much of the library is organellar?
samtools idxstats sample.bam | awk '{t+=$3} $1=="Pt"{p=$3} $1=="Mt"{m=$3} \\
  END{printf "plastid %.1f%%  mito %.1f%%\\n", 100*p/t, 100*m/t}'

# Exclude organelles from nuclear variant calling
samtools idxstats sample.bam | cut -f1 | grep -vE '^(Mt|Pt|\\*)$' > nuclear.chroms
samtools view -b sample.bam $(cat nuclear.chroms | tr '\\n' ' ') > nuclear.bam

# ...or assemble the chloroplast from the same data (it is high-coverage and circular)
getorganelle_from_reads.py -1 R1.fq.gz -2 R2.fq.gz -o cp_out -R 15 -k 21,45,65,85,105 -F embplant_pt

# Annotate the plastome
# GeSeq (web) or:
cpgavas2 -in chloroplast.fasta -out cp_annot
''', "bash"))
    b.append(out('''
plastid 18.4%  mito 3.1%

GetOrganelle: Result status: circular genome
Writing GRAPH format to cp_out/embplant_pt.K105.complete.graph1.1.path_sequence.fasta
Total cost: 412.8 s
'''))
    b.append(ul([
        "<b>NUMTs / NUPTs</b> are organellar fragments integrated into the nuclear genome. Reads from the real "
        "organelle mismap to them (or vice versa), creating false heteroplasmy and false nuclear variants. "
        "Keeping the organellar sequences in the reference is the simplest mitigation.",
        "<b>Chloroplast genomes are ~150 kb, circular and maternally inherited</b> in most angiosperms &mdash; ideal for "
        "phylogenetics, DNA barcoding (<code>rbcL</code>, <code>matK</code>, <code>trnH-psbA</code>) and tracing crop "
        "domestication.",
        "<b>Plant mitochondrial genomes are large, repetitive and structurally dynamic</b> &mdash; far harder to assemble "
        "than animal mtDNA, and often exist as multiple recombining isoforms.",
    ]))

    b.append(h2("16.5 Assembling a plant genome"))
    b.append(p("Plant assembly is the hardest routine task in genomics: huge, repeat-dense, often polyploid and "
               "heterozygous. The modern recipe is HiFi plus Hi-C, and the key extra step is handling haplotypes."))
    b.append(flow("Plant genome assembly", [
        ("Estimate genome size, ploidy and heterozygosity first",
         "flow cytometry + k-mer analysis (GenomeScope2, Smudgeplot)"),
        ("Choose tissue and extraction carefully",
         "young etiolated leaf; nuclei isolation reduces organellar and polysaccharide contamination"),
        ("Sequence HiFi (+ ONT ultra-long) and Hi-C",
         "30&ndash;40&times; HiFi is the practical target for most crops"),
        ("Assemble haplotype-aware",
         "hifiasm (with Hi-C integration) or Verkko"),
        ("Purge duplicate haplotigs",
         "purge_dups &mdash; essential for heterozygous or clonal genomes"),
        ("Scaffold to chromosomes",
         "Hi-C with YaHS or SALSA2; validate against a genetic map"),
        ("Separate organelles and contaminants",
         "identify plastid/mito contigs; blobtools for microbial contamination"),
        ("Annotate repeats, then genes",
         "EDTA for TEs, then BRAKER3/Helixer with RNA-seq and protein evidence"),
        ("Assess",
         "BUSCO embryophyta/viridiplantae, LAI, Merqury QV, synteny to a relative"),
    ]))
    b.append(code('''
# --- Genome size, heterozygosity and ploidy from k-mers, BEFORE assembling ---
mamba create -n plant-asm -y jellyfish genomescope2 smudgeplot hifiasm purge_dups yahs \\
                             edta busco quast merqury minimap2 samtools

jellyfish count -C -m 21 -s 4G -t 16 <(zcat illumina_R1.fq.gz illumina_R2.fq.gz) -o r.jf
jellyfish histo -t 16 r.jf > r.histo
genomescope2 -i r.histo -o gs_out -k 21 -p 2      # -p 2 diploid, -p 4 tetraploid

# Ploidy check when you are not sure
smudgeplot.py hetkmers -o kmer_pairs < kmer_dump.tsv
smudgeplot.py plot kmer_pairs_coverages.tsv -o smudge
''', "bash"))
    b.append(out('''
GenomeScope2 summary
property                 min           max
Homozygous (aa)          97.8412%      97.9021%
Heterozygous (ab)        2.0979%       2.1588%
Genome Haploid Length    782,441,203   784,110,882
Genome Repeat Length     498,220,114   499,281,004   (63.6%)
Model Fit                96.4112%      97.2210%
'''))
    b.append(note("<p>Read that before you spend money. 2.1% heterozygosity is high &mdash; a collapsed assembly will "
                  "be riddled with duplicated haplotigs, so plan for haplotype-resolved assembly and "
                  "<code>purge_dups</code>. 64% repeat content tells you short reads alone will never work.</p>", "key"))
    b.append(code('''
# --- Haplotype-resolved assembly with Hi-C ---
hifiasm -o crop.asm -t 48 --h1 hic_R1.fq.gz --h2 hic_R2.fq.gz hifi.fq.gz
awk '/^S/{print ">"$2"\\n"$3}' crop.asm.hic.hap1.p_ctg.gfa > hap1.fa
awk '/^S/{print ">"$2"\\n"$3}' crop.asm.hic.hap2.p_ctg.gfa > hap2.fa

# --- Purge haplotigs from a collapsed (primary) assembly ---
minimap2 -x map-hifi -t 32 primary.fa hifi.fq.gz | gzip > aln.paf.gz
pbcstat aln.paf.gz && calcuts PB.stat > cutoffs
purge_dups -2 -T cutoffs -c PB.base.cov primary.split.self.paf.gz > dups.bed
get_seqs -e dups.bed primary.fa

# --- Hi-C scaffolding ---
bwa index hap1.fa
bwa mem -5SP -t 32 hap1.fa hic_R1.fq.gz hic_R2.fq.gz | samtools view -bh - > hic.bam
yahs hap1.fa hic.bam -o scaffolds

# --- Repeat annotation (do this BEFORE gene prediction) ---
EDTA.pl --genome scaffolds_final.fa --species others --step all --anno 1 --threads 32

# --- Gene prediction with RNA-seq + protein evidence ---
braker.pl --genome=scaffolds_final.fa.masked --bam=rnaseq.bam \\
          --prot_seq=viridiplantae_odb10.fa --threads=32 --species=mycrop

# --- Assessment ---
busco -i scaffolds_final.fa -l embryophyta_odb10 -m genome -c 32 -o busco_out
quast.py scaffolds_final.fa -o quast_out --threads 16
''', "bash"))
    b.append(out('''
BUSCO  C:98.1%[S:95.2%,D:2.9%],F:0.8%,M:1.1%,n:1614   (embryophyta_odb10)

LTR Assembly Index (LAI): 21.4   -> "reference quality" (>20)
Merqury QV: 48.2   Completeness: 98.71%
'''))
    b.append(table(["Metric", "What it means for plants", "Target"], [
        ["<b>BUSCO (embryophyta_odb10)</b>", "Gene-space completeness against 1,614 land-plant orthologues", "&gt;95% complete"],
        ["<b>Duplicated BUSCOs</b>", "In a diploid, high duplication means unpurged haplotigs. In a polyploid, "
                                     "duplication is <i>expected</i> (~2&times; for tetraploid)", "Interpret against ploidy"],
        ["<b>LAI (LTR Assembly Index)</b>", "How well repetitive LTR regions are assembled &mdash; a plant-specific metric "
                                            "that N50 cannot capture", "&gt;10 draft, &gt;20 reference quality"],
        ["<b>Merqury QV</b>", "k-mer based consensus accuracy", "&gt;Q40"],
        ["<b>Synteny to a relative</b>", "Chromosome-scale correctness; catches misjoins Hi-C alone misses", "Collinear blocks"],
    ]))
    b.append(note("<p><b>Do not judge a polyploid assembly by duplicated BUSCOs alone.</b> A hexaploid wheat assembly "
                  "should show high duplication &mdash; that is the biology, not an error. Always state the expected "
                  "ploidy when reporting BUSCO for plants.</p>", "warn"))

    b.append(h2("16.6 Plant RNA-seq: what changes"))
    b.append(p("The workflow from chapter 9 applies directly, with a few plant-specific traps."))
    b.append(ol([
        "<b>rRNA and chloroplast RNA dominate.</b> In photosynthetic tissue, rRNA plus plastid transcripts "
        "(especially <code>rbcL</code>) can consume most of a library. Use polyA selection where possible, and if "
        "you use ribo-depletion make sure the kit targets plant (and organellar) rRNA.",
        "<b>Annotation is often incomplete.</b> For a non-model species, build a transcriptome-guided annotation with "
        "StringTie before quantifying, or use a reference-free approach (Trinity + Salmon).",
        "<b>Homoeologue quantification in polyploids.</b> Reads must be assigned to the correct subgenome copy. "
        "Use the complete polyploid reference (all subgenomes), keep multi-mapping information "
        "(Salmon/kallisto handle this probabilistically), and validate on known subgenome-specific genes.",
        "<b>Circadian and developmental timing dominate variance.</b> Sample at a fixed time of day &mdash; a two-hour "
        "difference in harvest time can outweigh your treatment effect. Record it as a covariate.",
        "<b>Tissue is rarely homogeneous.</b> A 'leaf' sample mixes mesophyll, epidermis and vasculature; consider "
        "single-cell or laser capture if cell-type resolution matters.",
        "<b>Secondary metabolites and polysaccharides</b> complicate RNA extraction in many species &mdash; expect "
        "lower RIN and check for 3&prime; bias.",
    ]))
    b.append(code('''
# Build an annotation for a species with poor GTF, then quantify
hisat2-build -p 16 genome.fa genome_idx
hisat2 -x genome_idx -1 R1.fq.gz -2 R2.fq.gz --dta -p 16 | samtools sort -@4 -o s1.bam -
stringtie s1.bam -o s1.gtf -p 16
ls *.gtf > mergelist.txt && stringtie --merge -o merged.gtf mergelist.txt
gffread -w transcripts.fa -g genome.fa merged.gtf

salmon index -t transcripts.fa -i salmon_idx -k 31 -p 16
salmon quant -i salmon_idx -l A -1 R1.fq.gz -2 R2.fq.gz --validateMappings -p 16 -o quant/S1

# Check organellar contamination of an RNA library
samtools idxstats s1.bam | awk '$1=="Pt"||$1=="Mt"{s+=$3} {t+=$3} END{printf "organellar %.1f%%\\n",100*s/t}'
''', "bash"))
    b.append(out('''
organellar 34.2%
'''))
    b.append(p("34% of the library spent on organelles means you effectively paid for a third less nuclear data. "
               "Report it, account for it in normalisation, and fix the library prep next time."))

    b.append(h2("16.7 Genotyping populations: GBS, RAD and skim sequencing"))
    b.append(p("Plant breeding and genetics usually need thousands of individuals genotyped cheaply, not a handful "
               "sequenced deeply. Reduced-representation methods sample a consistent subset of the genome per "
               "individual at a fraction of WGS cost."))
    b.append(table(["Method", "How it works", "Markers", "Best for"], [
        ["<b>GBS</b>", "Restriction digest (ApeKI etc.) + barcoded adapters, highly multiplexed", "10k&ndash;100k SNPs",
         "Large breeding populations, cheapest per sample"],
        ["<b>ddRAD</b>", "Double restriction digest + size selection", "10k&ndash;100k SNPs", "Population genetics, reproducible loci"],
        ["<b>Skim / low-coverage WGS</b>", "0.1&ndash;1&times; WGS on every individual, then impute", "Genome-wide",
         "Populations with a good reference and haplotype panel"],
        ["<b>Targeted capture / amplicon</b>", "Probes or primers for chosen loci", "Hundreds to thousands",
         "Marker-assisted selection, known QTLs"],
        ["<b>SNP arrays</b>", "Fixed set of assayed SNPs", "5k&ndash;800k", "Routine breeding, highly reproducible (not sequencing)"],
    ]))
    b.append(code('''
# TASSEL-GBS pipeline (reference-based)
run_pipeline.pl -Xmx64g -fork1 \\
  -GBSSeqToTagDBPlugin -e ApeKI -i fastq/ -db gbs.db \\
  -k keyfile.txt -kmerLength 64 -minKmerL 20 -mnQS 20 -endPlugin -runfork1

run_pipeline.pl -Xmx64g -fork1 -TagExportToFastqPlugin -db gbs.db \\
  -o tags.fa.gz -c 5 -endPlugin -runfork1
bwa mem -t 16 refs/genome.fa tags.fa.gz > tags.sam
run_pipeline.pl -Xmx64g -fork1 -SAMToGBSdbPlugin -i tags.sam -db gbs.db -endPlugin -runfork1
run_pipeline.pl -Xmx64g -fork1 -DiscoverySNPCallerPluginV2 -db gbs.db -endPlugin -runfork1
run_pipeline.pl -Xmx64g -fork1 -ProductionSNPCallerPluginV2 -db gbs.db \\
  -e ApeKI -i fastq/ -k keyfile.txt -o gbs_snps.vcf -endPlugin -runfork1

# Or Stacks, for RAD data without a reference
denovo_map.pl -T 16 -M 3 -o stacks_out --popmap popmap.txt --samples samples/

# Filter a population VCF
vcftools --vcf gbs_snps.vcf --max-missing 0.8 --maf 0.05 --minDP 5 \\
         --recode --out gbs_filtered

# Impute missing genotypes (essential for GBS and skim-seq)
beagle gt=gbs_filtered.recode.vcf out=imputed nthreads=16
''', "bash"))
    b.append(out('''
After filtering, kept 384 out of 384 Individuals
After filtering, kept 41,882 out of a possible 218,404 Sites
'''))
    b.append(note("<p>GBS data is <b>sparse by design</b>: any given locus is sequenced in only some individuals, so "
                  "50&ndash;80% missing data before filtering is normal, not a failure. Filter on call rate and MAF, "
                  "then impute. Judge quality by the number of markers retained and their distribution across "
                  "chromosomes, not by per-sample depth.</p>", "tip"))

    b.append(h2("16.8 From markers to biology: GWAS and genomic selection"))
    b.append(p("The two workhorse applications in crop genomics. Both need a genotype matrix, phenotypes measured "
               "across a proper field design, and correction for population structure."))
    b.append(code('''
# --- GWAS with GEMMA (mixed linear model, controls for relatedness) ---
plink --vcf imputed.vcf.gz --make-bed --out geno --allow-extra-chr --double-id
gemma -bfile geno -gk 1 -o kinship                 # centred relatedness matrix
gemma -bfile geno -k output/kinship.cXX.txt -lmm 4 -o gwas_yield

# --- GAPIT / rrBLUP in R ---
# GWAS (GAPIT, several models incl. BLINK and FarmCPU)
library(GAPIT3)
GAPIT(Y = pheno, GD = geno, GM = map, PCA.total = 3, model = c("MLM", "BLINK"))

# Genomic selection: predict breeding values for untested lines
library(rrBLUP)
ans  <- mixed.solve(y = pheno$yield, Z = M)        # M = centred marker matrix
gebv <- M_test %*% ans$u                            # genomic estimated breeding values
''', "bash"))
    b.append(out('''
chr   rs           ps        n_miss  allele1  allele0  af      beta      se       p_wald
1     S1_2841002   2841002   4       A        G        0.284   0.4122    0.0881   2.14e-06
2     S2_18820114  18820114  2       T        C        0.412   -0.3801   0.0904   2.88e-05
5     S5_4102881   4102881   0       C        T        0.188   0.5210    0.1102   2.41e-06
'''))
    b.append(ul([
        "<b>Always correct for population structure</b> (PCA covariates + kinship matrix). Crop panels are full of "
        "subpopulation structure, and an uncorrected GWAS returns mostly false positives.",
        "<b>Use a proper field design</b> &mdash; replicated, randomised, with spatial correction. Phenotype error is "
        "usually the limiting factor, not genotyping.",
        "<b>Multi-environment trials.</b> Genotype &times; environment interaction is often larger than the genotype "
        "effect; a QTL found in one location may not replicate in another.",
        "<b>Significance thresholds:</b> Bonferroni is very conservative with LD-correlated markers; use permutation "
        "or an effective-number-of-tests correction, and always show a QQ plot.",
        "<b>Genomic selection needs a training population</b> related to your breeding material; prediction accuracy "
        "decays as relatedness drops.",
    ]))

    b.append(h2("16.9 Pangenomes: one reference is not enough"))
    b.append(p("Plant species carry extensive <b>presence/absence variation</b> &mdash; genes present in some accessions "
               "and entirely absent in others. In maize, any single genome contains only a fraction of the species' "
               "gene content. Mapping everything to one reference therefore discards real biology and creates "
               "reference bias."))
    b.append(kv([
        ("Core genes", "Present in all accessions &mdash; usually essential housekeeping functions."),
        ("Shell / dispensable genes", "Present in some accessions; often stress response, disease resistance, adaptation."),
        ("PAV", "Presence/absence variation &mdash; whole genes missing from a genome, not merely mutated."),
        ("Graph reference", "A genome represented as a graph of alternative paths rather than one linear sequence."),
    ]))
    b.append(code('''
# Build a pangenome graph from multiple assemblies
minigraph -cxggs -t 32 ref.fa asm1.fa asm2.fa asm3.fa > pangenome.gfa

# Or the PanGenome Graph Builder for a fully open, base-level graph
pggb -i all_assemblies.fa.gz -o pggb_out -n 10 -t 32 -p 90 -s 5000

# Map short reads to the graph and genotype
vg autoindex --workflow giraffe -g pangenome.gfa -p idx
vg giraffe -Z idx.giraffe.gbz -f R1.fq.gz -f R2.fq.gz -t 16 > mapped.gam
vg call idx.giraffe.gbz -k mapped.pack > graph_calls.vcf
''', "bash"))
    b.append(note("<p>Graph-based mapping measurably reduces reference bias and recovers variants in divergent "
                  "regions, and pangenome resources now exist for maize, rice, tomato, soybean, wheat and barley. "
                  "The tooling is heavier than linear mapping, so start linear, and move to a graph when "
                  "reference bias is demonstrably limiting your question.</p>", "note"))

    b.append(h2("16.10 Plant-specific pitfalls"))
    b.append(ol([
        "<b>Using default diploid settings on a polyploid.</b> The single most common error. Set <code>-ploidy</code> "
        "explicitly and use dosage-aware callers.",
        "<b>Ignoring organelles.</b> Leaving Mt/Pt out of the reference scatters those reads into the nuclear genome "
        "as false variants.",
        "<b>Treating homoeologous SNPs as real variants</b> in allopolyploids. Filter on MAPQ and be suspicious of "
        "consistent one-third / two-third allele fractions.",
        "<b>Judging a polyploid assembly by duplicated BUSCOs.</b> High duplication is expected biology.",
        "<b>Assuming annotation is complete.</b> Non-model plant GTFs miss genes; build your own with RNA-seq.",
        "<b>Under-filtering GBS data</b>, or panicking at 70% missingness &mdash; which is normal for the method.",
        "<b>Running GWAS without structure correction</b>, then reporting the resulting Manhattan plot.",
        "<b>Sampling at inconsistent times of day</b> for expression work.",
        "<b>Forgetting that field trials need replication and spatial models</b> &mdash; genomics cannot rescue a bad "
        "phenotype.",
        "<b>Assuming one reference represents the species.</b> Consider a pangenome for diverse germplasm.",
    ]))

    b.append(h2("16.11 A worked mini-project"))
    b.append(p("<b>Question:</b> find SNPs associated with grain yield in a 300-line rice diversity panel."))
    b.append(ol([
        "<b>Data:</b> public rice GBS or 3K Rice Genomes data (SNP-Seek, rice.hzau.edu.cn / IRRI), plus phenotypes "
        "from a replicated multi-location trial.",
        "<b>Reference:</b> IRGSP-1.0 from Ensembl Plants; keep Mt and Pt in the FASTA.",
        "<b>Process:</b> fastp &rarr; BWA-MEM &rarr; MarkDuplicates &rarr; restrict to nuclear chromosomes &rarr; "
        "<code>bcftools call --ploidy 2</code> (rice is diploid) &rarr; normalise.",
        "<b>Filter:</b> <code>vcftools --max-missing 0.9 --maf 0.05 --minQ 30</code>, then Beagle imputation.",
        "<b>Structure:</b> PCA and ADMIXTURE &mdash; rice panels separate strongly into indica/japonica, which you "
        "must model.",
        "<b>GWAS:</b> GEMMA mixed model with kinship + 3 PCs; produce Manhattan and QQ plots.",
        "<b>Interpret:</b> check hits against known yield loci (e.g. <i>Gn1a</i>, <i>GS3</i>, <i>DEP1</i>), and look at "
        "LD around the peak to define a candidate interval.",
        "<b>Deliverable:</b> a Manhattan plot, a QQ plot with the genomic inflation factor &lambda;, and a table of "
        "candidate genes with supporting literature.",
    ]))
    b.append(note("<p>A QQ plot that lifts off the diagonal along its whole length (&lambda; &gt; 1.1) means "
                  "uncorrected population structure, not thousands of real associations. Fix the model before "
                  "interpreting a single hit.</p>", "warn"))
    return write_page("plants.html", "16. Plant &amp; crop genomics", "".join(b),
                      "Plant and crop genomics: polyploidy, large repetitive genomes, GBS, GWAS and pangenomes.")


if __name__ == "__main__":
    print("wrote", plants())
