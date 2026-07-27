"""Home + chapters 1-4."""
from engine import *


def home():
    b = []
    b.append('<div class="hero">' + h1(
        "A complete, free course in Next-Generation Sequencing analysis",
        "Every major NGS technique &mdash; explained with the underlying biology, the decision logic, the exact "
        "commands with every flag, the input and output file formats, and what real tool output looks like. "
        "Written for students and wet-lab scientists who want to analyse their own data. No signup, no paywall.") +
        '<div class="btnrow"><a class="btn" href="basics.html">Start Chapter 1 &rarr;</a>'
        '<a class="btn ghost" href="cheatsheet.html">Command cheat sheet</a>'
        '<a class="btn ghost" href="projects.html">Practice projects</a></div>'
        '<div style="margin-top:18px">'
        '<span class="pill">19 chapters</span><span class="pill">200+ runnable commands</span>'
        '<span class="pill">18 interactive flowcharts</span><span class="pill">Real output samples</span>'
        '<span class="pill">Illumina &amp; long read</span><span class="pill">Works offline</span></div></div>')

    b.append(h2("Who this is for"))
    b.append(p("You are a biology, biotech, genetics or medical student &mdash; or a wet-lab scientist &mdash; "
               "who has sequencing data (or will soon) and wants to analyse it yourself. You need no prior "
               "programming experience. Chapter 4 teaches you the Linux you actually need, and every chapter after "
               "that gives you copy-paste commands with an explanation of every single flag. Most worked examples "
               "use human data because those reference resources are the best documented, but the methods are "
               "species-agnostic &mdash; and chapter 16 covers what changes for plants and crops, where polyploidy "
               "and genome size break the usual defaults."))

    b.append(note(
        "<p><b>How to use this course.</b> Read a chapter, then run its commands on the small public dataset "
        "linked in <a href='projects.html'>Practice projects</a>. Do not just read &mdash; NGS is a motor skill. "
        "Budget roughly 9&ndash;13 weeks at 6 hours/week to finish everything.</p>", "tip", "Study method"))

    b.append(h2("The universal NGS flow"))
    b.append(p("Almost every NGS experiment &mdash; DNA, RNA, ChIP, methylation, microbiome &mdash; follows the same "
               "seven-stage skeleton. Learn the skeleton once and each new assay becomes a variation on it."))
    b.append(flow("Universal NGS analysis skeleton", [
        ("Experimental design", "replicates, depth, read length, controls &mdash; decided BEFORE sequencing"),
        ("Raw data", "FASTQ files from the sequencer + sample sheet"),
        ("Quality control", "FastQC / MultiQC &rarr; decide if data is usable"),
        ("Read processing", "adapter + quality trimming, deduplication, filtering"),
        ("Alignment or quantification", "map to reference genome, or assemble de novo"),
        ("Assay-specific analysis", "variants / counts / peaks / methylation / taxa"),
        ("Biological interpretation", "annotation, statistics, enrichment, visualisation, report"),
    ]))

    b.append(h2("Pick your track"))
    b.append(cards([
        ("&#129516;", "Foundations", "Sequencing chemistry, platforms, read anatomy, file formats and the Linux toolkit.", "basics.html"),
        ("&#129514;", "DNA variants", "Germline and somatic SNV/indel calling, GATK best practices, filtering, annotation.", "variants.html"),
        ("&#128202;", "RNA-seq", "Bulk differential expression from FASTQ to volcano plot with DESeq2.", "rnaseq.html"),
        ("&#129440;", "Single-cell", "10x Genomics, Cell Ranger, Scanpy/Seurat, clustering and cell typing.", "scrnaseq.html"),
        ("&#127756;", "Epigenomics", "ChIP-seq, ATAC-seq, CUT&amp;RUN peak calling and motif analysis.", "epigenomics.html"),
        ("&#129429;", "Methylation", "Bisulfite conversion, Bismark, differentially methylated regions.", "methylation.html"),
        ("&#129440;", "Metagenomics", "16S and shotgun microbiome profiling, taxonomy and function.", "metagenomics.html"),
        ("&#128300;", "Long reads", "Nanopore and PacBio: basecalling, assembly, structural variants.", "longread.html"),
        ("&#127793;", "Plants &amp; crops", "Polyploidy, huge repetitive genomes, GBS, GWAS, genomic selection and pangenomes.", "plants.html"),
        ("&#9881;", "Pipelines", "Turn your commands into reproducible Nextflow and Snakemake workflows.", "pipelines.html"),
    ]))

    b.append(h2("Suggested 11-week roadmap"))
    b.append(table(["Week", "Chapters", "What you should be able to do at the end"], [
        ["1", "1&ndash;2", "Explain SBS chemistry, choose a platform and read length for a given question"],
        ["2", "3&ndash;4", "Read/convert FASTQ, SAM, BAM, VCF, BED, GTF; navigate Linux; install tools with conda"],
        ["3", "5&ndash;6", "Run QC, interpret every FastQC module, trim adapters, align reads and QC a BAM"],
        ["4", "7", "Produce a filtered, annotated germline VCF using GATK best practices"],
        ["5", "8 + 17", "Call CNVs/SVs; understand multiple testing, FDR, normalisation and power"],
        ["6", "9", "Run a full bulk RNA-seq DE analysis and defend the statistics"],
        ["7", "10", "Process a 10x dataset end to end and annotate cell types"],
        ["8", "11&ndash;12", "Call ATAC/ChIP peaks with proper controls; analyse methylation"],
        ["9", "13&ndash;15", "Profile a microbiome; assemble a small genome; handle long reads"],
        ["10", "16", "Handle a polyploid genome, run a GBS/GWAS workflow, understand pangenomes"],
        ["11", "18&ndash;19", "Wrap everything into a Nextflow pipeline and finish a portfolio project"],
    ]))

    b.append(h2("Ten rules that prevent most beginner disasters"))
    b.append(ol([
        "<b>Never overwrite raw data.</b> Keep FASTQ read-only (<code>chmod 444</code>) and work on copies.",
        "<b>Write down the reference build.</b> GRCh37 and GRCh38 coordinates are different; mixing them silently corrupts everything.",
        "<b>One reference, one annotation, one pipeline</b> for all samples in a comparison.",
        "<b>QC before and after every step.</b> Garbage in, confidently-formatted garbage out.",
        "<b>Test on a subset first.</b> <code>head -400000 in.fastq</code> gives you 100k reads to debug on in seconds.",
        "<b>Record versions.</b> <code>conda env export &gt; env.yml</code>. Results change between tool versions.",
        "<b>Biological replicates &gt; sequencing depth</b> for any differential analysis. Three minimum, six is comfortable.",
        "<b>Batch = the enemy.</b> Randomise samples across lanes/days, and record the batch in your metadata.",
        "<b>Look at your data in IGV.</b> Every suspicious variant or peak should be eyeballed at least once.",
        "<b>Automate the second time you run something.</b> Manual re-runs are where irreproducibility is born.",
    ]))

    b.append(note("<p>This site is a teaching resource. Commands are written for clarity, using common defaults. "
                  "For clinical or publication work, follow the official documentation and validated pipelines of each tool.</p>",
                  "warn", "Disclaimer"))
    return write_page("index.html", "Home", "".join(b),
                      "Free complete course on next-generation sequencing analysis for bioinformatics students.")


def basics():
    b = [h1("1. Sequencing basics",
            "What a sequencer actually measures, where reads come from, and the vocabulary that every later chapter assumes.")]

    b.append(h2("1.1 From DNA to data: the core idea"))
    b.append(p("Sanger sequencing reads one DNA fragment at a time, up to ~1000 bases, and is still the gold standard for "
               "single-amplicon validation. <b>Next-generation sequencing</b> replaces that with massive parallelism: "
               "millions to billions of fragments are sequenced simultaneously on one flow cell. Individual reads are shorter "
               "and noisier, but the sheer number of them lets you cover a whole genome, transcriptome or microbial community "
               "at once, and lets you count molecules statistically."))
    b.append(figure("paired_end.svg",
        "Paired-end sequencing reads both ends of the same fragment. The unsequenced middle is still informative: the distance between the mates tells the aligner how far apart they should land, "
        "which is what makes structural variants detectable.",
        note_="Schematic."))
    b.append(kv([
        ("Read", "One contiguous sequence of bases produced from one DNA fragment, with a per-base quality score."),
        ("Fragment / insert", "The physical DNA molecule in the library. Its length is the <i>insert size</i>."),
        ("Single-end (SE)", "Sequence the fragment from one end only. Cheaper. Fine for counting (RNA-seq, ChIP)."),
        ("Paired-end (PE)", "Sequence both ends of the same fragment. Gives distance information &mdash; better mapping, "
                            "essential for structural variants, splicing and assembly."),
        ("Coverage / depth", "How many reads overlap a given base, written 30&times;. Also <i>breadth</i>: what fraction of the target has &ge;N&times;."),
        ("Library", "The pool of adapter-ligated, indexed fragments loaded onto the sequencer."),
        ("Index / barcode", "A short sequence identifying which sample a read came from, allowing multiplexing."),
        ("Flow cell / lane", "The physical surface where clusters are sequenced; a run may have multiple lanes."),
    ]))

    b.append(h2("1.2 Library preparation &mdash; the step that decides your experiment"))
    b.append(p("The library prep is where biology gets encoded into DNA fragments. What you sequence is entirely "
               "determined here; no bioinformatics can recover information that the library threw away."))
    b.append(flow("Generic Illumina library preparation", [
        ("Extract nucleic acid", "gDNA / total RNA / ChIP-enriched DNA / cfDNA"),
        ("Fragment", "sonication, enzymatic digestion, or tagmentation (Tn5)"),
        ("End repair + A-tailing", "blunt the ends, add a single A overhang"),
        ("Adapter ligation", "attach platform adapters + sample index (barcode)"),
        ("(Optional) enrichment", "hybrid capture for exome/panel, or rRNA depletion / polyA selection for RNA"),
        ("PCR amplification", "12-15 cycles; every extra cycle adds duplicates and GC bias"),
        ("QC + pooling", "Bioanalyzer/TapeStation size profile, qPCR quantification, equimolar pooling"),
    ]))
    b.append(note("<p>PCR duplicates are copies of the <i>same original molecule</i>. They inflate apparent depth without "
                  "adding information, so they are marked or removed in DNA workflows. <b>Unique Molecular Identifiers (UMIs)</b> "
                  "&mdash; random tags added before amplification &mdash; let you distinguish true duplicates from independent "
                  "molecules that happen to start at the same position. UMIs are essential for low-frequency variant detection "
                  "(ctDNA) and for single-cell RNA counting.</p>", "key"))

    b.append(h2("1.3 Sequencing by synthesis, step by step"))
    b.append(ol([
        "<b>Cluster generation.</b> Library fragments hybridise to oligos on the flow cell and are amplified in place "
        "(bridge amplification, or ExAmp on patterned flow cells) into a clonal cluster of ~1000 identical copies so the "
        "optical signal is detectable.",
        "<b>Cycle 1.</b> All four fluorescently-labelled, 3&prime;-blocked nucleotides are added. Each cluster incorporates exactly one.",
        "<b>Imaging.</b> The flow cell is imaged; each cluster shows a colour identifying the base.",
        "<b>Cleavage.</b> Fluorophore and 3&prime; block are chemically removed, freeing the position for the next base.",
        "<b>Repeat</b> for the read length (e.g. 150 cycles), then read the index, then resynthesise for read 2 in paired-end mode.",
    ]))
    b.append(p("Two physical effects create the error profile you will see in QC: <b>phasing</b> (a molecule fails to incorporate "
               "and lags behind) and <b>pre-phasing</b> (it incorporates two bases and runs ahead). Both desynchronise the cluster, "
               "so the signal gets noisier with every cycle &mdash; which is exactly why quality declines toward the 3&prime; end of reads."))

    b.append(h2("1.4 Quality scores: the Phred scale"))
    b.append(p("Every base gets a <b>Phred quality score</b> Q, the log-scaled probability P that the base call is wrong:"))
    b.append(code("Q = -10 * log10(P)        P = 10^(-Q/10)", "text", "formula"))
    b.append(table(["Phred Q", "Error probability", "Accuracy", "Meaning in practice"], [
        ["Q10", "1 in 10", "90%", "Unusable"],
        ["Q20", "1 in 100", "99%", "Minimum acceptable; common trimming threshold"],
        ["Q30", "1 in 1000", "99.9%", "Illumina target; &gt;80&ndash;90% of bases should be &ge;Q30"],
        ["Q40", "1 in 10,000", "99.99%", "Excellent; typical of HiFi consensus reads"],
    ]))
    b.append(figure("phred_scale.svg",
        "The Phred scale is logarithmic: every 10 points is a tenfold drop in error probability. Q30 &mdash; one wrong base in a thousand &mdash; is the usual Illumina target.",
        width=560))
    b.append(p("In a FASTQ file, Q is stored as a single ASCII character: <code>char = chr(Q + 33)</code> (Phred+33, the "
               "universal modern encoding). So <code>!</code> is Q0, <code>I</code> is Q40."))
    b.append(code('''
# Decode a quality string by hand in Python
qual = "IIIIIIIIIIIII9<<9"
print([ord(c) - 33 for c in qual])
''', "python"))
    b.append(out("[40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 24, 27, 27, 24]"))
    b.append(note("<p>Ancient Illumina data (pre-1.8, before ~2011) used Phred+64. If your quality string is full of "
                  "<code>h</code> and <code>i</code> characters instead of <code>I</code> and <code>F</code>, you have Phred+64 "
                  "and must convert with <code>seqkit convert</code> or <code>fastq_quality_converter</code>, or every tool "
                  "downstream will misread your qualities.</p>", "warn"))

    b.append(h2("1.5 How much depth do you need?"))
    b.append(p("Depth is the single biggest cost driver. These are working rules of thumb, not laws &mdash; always justify "
               "depth against the smallest effect you need to detect."))
    b.append(figure("depth_sensitivity.svg",
        "Sensitivity rises steeply with depth and then saturates. Heterozygous variants need more depth than homozygous ones, because you must observe both alleles &mdash; which is why 30&times; became the germline WGS standard.",
        note_=SIM, width=600))
    b.append(table(["Application", "Typical depth / output", "Reasoning"], [
        ["Whole genome, germline SNV", "30&times; PE150", "Below ~25&times; heterozygote sensitivity drops sharply"],
        ["Whole genome, structural variants", "30&ndash;60&times; PE150 or long reads", "Breakpoints need spanning/split reads"],
        ["Whole exome", "100&times; mean on target", "Capture is uneven; mean 100&times; keeps most bases above 20&times;"],
        ["Targeted panel, somatic", "500&ndash;1000&times;", "To see 5% variant allele fraction with confidence"],
        ["ctDNA / liquid biopsy", "5000&ndash;50,000&times; with UMIs", "Variant fractions below 1%"],
        ["Bulk RNA-seq, differential expression", "20&ndash;30 M reads/sample", "Counting genes, not bases; replicates matter more"],
        ["Bulk RNA-seq, isoforms / lowly expressed", "50&ndash;100 M reads, PE", "Junction and isoform resolution"],
        ["scRNA-seq (10x)", "20&ndash;50 k reads/cell", "Saturating a cell's transcriptome is impossible; more cells usually wins"],
        ["ChIP-seq, TF (sharp peaks)", "20&ndash;40 M reads + input", "ENCODE guideline"],
        ["ChIP-seq, broad histone marks", "40&ndash;60 M reads + input", "Signal spread over large domains"],
        ["ATAC-seq", "50 M PE reads (non-mito)", "Mitochondrial reads can eat 20&ndash;50% of the library"],
        ["WGBS methylation", "30&times; (i.e. ~2&times; a normal WGS budget)", "Bisulfite reduces complexity and mappability"],
        ["16S amplicon", "20&ndash;50 k reads/sample", "Community profiling only"],
        ["Shotgun metagenomics", "5&ndash;20 Gbp/sample", "Depends on community complexity and whether you assemble"],
        ["Bacterial de novo assembly", "50&ndash;100&times; short + 30&times; long", "Long reads resolve repeats"],
    ]))
    b.append(details("Quick coverage arithmetic (Lander&ndash;Waterman)",
                     p("Coverage C = (N &times; L) / G, where N = number of reads, L = read length, G = genome size.") +
                     code('''
# How many PE150 read pairs for 30x coverage of the human genome?
# G = 3.1e9 bases; each PAIR gives 2 x 150 = 300 bases
# N_pairs = C * G / 300 = 30 * 3.1e9 / 300 = 3.1e8 = 310 million pairs
python3 -c "print(30*3.1e9/300/1e6, 'million read pairs')"
''') + out("310.0 million read pairs")))

    b.append(h2("1.6 Vocabulary you will meet constantly"))
    b.append(kv([
        ("Reference genome", "Consensus assembly (e.g. GRCh38) used as the coordinate system for alignment."),
        ("Contig / scaffold", "An assembled contiguous sequence; scaffolds are contigs joined with gaps (N runs)."),
        ("Mapping quality (MAPQ)", "Confidence that a read is placed at the right locus. MAPQ 0 usually means multi-mapping."),
        ("Duplicate rate", "Fraction of reads that are PCR/optical copies. &lt;20% is typical for good WGS."),
        ("Insert size distribution", "Should be a smooth unimodal curve; bimodality suggests adapter dimers or contamination."),
        ("Strandedness", "Whether an RNA library preserves which strand the transcript came from. Getting this wrong halves your counts."),
        ("Multiplexing / demultiplexing", "Pooling indexed samples in one run, then splitting reads by index (bcl2fastq / BCL Convert)."),
        ("Batch effect", "Systematic technical variation between groups of samples that mimics biology."),
        ("Reference bias", "Tendency to preferentially map reads matching the reference allele."),
    ]))

    b.append(h2("Chapter 1 self-check"))
    b.append(ol([
        "A base has quality character <code>&lt;</code> in a Phred+33 FASTQ. What is Q and the error probability?",
        "You need to detect a somatic variant at 2% allele fraction with at least 20 supporting reads. What depth do you need?",
        "Why does read quality decline along the read in Illumina data?",
        "Your PE library has a mean insert of 200 bp but you sequenced PE150. What problem will QC reveal?",
    ]))
    b.append(details("Answers",
                     ol(["<code>&lt;</code> is ASCII 60, so Q = 60 - 33 = 27, P &asymp; 0.002 (1 in 500).",
                         "At least 20/0.02 = 1000&times;, and in practice 2&ndash;3&times; that plus UMIs, because coverage is uneven and errors mimic low-fraction variants.",
                         "Phasing and pre-phasing desynchronise clusters, plus fluorophore damage and reagent depletion, so signal-to-noise falls with each cycle.",
                         "Read-through: reads longer than the insert will run into the adapter on the far end, so you will see high adapter content and overlapping mates. Trim adapters (fastp/Trim Galore) before aligning."])))
    return write_page("basics.html", "1. Sequencing basics", "".join(b))


def platforms():
    b = [h1("2. Platforms &amp; chemistries",
            "Illumina, Element, MGI, Oxford Nanopore, PacBio &mdash; how each one works, what it is good at, and what its errors look like.")]

    b.append(h2("2.1 The three generations"))
    b.append(table(["Generation", "Examples", "Read length", "Accuracy", "Signature use"], [
        ["1st (Sanger)", "ABI 3730 capillary", "500&ndash;1000 bp", "&gt;99.99%", "Single amplicon validation, clinical confirmation"],
        ["2nd (short read, SBS)", "Illumina, MGI/BGI, Element AVITI", "50&ndash;300 bp", "~99.9% (Q30)", "Everything high-throughput and quantitative"],
        ["3rd (long read, single molecule)", "PacBio HiFi, Oxford Nanopore", "10 kb &ndash; 4 Mb", "99%&ndash;99.9% (HiFi), 96&ndash;99.5% (ONT)", "Assembly, SVs, phasing, isoforms, direct base modifications"],
    ]))

    b.append(figure("read_lengths.svg",
        "Read length by platform spans four orders of magnitude. Illumina delivers enormous numbers of short accurate reads; nanopore read length is set by how gently you extracted the DNA.",
        note_=SIM, width=640))
    b.append(h2("2.2 Illumina &mdash; the workhorse"))
    b.append(p("Sequencing by synthesis with reversible terminators on a flow cell. Dominates because of cost per base and "
               "raw accuracy. Errors are overwhelmingly <b>substitutions</b>, concentrated at read ends, and in homopolymers "
               "and GC-extreme regions the coverage dips."))
    b.append(table(["Instrument", "Output per run", "Max read length", "Typical use"], [
        ["MiSeq", "up to ~15 Gb", "2&times;300 bp", "Amplicons, 16S, small panels, QC runs"],
        ["NextSeq 1000/2000", "~120&ndash;540 Gb", "2&times;150 bp", "Exomes, RNA-seq, mid-scale projects"],
        ["NovaSeq 6000 / X series", "up to several Tb", "2&times;150 bp", "Population WGS, large single-cell studies"],
        ["iSeq 100", "~1.2 Gb", "2&times;150 bp", "Teaching, small QC, library validation"],
    ]))
    b.append(note("<p>Two-colour chemistry (NextSeq, NovaSeq) encodes G as <i>no signal</i>. A dead or empty cluster therefore "
                  "reads as a long run of G with high quality &mdash; the notorious <b>poly-G tail</b>. <code>fastp --trim_poly_g</code> "
                  "handles it and turns it on automatically when it detects such an instrument.</p>", "warn", "Poly-G artefact"))

    b.append(h2("2.3 Oxford Nanopore"))
    b.append(p("A single DNA or RNA strand is ratcheted by a motor protein through a protein nanopore; the ionic current "
               "disruption is measured and translated to bases by a neural network (Dorado). Reads are as long as the "
               "molecule you deliver, so DNA extraction quality directly sets read length."))
    b.append(ul([
        "<b>Strengths:</b> ultra-long reads (100 kb routine, &gt;1 Mb possible), real-time streaming data, native detection of "
        "5mC/6mA methylation without bisulfite, direct RNA sequencing, portable (MinION runs off a laptop USB port), "
        "adaptive sampling (reject uninteresting molecules mid-read).",
        "<b>Weaknesses:</b> higher raw error, historically enriched in homopolymers and indels; requires high-molecular-weight DNA "
        "and careful handling; throughput per flow cell lower than a NovaSeq.",
        "<b>Error profile:</b> indels dominate. Never use raw ONT reads for naive SNV calling with a short-read caller &mdash; use "
        "Clair3, DeepVariant ONT models, or polish the assembly with Medaka.",
    ]))

    b.append(h2("2.4 PacBio"))
    b.append(p("Single-molecule real-time (SMRT) sequencing watches a polymerase incorporate fluorescent nucleotides in a "
               "zero-mode waveguide. In <b>HiFi/CCS</b> mode a circular template is read many times and the passes are collapsed "
               "into a consensus, giving 15&ndash;25 kb reads at Q30+ &mdash; long <i>and</i> accurate."))
    b.append(kv([
        ("HiFi (CCS)", "Best-in-class for de novo assembly, phasing, and accurate SV calling."),
        ("CLR (legacy)", "Long, noisy single-pass reads; largely superseded by HiFi."),
        ("Iso-Seq", "Full-length transcript sequencing &mdash; no isoform reconstruction guesswork."),
        ("Kinetics", "Inter-pulse duration reveals base modifications (5mC) directly."),
    ]))

    b.append(h2("2.5 Choosing a platform: decision flow"))
    b.append(flow("Which technology should I use?", [
        ("Are you counting things (expression, peaks, abundance, allele fraction)?", "&rarr; Illumina short reads. Cheapest per read, highest accuracy."),
        ("Do you need to resolve structure (assembly, SVs, repeats, HLA, phasing)?", "&rarr; Long reads. HiFi if accuracy matters most, ONT if length/cost/portability matter most."),
        ("Do you need native base modifications without bisulfite?", "&rarr; ONT or PacBio kinetics."),
        ("Do you need full-length isoforms?", "&rarr; PacBio Iso-Seq or ONT direct cDNA/RNA."),
        ("Do you need results in the field, today?", "&rarr; ONT MinION/Flongle."),
        ("Best of both?", "Hybrid: long reads for the scaffold + Illumina for polishing and quantification."),
    ]))

    b.append(h2("2.6 Error profiles cheat table"))
    b.append(table(["Platform", "Dominant error", "Rate", "Consequence for analysis"], [
        ["Illumina", "Substitution, 3&prime;-end decay, poly-G", "~0.1%", "Trim ends; substitutions mimic SNVs at low VAF"],
        ["ONT (R10.4.1, Dorado sup)", "Indel, especially homopolymers", "~1&ndash;4%", "Use ONT-aware callers; polish assemblies"],
        ["PacBio HiFi", "Random, low; some homopolymer", "&lt;0.1%", "Safe for direct variant calling and assembly"],
        ["Ion Torrent", "Homopolymer length errors", "~1%", "Poor for indel detection in homopolymer tracts"],
        ["MGI/DNBSEQ", "Substitution (similar to Illumina)", "~0.1%", "Drop-in replacement; check adapter sequences differ"],
    ]))

    b.append(h2("2.7 Getting real public data"))
    b.append(p("Every technique in this course can be practised on free public data. The SRA Toolkit is the standard way in."))
    b.append(code('''
# Install the toolkit
conda install -c bioconda sra-tools -y

# Download and convert a run accession to FASTQ (paired-end split into _1/_2)
prefetch SRR1553607
fasterq-dump SRR1553607 --split-files --threads 4 --progress
gzip SRR1553607_1.fastq SRR1553607_2.fastq

# Just grab a small slice for testing, without downloading the whole run
fastq-dump --split-files -X 100000 --gzip SRR1553607
''', "bash"))
    b.append(out('''
spots read      : 1,048,576
reads read      : 2,097,152
reads written   : 2,097,152
'''))
    b.append(table(["Repository", "What is there", "URL"], [
        ["SRA / ENA", "Raw reads for essentially every published study", "ncbi.nlm.nih.gov/sra &middot; ebi.ac.uk/ena"],
        ["GEO / ArrayExpress", "Processed matrices + metadata for expression studies", "ncbi.nlm.nih.gov/geo"],
        ["1000 Genomes / gnomAD", "Population variation, allele frequencies", "internationalgenome.org &middot; gnomad.broadinstitute.org"],
        ["ENCODE", "ChIP/ATAC/RNA across cell lines with uniform pipelines", "encodeproject.org"],
        ["GDC / TCGA", "Cancer genomes and transcriptomes (controlled access for raw)", "portal.gdc.cancer.gov"],
        ["Ensembl / UCSC / RefSeq", "Reference genomes and annotation", "ensembl.org &middot; genome.ucsc.edu"],
    ]))
    return write_page("platforms.html", "2. Platforms", "".join(b))


def formats():
    b = [h1("3. File formats",
            "FASTQ, SAM/BAM/CRAM, VCF, BED, GTF/GFF, FASTA and friends &mdash; the exact layout of every field you will touch.")]

    b.append(note("<p>Bioinformatics is mostly the art of moving between a dozen text formats without corrupting them. "
                  "If you truly understand FASTQ, SAM, VCF, BED and GTF, you can debug almost any pipeline failure.</p>", "key"))

    b.append(h2("3.1 FASTA &mdash; sequences"))
    b.append(code('''
>chr1 dna:chromosome chromosome:GRCh38:1:1:248956422:1 REF
NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
TAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCC
>ENSP00000493376 pep primary_assembly
MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTT
''', "text", "example.fa"))
    b.append(ul([
        "Header line starts with <code>&gt;</code>; the first whitespace-delimited token is the <b>sequence ID</b>, the rest is free-text description.",
        "Sequence lines are usually wrapped at 60 or 80 characters.",
        "<code>N</code> = unknown base. IUPAC ambiguity codes (R, Y, S, W, K, M...) may appear.",
        "Companion index <code>.fai</code> (from <code>samtools faidx</code>) allows instant random access to any region.",
    ]))
    b.append(code('''
samtools faidx genome.fa                 # create genome.fa.fai
samtools faidx genome.fa chr1:1000-1100  # pull one region instantly
cut -f1,2 genome.fa.fai | head -3        # chromosome names and lengths
''', "bash"))
    b.append(out('''
>chr1:1000-1100
NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN
chr1    248956422
chr2    242193529
chr3    198295559
'''))

    b.append(h2("3.2 FASTQ &mdash; reads with qualities"))
    b.append(p("Four lines per read, always in this order. The most common corruption in the wild is a truncated file "
               "whose last record is incomplete."))
    b.append(code('''
@A00519:243:HKNVTDRXX:1:1101:5827:1000 1:N:0:ATCACGAT
GATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGCCGTCTTCTGC
+
FFFFFFFFFFFFFFFFFFFFFFFFF:FFFFF,FFFFFF:FFF,FF:FFFFFFF,F,,FF#
''', "text", "sample_R1.fastq"))
    b.append(table(["Line", "Content", "Notes"], [
        ["1", "<code>@</code> + read identifier + optional description", "Must start with @"],
        ["2", "The base sequence", "ACGTN"],
        ["3", "<code>+</code>, optionally repeating the identifier", "Separator"],
        ["4", "Quality string, same length as line 2", "Phred+33 ASCII"],
    ]))
    b.append(h3("Decoding an Illumina read header"))
    b.append(code('''
@A00519:243:HKNVTDRXX:1:1101:5827:1000 1:N:0:ATCACGAT
 |      |   |          | |    |    |   | | |  |
 |      |   |          | |    |    |   | | |  +-- index (barcode) sequence
 |      |   |          | |    |    |   | | +----- control bits (0 = none)
 |      |   |          | |    |    |   | +------- filtered? Y = failed chastity filter
 |      |   |          | |    |    |   +--------- member of pair (1 or 2)
 |      |   |          | |    |    +------------- y coordinate on tile
 |      |   |          | |    +------------------ x coordinate on tile
 |      |   |          | +----------------------- tile number
 |      |   |          +------------------------- lane
 |      |   +------------------------------------ flow cell ID
 |      +---------------------------------------- run number
 +----------------------------------------------- instrument name
''', "text", "header anatomy"))
    b.append(h3("Everyday FASTQ commands"))
    b.append(code('''
# Count reads (4 lines each) in a gzipped FASTQ - fast and safe
echo $(( $(zcat sample_R1.fastq.gz | wc -l) / 4 ))

# Same thing with seqkit, plus length stats
seqkit stats sample_R1.fastq.gz sample_R2.fastq.gz

# Peek at the first two records
zcat sample_R1.fastq.gz | head -8

# Verify R1 and R2 have identical read counts (they must)
paste <(zcat sample_R1.fastq.gz | wc -l) <(zcat sample_R2.fastq.gz | wc -l)

# Subsample 100k read pairs reproducibly for testing
seqkit sample -s 42 -n 100000 sample_R1.fastq.gz -o test_R1.fastq.gz
''', "bash"))
    b.append(out('''
file                  format  type   num_seqs        sum_len  min_len  avg_len  max_len
sample_R1.fastq.gz    FASTQ   DNA   24,881,354  3,732,203,100      150      150      150
sample_R2.fastq.gz    FASTQ   DNA   24,881,354  3,732,203,100      150      150      150
'''))

    b.append(h2("3.3 SAM / BAM / CRAM &mdash; alignments"))
    b.append(p("SAM is the human-readable alignment format; BAM is its compressed binary twin; CRAM is a further "
               "reference-based compression (30&ndash;60% smaller than BAM, but you must keep the exact reference FASTA)."))
    b.append(code('''
@HD     VN:1.6  SO:coordinate
@SQ     SN:chr1 LN:248956422
@RG     ID:S1   SM:sample1  PL:ILLUMINA  LB:lib1  PU:HKNVTDRXX.1
@PG     ID:bwa  PN:bwa  VN:0.7.17  CL:bwa mem -t 8 genome.fa R1.fq.gz R2.fq.gz
readA   99      chr1    10001   60      150M    =       10250   399   GATTACA...   FFFF...  NM:i:1  MD:Z:75A74  AS:i:145
readA   147     chr1    10250   60      8S142M  =       10001  -399   TTAGGGC...   FFFF...  NM:i:0  MD:Z:142   AS:i:142
''', "text", "aln.sam"))
    b.append(h3("The eleven mandatory SAM columns"))
    b.append(table(["#", "Field", "Meaning"], [
        ["1", "QNAME", "Read name; mates share it"],
        ["2", "FLAG", "Bitwise flags (see below)"],
        ["3", "RNAME", "Reference sequence name (chromosome), or * if unmapped"],
        ["4", "POS", "1-based leftmost mapping position"],
        ["5", "MAPQ", "Mapping quality; 255 = unavailable, 0 = multi-mapping"],
        ["6", "CIGAR", "How the read aligns: M/I/D/N/S/H/P/=/X"],
        ["7", "RNEXT", "Reference of the mate; <code>=</code> means same"],
        ["8", "PNEXT", "Position of the mate"],
        ["9", "TLEN", "Observed template (insert) length, signed"],
        ["10", "SEQ", "The read sequence"],
        ["11", "QUAL", "Phred+33 qualities"],
    ]))
    b.append(h3("FLAG bits"))
    b.append(table(["Bit", "Value", "Meaning"], [
        ["0x1", "1", "Read is paired"],
        ["0x2", "2", "Properly paired (both mates aligned as expected)"],
        ["0x4", "4", "Read unmapped"],
        ["0x8", "8", "Mate unmapped"],
        ["0x10", "16", "Read reverse strand"],
        ["0x20", "32", "Mate reverse strand"],
        ["0x40", "64", "First in pair (R1)"],
        ["0x80", "128", "Second in pair (R2)"],
        ["0x100", "256", "Secondary alignment"],
        ["0x200", "512", "Failed vendor QC"],
        ["0x400", "1024", "PCR or optical duplicate"],
        ["0x800", "2048", "Supplementary alignment (chimeric/split read)"],
    ]))
    b.append(p("So FLAG 99 = 1 + 2 + 32 + 64 = paired, properly paired, mate reversed, first in pair. Decode any flag with "
               "<code>samtools flags 99</code> or the Broad's online 'Explain SAM flags' tool."))
    b.append(code('''
samtools flags 99
samtools flags PAIRED,PROPER_PAIR,MREVERSE,READ1
''', "bash"))
    b.append(out('''
0x63    99      PAIRED,PROPER_PAIR,MREVERSE,READ1
0x63    99      PAIRED,PROPER_PAIR,MREVERSE,READ1
'''))
    b.append(h3("Reading CIGAR strings"))
    b.append(table(["Op", "Name", "Consumes query", "Consumes reference", "Meaning"], [
        ["M", "match/mismatch", "yes", "yes", "Aligned, but could be a mismatch"],
        ["I", "insertion", "yes", "no", "Bases in read not in reference"],
        ["D", "deletion", "no", "yes", "Bases in reference not in read"],
        ["N", "skipped", "no", "yes", "Intron in RNA-seq alignment"],
        ["S", "soft clip", "yes", "no", "Present in SEQ but not aligned &mdash; key SV evidence"],
        ["H", "hard clip", "no", "no", "Removed from SEQ entirely"],
        ["=", "sequence match", "yes", "yes", "Explicit match"],
        ["X", "mismatch", "yes", "yes", "Explicit mismatch"],
    ]))
    b.append(figure("cigar.svg",
        "The CIGAR string records exactly how a read aligns. <code>S</code> (soft clip) and <code>N</code> (skipped region) carry the most biological meaning: clusters of soft clips mark structural variant breakpoints, and <code>N</code> marks an intron in RNA-seq.",
        note_="Schematic."))
    b.append(p("<code>8S142M</code> means the first 8 bases were clipped off and 142 aligned. "
               "A pile of soft-clips at the same coordinate is the classic signature of a structural variant breakpoint."))
    b.append(h3("Essential samtools operations"))
    b.append(code('''
# SAM -> sorted BAM -> index (the canonical trio)
samtools view -@ 4 -bS aln.sam | samtools sort -@ 4 -o aln.sorted.bam -
samtools index aln.sorted.bam

# Human-readable view of a region
samtools view aln.sorted.bam chr1:1,000,000-1,000,500 | head

# Alignment summary
samtools flagstat aln.sorted.bam

# Keep only properly paired, primary, MAPQ>=30 reads
samtools view -b -f 2 -F 0x900 -q 30 aln.sorted.bam -o clean.bam

# Depth at every position of a region, and mean depth genome-wide
samtools depth -r chr1:1000000-1000010 aln.sorted.bam
samtools coverage aln.sorted.bam | head -3

# Convert to CRAM to save disk (keep the reference forever!)
samtools view -T genome.fa -C -o aln.cram aln.sorted.bam
''', "bash"))
    b.append(out('''
49762708 + 0 in total (QC-passed reads + QC-failed reads)
0 + 0 secondary
84312 + 0 supplementary
1218994 + 0 duplicates
49551201 + 0 mapped (99.58% : N/A)
49678396 + 0 paired in sequencing
24839198 + 0 read1
24839198 + 0 read2
48901234 + 0 properly paired (98.44% : N/A)
49402118 + 0 with itself and mate mapped
65071 + 0 singletons (0.13% : N/A)
'''))
    b.append(note("<p>Read those numbers as a checklist: mapped &gt;95%, properly paired &gt;90%, duplicates &lt;20%, "
                  "singletons &lt;1%. Big deviations mean contamination, wrong reference, or a failed library.</p>", "tip"))

    b.append(h2("3.4 VCF &mdash; variants"))
    b.append(code('''
##fileformat=VCFv4.2
##reference=file:///ref/GRCh38.fa
##contig=<ID=chr1,length=248956422>
##INFO=<ID=DP,Number=1,Type=Integer,Description="Total depth">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FILTER=<ID=LowQual,Description="Low quality">
#CHROM  POS     ID          REF  ALT  QUAL   FILTER  INFO              FORMAT      sample1
chr1    17385   rs123456    G    A    842.7  PASS    DP=54;AF=0.5      GT:AD:DP:GQ 0/1:27,27:54:99
chr1    69511   .           A    G    1502   PASS    DP=88;AF=1.0      GT:AD:DP:GQ 1/1:0,88:88:99
chr1    99881   .           CTT  C    311.2  LowQual DP=19;AF=0.5      GT:AD:DP:GQ 0/1:10,9:19:42
''', "text", "variants.vcf"))
    b.append(kv([
        ("Header <code>##</code>", "Metadata: reference, contigs, and the definition of every INFO/FORMAT/FILTER key used below."),
        ("<code>#CHROM</code> line", "Column names; sample names start at column 10."),
        ("QUAL", "Phred-scaled confidence that a variant exists at this site (not that the genotype is right)."),
        ("FILTER", "<code>PASS</code>, <code>.</code> (not filtered), or the names of failed filters."),
        ("INFO", "Site-level annotations, semicolon-separated key=value."),
        ("FORMAT", "Colon-separated keys describing each sample column."),
        ("GT", "<code>0/0</code> hom-ref, <code>0/1</code> het, <code>1/1</code> hom-alt, <code>./.</code> no call. A <code>|</code> means phased."),
        ("AD", "Reads supporting ref,alt. <code>27,27</code> at DP 54 is a textbook heterozygote."),
        ("GQ", "Phred confidence in the genotype call specifically."),
    ]))
    b.append(note("<p><b>Indel representation.</b> The deletion of <code>TT</code> is written with an anchor base: "
                  "REF=<code>CTT</code>, ALT=<code>C</code> at the position of the anchor. Because the same indel can be written "
                  "several ways, always <b>normalise</b> before comparing VCFs: "
                  "<code>bcftools norm -f ref.fa -m -both in.vcf.gz -Oz -o norm.vcf.gz</code>.</p>", "warn"))
    b.append(code('''
# Compress, index and inspect
bgzip -c variants.vcf > variants.vcf.gz && tabix -p vcf variants.vcf.gz
bcftools stats variants.vcf.gz | grep "^SN"

# Pull a clean table out of a VCF - the single most useful bcftools command
bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%QUAL[\\t%GT\\t%AD]\\n' variants.vcf.gz | head

# Keep only PASS SNPs with depth over 20
bcftools view -f PASS -v snps -i 'INFO/DP>20' variants.vcf.gz -Oz -o filtered.vcf.gz
''', "bash"))
    b.append(out('''
SN      0       number of samples:      1
SN      0       number of records:      4823191
SN      0       number of SNPs: 4109883
SN      0       number of indels:       713308
chr1    17385   G       A       842.7   0/1     27,27
chr1    69511   A       G       1502    1/1     0,88
'''))

    b.append(h2("3.5 BED &mdash; genomic intervals"))
    b.append(p("Minimal, tab-separated, and <b>0-based half-open</b>: <code>chr1 0 100</code> is the first 100 bases. "
               "This off-by-one difference from 1-based formats (SAM, VCF, GTF) is the most common silent bug in genomics."))
    b.append(code('''
chr1    1000    2000    peak_1    850     +
chr1    5000    5500    peak_2    412     -
chr2    100000  100250  peak_3    1204    +
''', "text", "peaks.bed"))
    b.append(figure("coordinates.svg",
        "The single most common silent bug in genomics. BED is 0-based and half-open; SAM, VCF and GTF are 1-based and inclusive. The same three bases are written <code>2 5</code> in BED and <code>3 5</code> in VCF.",
        note_="Schematic."))
    b.append(table(["Col", "Name", "Required", "Meaning"], [
        ["1", "chrom", "yes", "Chromosome name"],
        ["2", "chromStart", "yes", "0-based start"],
        ["3", "chromEnd", "yes", "End, exclusive"],
        ["4", "name", "no", "Feature label"],
        ["5", "score", "no", "0&ndash;1000"],
        ["6", "strand", "no", "+ / - / ."],
        ["7&ndash;12", "thickStart, thickEnd, itemRgb, blockCount, blockSizes, blockStarts", "no", "Display/exon structure (BED12)"],
    ]))
    b.append(code('''
# Interval arithmetic with bedtools
bedtools intersect -a peaks.bed -b genes.bed -wa -wb > peaks_in_genes.txt
bedtools intersect -a peaks.bed -b blacklist.bed -v > peaks.clean.bed   # subtract
bedtools merge -i sorted.bed -d 100 > merged.bed                        # join within 100bp
bedtools slop -i tss.bed -g genome.txt -b 2000 > tss_2kb.bed            # +/-2kb windows
bedtools closest -a peaks.bed -b tss.bed -d | head                      # nearest gene + distance
bedtools genomecov -ibam aln.bam -bg > coverage.bedgraph                # coverage track
''', "bash"))
    b.append(out('''
chr1    1000    2000    peak_1  850  +   chr1    1500    9000    GENEA   0   +
chr2    100000  100250  peak_3  1204 +   chr2    99000   105000  GENEB   0   -
'''))

    b.append(h2("3.6 GTF / GFF3 &mdash; annotation"))
    b.append(p("Nine columns, 1-based inclusive coordinates, describing where genes, transcripts and exons live. "
               "GTF (Ensembl/GENCODE style) is what most RNA-seq tools want."))
    b.append(code('''
chr1  HAVANA  gene        11869  14409  .  +  .  gene_id "ENSG00000223972.5"; gene_name "DDX11L1"; gene_type "lncRNA";
chr1  HAVANA  transcript  11869  14409  .  +  .  gene_id "ENSG00000223972.5"; transcript_id "ENST00000456328.2";
chr1  HAVANA  exon        11869  12227  .  +  .  gene_id "ENSG00000223972.5"; transcript_id "ENST00000456328.2"; exon_number 1;
''', "text", "annotation.gtf"))
    b.append(table(["Col", "Field", "Note"], [
        ["1", "seqname", "Must match your FASTA names &mdash; <code>chr1</code> vs <code>1</code> mismatches break everything"],
        ["2", "source", "Who made the annotation"],
        ["3", "feature", "gene, transcript, exon, CDS, five_prime_utr..."],
        ["4&ndash;5", "start, end", "1-based, inclusive"],
        ["6", "score", "Usually ."],
        ["7", "strand", "+ or -"],
        ["8", "frame", "0/1/2 for CDS"],
        ["9", "attribute", "key \"value\"; pairs &mdash; GTF uses spaces+quotes, GFF3 uses key=value;"],
    ]))
    b.append(note("<p><b>The chr-prefix war.</b> Ensembl calls it <code>1</code>, UCSC and GENCODE call it <code>chr1</code>. "
                  "If your alignment produces zero counts, this is the first thing to check. Fix with:<br>"
                  "<code>sed 's/^chr//' file.gtf &gt; nochr.gtf</code> or use a chromosome name mapping file with "
                  "<code>bcftools annotate --rename-chrs</code>.</p>", "warn"))

    b.append(h2("3.7 The rest of the zoo"))
    b.append(table(["Format", "Contains", "Produced by / read by"], [
        ["<b>bedGraph</b>", "chrom, start, end, value &mdash; a continuous signal track", "bedtools genomecov, deepTools"],
        ["<b>bigWig</b>", "Indexed binary bedGraph for fast genome-browser display", "bamCoverage, bedGraphToBigWig"],
        ["<b>narrowPeak / broadPeak</b>", "BED6+ with signal, p-value, q-value, summit", "MACS3, ENCODE"],
        ["<b>GVCF</b>", "VCF with reference blocks &mdash; every position has a record, for joint genotyping", "GATK HaplotypeCaller -ERC GVCF"],
        ["<b>BCF</b>", "Binary VCF", "bcftools"],
        ["<b>mpileup / pileup</b>", "Per-base stacked read text", "samtools mpileup"],
        ["<b>MAF</b>", "Mutation Annotation Format &mdash; one row per mutation per sample (TCGA)", "vcf2maf, maftools"],
        ["<b>h5ad / loom / mtx</b>", "Single-cell count matrices + metadata", "Scanpy, Cell Ranger, Seurat"],
        ["<b>fast5 / pod5</b>", "Raw nanopore electrical signal", "ONT MinKNOW, Dorado"],
        ["<b>.2bit / .fai / .dict</b>", "Compressed or indexed reference companions", "faToTwoBit, samtools faidx, gatk CreateSequenceDictionary"],
    ]))

    b.append(h2("3.8 Format conversion map"))
    b.append(code('''
FASTQ  --align-->        SAM  --samtools view -b-->  BAM  --samtools view -C-->  CRAM
BAM    --bedtools bamtobed-->  BED
BAM    --bamCoverage-->        bigWig
BAM    --bcftools mpileup | call-->  VCF  --bgzip+tabix-->  VCF.GZ  --bcftools view -Ob-->  BCF
VCF    --vcf2maf-->            MAF
GTF    --gffread-->            FASTA (transcript sequences)
BAM    --samtools fastq-->     FASTQ   (round trip, e.g. to realign)
''', "text", "conversions"))
    b.append(code('''
samtools fastq -1 out_R1.fq.gz -2 out_R2.fq.gz -0 /dev/null -s /dev/null -n aln.bam
bedtools bamtobed -i aln.bam > aln.bed
gffread -w transcripts.fa -g genome.fa annotation.gtf
''', "bash"))

    b.append(h2("Chapter 3 self-check"))
    b.append(ol([
        "A read has FLAG 163. What does that mean?",
        "A BED line says <code>chr1 100 105</code>. Which 1-based positions does it cover?",
        "CIGAR is <code>30S120M</code> on a 150 bp read. What happened, and what might it indicate?",
        "Why must you keep the reference FASTA alongside a CRAM file?",
    ]))
    b.append(details("Answers", ol([
        "163 = 1+2+32+128: paired, properly paired, mate on reverse strand, second in pair.",
        "Positions 101&ndash;105 inclusive (5 bases).",
        "30 bases were soft-clipped at the 5&prime; end and 120 aligned; a cluster of such reads at one coordinate suggests a structural variant breakpoint, adapter contamination, or a splice site in unspliced-aware alignment.",
        "CRAM stores only differences from the reference, so without the exact same FASTA the reads cannot be reconstructed.",
    ])))
    return write_page("formats.html", "3. File formats", "".join(b))


def linux():
    b = [h1("4. Linux, conda &amp; the working environment",
            "The 30 commands, the folder discipline and the installation workflow that carry you through every later chapter.")]

    b.append(h2("4.1 Why the command line"))
    b.append(p("NGS files are too large for spreadsheets and GUI tools, and reproducibility demands a written record of "
               "exactly what you did. A shell script is that record. You need far less Linux than you fear &mdash; roughly "
               "thirty commands cover 95% of daily work."))

    b.append(h2("4.2 Survival commands"))
    b.append(table(["Command", "Does", "Typical NGS use"], [
        ["<code>pwd / cd / ls -lh</code>", "Where am I, move, list with sizes", "Navigating project folders"],
        ["<code>mkdir -p a/b/c</code>", "Create nested directories", "Setting up a project skeleton"],
        ["<code>cp / mv / rm -i</code>", "Copy, move, delete (interactive)", "Always use <code>-i</code> when deleting"],
        ["<code>less -S file</code>", "Page a file without wrapping lines", "Viewing SAM/VCF/GTF"],
        ["<code>head -n / tail -n</code>", "First/last lines", "Peeking at big files"],
        ["<code>wc -l</code>", "Count lines", "Counting reads/variants"],
        ["<code>grep -c / -v / -P</code>", "Search text", "Filtering headers, counting matches"],
        ["<code>cut -f1,2</code>", "Select columns", "Pulling fields from BED/VCF"],
        ["<code>sort -k1,1 -k2,2n</code>", "Sort by column", "Sorting BED files before bedtools"],
        ["<code>uniq -c</code>", "Collapse and count duplicates", "Counting chromosomes, flags"],
        ["<code>awk '{print $1}'</code>", "Field-aware scripting", "The bioinformatician's scalpel"],
        ["<code>sed 's/a/b/'</code>", "Stream substitution", "Fixing chromosome names"],
        ["<code>tr</code>", "Translate characters", "Complementing sequence, changing delimiters"],
        ["<code>zcat / gzip / bgzip</code>", "Compression", "Everything is gzipped"],
        ["<code>tar -xzvf</code>", "Unpack archives", "Reference bundles"],
        ["<code>wget / curl -O</code>", "Download", "Fetching genomes"],
        ["<code>md5sum -c</code>", "Verify integrity", "Confirming a 100 GB download is intact"],
        ["<code>chmod +x / 444</code>", "Permissions", "Making scripts executable, raw data read-only"],
        ["<code>df -h / du -sh *</code>", "Disk space", "NGS eats disks; check before you start"],
        ["<code>top / htop / free -h</code>", "CPU and RAM", "Is STAR about to run out of memory?"],
        ["<code>nohup cmd &amp; / screen / tmux</code>", "Keep jobs alive after logout", "Long alignments on a server"],
        ["<code>ln -s</code>", "Symbolic link", "Reference genomes without duplicating 3 GB"],
        ["<code>xargs -P 4</code>", "Parallel execution", "Running QC on many samples at once"],
        ["<code>seq / for loops</code>", "Iteration", "Processing sample lists"],
    ]))

    b.append(h3("Pipes and redirection &mdash; the core idiom"))
    b.append(code('''
command > file      # write stdout to file (overwrite)
command >> file     # append
command 2> log.txt  # redirect errors only
command &> all.log  # stdout + stderr
cmd1 | cmd2 | cmd3  # pipe stdout of one into stdin of the next
cmd < file          # read stdin from file
''', "bash"))
    b.append(p("Piping avoids writing giant intermediate files. This is why you almost always see alignment piped straight into sorting:"))
    b.append(code('''
bwa mem -t 8 ref.fa R1.fq.gz R2.fq.gz | samtools sort -@ 4 -o out.bam -
''', "bash"))

    b.append(h2("4.3 Ten one-liners you will reuse forever"))
    b.append(code('''
# 1. Count reads in a gzipped FASTQ
zcat R1.fq.gz | echo $((`wc -l`/4))

# 2. Average read length
zcat R1.fq.gz | awk 'NR%4==2{s+=length($0); n++} END{print s/n}'

# 3. GC content of a FASTA
awk '/^>/{next}{gc+=gsub(/[GCgc]/,""); t+=length($0)} END{printf "GC = %.2f%%\\n", 100*gc/t}' genome.fa

# 4. Count reads per chromosome in a BAM
samtools idxstats aln.bam | awk '{print $1, $3}' | head

# 5. Extract sequence IDs from a FASTA
grep "^>" seqs.fa | sed 's/^>//' | cut -d" " -f1 > ids.txt

# 6. Number of variants per chromosome in a VCF
zcat var.vcf.gz | grep -v "^#" | cut -f1 | sort | uniq -c

# 7. Total bases in a BED file
awk '{s+=$3-$2} END{print s" bp"}' regions.bed

# 8. Convert a multi-line FASTA to single-line
awk '/^>/{if(NR>1)print "";printf "%s\\n",$0;next}{printf "%s",$0} END{print ""}' in.fa > out.fa

# 9. Loop over all samples
for r1 in fastq/*_R1.fastq.gz; do
  sample=$(basename "$r1" _R1.fastq.gz)
  echo "Processing $sample"
  fastp -i "$r1" -I "fastq/${sample}_R2.fastq.gz" \\
        -o "trim/${sample}_R1.fq.gz" -O "trim/${sample}_R2.fq.gz" \\
        -h "qc/${sample}.html" -j "qc/${sample}.json" --thread 4
done

# 10. Run 4 jobs in parallel over a sample list
cat samples.txt | xargs -P 4 -I{} sh -c 'fastqc fastq/{}_R1.fastq.gz -o qc/'
''', "bash"))
    b.append(out('''
24881354
150
GC = 40.87%
chr1 4021883
chr2 4113092
chr3 3390118
'''))

    b.append(h2("4.4 Installing tools with conda / mamba"))
    b.append(p("Do not install bioinformatics tools system-wide. Use isolated environments so different projects can use "
               "different versions, and so you can export the exact environment with your results."))
    b.append(code('''
# Install Miniforge (conda + mamba, community channels, no licensing issues)
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p $HOME/miniforge3
$HOME/miniforge3/bin/conda init bash && source ~/.bashrc

# Configure channels once, in this exact order
conda config --add channels defaults
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority strict
''', "bash"))
    b.append(code('''
# One environment per workflow type
mamba create -n ngs-qc     -y fastqc multiqc fastp trimmomatic trim-galore cutadapt seqkit sra-tools
mamba create -n ngs-dna    -y bwa bwa-mem2 samtools bcftools gatk4 picard bedtools vcftools mosdepth
mamba create -n ngs-rna    -y hisat2 star salmon subread stringtie samtools multiqc
mamba create -n ngs-atac   -y bowtie2 macs3 deeptools samtools bedtools homer
mamba create -n ngs-meta   -y kraken2 bracken metaphlan megahit spades quast
mamba create -n ngs-long   -y minimap2 flye medaka nanoplot samtools sniffles

conda activate ngs-dna
bwa 2>&1 | head -3
''', "bash"))
    b.append(out('''
Program: bwa (alignment via Burrows-Wheeler transformation)
Version: 0.7.17-r1188
Contact: Heng Li <lh3@sanger.ac.uk>
'''))
    b.append(note("<p><b>Reproducibility.</b> After a project works, freeze it:<br>"
                  "<code>conda env export --no-builds &gt; envs/ngs-dna.yml</code><br>"
                  "and recreate anywhere with <code>mamba env create -f envs/ngs-dna.yml</code>. "
                  "Even better, use containers: <code>docker pull quay.io/biocontainers/bwa:0.7.17--hed695b0_7</code> "
                  "or Singularity/Apptainer on HPC.</p>", "tip"))

    b.append(h2("4.5 R and Python for downstream analysis"))
    b.append(code('''
# R + Bioconductor essentials
mamba create -n ngs-r -y r-base r-tidyverse r-pheatmap r-ggrepel \\
      bioconductor-deseq2 bioconductor-edger bioconductor-limma \\
      bioconductor-clusterprofiler bioconductor-org.hs.eg.db bioconductor-tximport

# Python single-cell / plotting stack
mamba create -n ngs-py -y python=3.11 numpy pandas scipy matplotlib seaborn \\
      scanpy anndata leidenalg pysam pybedtools biopython jupyterlab
''', "bash"))

    b.append(h2("4.6 Project structure that scales"))
    b.append(p("Use the same skeleton for every project. Future-you, and your reviewers, will thank you."))
    b.append(code('''
project_2026_liver_rnaseq/
|-- 00_raw/              # FASTQ, chmod 444, NEVER modified
|   `-- md5sums.txt
|-- 01_qc/               # FastQC, MultiQC reports
|-- 02_trimmed/
|-- 03_aligned/          # BAM + .bai
|-- 04_counts/           # count matrices
|-- 05_results/          # DE tables, figures
|-- refs/                # symlinks to shared genome + annotation
|-- scripts/             # numbered, ordered shell/R scripts
|   |-- 01_qc.sh
|   |-- 02_trim.sh
|   |-- 03_align.sh
|   `-- 04_deseq2.R
|-- envs/                # exported conda environments
|-- metadata/
|   `-- samples.tsv      # sample_id, condition, batch, replicate, file paths
|-- logs/
`-- README.md            # what, why, who, when, reference build, tool versions
''', "text", "directory layout"))
    b.append(code('''
mkdir -p project/{00_raw,01_qc,02_trimmed,03_aligned,04_counts,05_results,refs,scripts,envs,metadata,logs}
cd project
md5sum 00_raw/*.fastq.gz > 00_raw/md5sums.txt
chmod 444 00_raw/*.fastq.gz
printf "sample_id\\tcondition\\tbatch\\tfastq_1\\tfastq_2\\n" > metadata/samples.tsv
''', "bash"))

    b.append(h2("4.7 A robust script template"))
    b.append(code('''
#!/usr/bin/env bash
# 03_align.sh - align all samples with BWA-MEM
set -euo pipefail      # exit on error, undefined var, or failed pipe element

REF="refs/GRCh38.fa"
THREADS=8
mkdir -p 03_aligned logs

while IFS=$'\\t' read -r sample cond batch r1 r2; do
    [[ "$sample" == "sample_id" ]] && continue          # skip header
    echo "[$(date +%T)] Aligning $sample"
    bwa mem -t "$THREADS" \\
        -R "@RG\\tID:${sample}\\tSM:${sample}\\tPL:ILLUMINA\\tLB:lib1" \\
        "$REF" "$r1" "$r2" 2> "logs/${sample}.bwa.log" \\
      | samtools sort -@ 4 -o "03_aligned/${sample}.bam" -
    samtools index "03_aligned/${sample}.bam"
done < metadata/samples.tsv

echo "All done."
''', "bash", "scripts/03_align.sh"))
    b.append(note("<p><code>set -euo pipefail</code> is the single most valuable line in any bioinformatics script. "
                  "Without it a failed alignment silently produces an empty BAM and the pipeline happily continues, "
                  "and you discover the problem three weeks later in your results.</p>", "key"))

    b.append(h2("4.8 Working on an HPC cluster"))
    b.append(code('''
#!/bin/bash
#SBATCH --job-name=bwa_align
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --array=1-24%6            # 24 samples, max 6 running at once
#SBATCH --output=logs/%x_%A_%a.out

source ~/miniforge3/etc/profile.d/conda.sh
conda activate ngs-dna

SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" metadata/sample_list.txt)
bwa mem -t 16 refs/GRCh38.fa fastq/${SAMPLE}_R1.fq.gz fastq/${SAMPLE}_R2.fq.gz \\
  | samtools sort -@ 4 -o bam/${SAMPLE}.bam -
samtools index bam/${SAMPLE}.bam
''', "bash", "slurm_align.sh"))
    b.append(code('''
sbatch slurm_align.sh        # submit
squeue -u $USER              # check status
sacct -j <jobid> --format=JobID,MaxRSS,Elapsed,State   # how much RAM did it really need?
scancel <jobid>              # cancel
''', "bash"))

    b.append(h2("4.9 Rough resource requirements"))
    b.append(table(["Task", "RAM", "Threads", "Disk per sample", "Wall time (guide)"], [
        ["FastQC", "1 GB", "1&ndash;4", "small", "2&ndash;5 min"],
        ["fastp trimming (WGS)", "4 GB", "8", "~size of input", "10&ndash;30 min"],
        ["BWA-MEM human WGS 30&times;", "8&ndash;12 GB", "16", "~60&ndash;90 GB BAM", "6&ndash;12 h"],
        ["STAR index (human)", "32&ndash;40 GB", "16", "~30 GB", "1&ndash;2 h (once)"],
        ["STAR align RNA-seq", "32 GB", "12", "5&ndash;10 GB", "15&ndash;40 min"],
        ["Salmon quant", "4&ndash;8 GB", "8", "&lt;1 GB", "5&ndash;15 min"],
        ["GATK HaplotypeCaller WGS", "8&ndash;16 GB", "4 (scatter by interval)", "~1 GB GVCF", "8&ndash;24 h"],
        ["Cell Ranger count", "64 GB", "16", "20&ndash;50 GB", "4&ndash;12 h"],
        ["Flye assembly (bacteria)", "16&ndash;32 GB", "16", "few GB", "1&ndash;4 h"],
        ["SPAdes (bacteria)", "32 GB+", "16", "few GB", "1&ndash;6 h"],
    ]))
    b.append(note("<p>No server? Start with Galaxy (usegalaxy.org &mdash; free web-based NGS analysis with a GUI), "
                  "Google Colab for the R/Python parts, or a small cloud VM. A modern laptop with 16 GB RAM and WSL2 "
                  "handles bacterial genomes, amplicons and downstream analysis of count matrices comfortably.</p>", "tip"))
    return write_page("linux.html", "4. Linux &amp; setup", "".join(b))


if __name__ == "__main__":
    for f in (home, basics, platforms, formats, linux):
        print("wrote", f())
