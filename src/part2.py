"""Chapters 5-8: QC, alignment, variants, SV/CNV."""
from engine import *


def qc():
    b = [h1("5. Quality control &amp; read trimming",
            "How to look at raw reads, interpret every FastQC module, and clean the data without destroying it.")]

    b.append(note("<p>QC is not a box-ticking exercise. It is where you decide whether the experiment worked, what the "
                  "artefacts are, and which parameters the rest of the pipeline needs. Never skip it, and always run it "
                  "<i>again</i> after trimming.</p>", "key"))

    b.append(h2("5.1 The QC workflow"))
    b.append(flow("Raw reads to analysis-ready reads", [
        ("Verify integrity", "md5sum -c; check read counts of R1 == R2"),
        ("FastQC on raw reads", "per-base quality, adapters, duplication, overrepresented sequences"),
        ("MultiQC", "aggregate all samples into one report; spot outlier samples"),
        ("Decide on trimming", "adapters? quality tails? poly-G? poly-A? length filter?"),
        ("Trim with fastp / Trimmomatic / Trim Galore", "keep the log &mdash; it is your record of what was removed"),
        ("FastQC + MultiQC again", "confirm the artefacts are gone and you did not over-trim"),
        ("Contamination screen (optional)", "FastQ Screen / Kraken2 &mdash; is there mouse, mycoplasma, adapter dimer?"),
    ]))

    b.append(h2("5.2 Running FastQC"))
    b.append(code('''
mkdir -p 01_qc
fastqc -t 8 -o 01_qc 00_raw/*.fastq.gz

# Aggregate everything (QC, trimming logs, alignment stats) into one HTML report
multiqc 01_qc -o 01_qc -n raw_multiqc_report
''', "bash"))
    b.append(out('''
Started analysis of sample1_R1.fastq.gz
Approx 5% complete for sample1_R1.fastq.gz
...
Analysis complete for sample1_R1.fastq.gz

[INFO   ]         multiqc : Search path : /project/01_qc
[INFO   ]          fastqc : Found 12 reports
[INFO   ]         multiqc : Report      : 01_qc/raw_multiqc_report.html
'''))
    b.append(p("FastQC writes <code>sample_fastqc.html</code> (open in a browser) and <code>sample_fastqc.zip</code> "
               "containing the raw numbers in <code>fastqc_data.txt</code> &mdash; useful for scripting:"))
    b.append(code('''
unzip -p 01_qc/sample1_R1_fastqc.zip sample1_R1_fastqc/summary.txt
''', "bash"))
    b.append(out('''
PASS    Basic Statistics        sample1_R1.fastq.gz
PASS    Per base sequence quality       sample1_R1.fastq.gz
PASS    Per sequence quality scores     sample1_R1.fastq.gz
WARN    Per base sequence content       sample1_R1.fastq.gz
PASS    Per sequence GC content sample1_R1.fastq.gz
PASS    Per base N content      sample1_R1.fastq.gz
PASS    Sequence Length Distribution    sample1_R1.fastq.gz
WARN    Sequence Duplication Levels     sample1_R1.fastq.gz
FAIL    Adapter Content sample1_R1.fastq.gz
'''))

    b.append(figure("qc_perbase_quality.svg",
        "The FastQC per-base quality plot you will look at most often. Quality declines toward the 3&prime; end because clusters lose synchrony (phasing and pre-phasing) as cycles accumulate. A gentle decline like this is normal; a sudden mid-read collapse is an instrument problem.",
        note_=SIM, width=680))
    b.append(h2("5.3 Interpreting every FastQC module"))
    b.append(note("<p>FastQC's PASS/WARN/FAIL flags assume a random-fragment DNA library. For RNA-seq, amplicon, "
                  "bisulfite or single-cell data, several modules <b>always</b> fail and that is completely normal. "
                  "Judge modules against the biology of your assay, not the traffic lights.</p>", "warn"))
    b.append(table(["Module", "What good looks like", "Common causes of failure", "Action"], [
        ["<b>Per base sequence quality</b>", "Boxes in the green zone across the read; gentle decline at the 3&prime; end",
         "Long runs, overloaded flow cell, bubbles; a sudden mid-read crash means an instrument problem",
         "Quality-trim 3&prime; ends; if median &lt;Q20 early, consider re-sequencing"],
        ["<b>Per tile sequence quality</b>", "Uniform blue", "Bubbles, smudges, or a bad tile on the flow cell",
         "If localised, usually harmless; if widespread, flag to the sequencing facility"],
        ["<b>Per sequence quality scores</b>", "Single sharp peak at high Q", "A secondary low-Q peak = a subpopulation of bad clusters",
         "Filter reads by mean quality"],
        ["<b>Per base sequence content</b>", "Four flat parallel lines", "Bias in first 10&ndash;12 bases is <i>expected</i> for random-hexamer-primed RNA-seq; a skew at the very end means adapter read-through",
         "Usually leave RNA-seq bias alone (aligners cope); trim adapters"],
        ["<b>Per sequence GC content</b>", "Smooth normal curve matching the organism", "Bimodal/shouldered = contamination or a second organism; sharp spike = adapter dimer or rRNA",
         "Screen for contamination (Kraken2, FastQ Screen)"],
        ["<b>Per base N content</b>", "Flat at zero", "Instrument failure at specific cycles", "Trim those cycles"],
        ["<b>Sequence length distribution</b>", "Single spike at the read length (raw data)", "After trimming a spread is normal",
         "Nothing; enforce a minimum length"],
        ["<b>Sequence duplication levels</b>", "Most sequences appear once", "High duplication in RNA-seq is normal (highly expressed genes) and in amplicons is guaranteed; in WGS it means low library complexity / over-amplification",
         "For DNA, mark duplicates later; for RNA, do not deduplicate without UMIs"],
        ["<b>Overrepresented sequences</b>", "None, or annotated as adapters", "Adapters, rRNA, globin, poly-A, mycoplasma",
         "BLAST the sequence to identify it; deplete in future preps"],
        ["<b>Adapter content</b>", "Flat at zero", "Insert shorter than read length &rarr; read-through", "Trim adapters &mdash; mandatory"],
    ]))

    b.append(figure("insert_size.svg",
        "Insert size distribution separates a good library from a failed one. A clean unimodal peak well above the read length is what you want; a sharp spike near 120&ndash;150 bp is adapter dimer, and inserts shorter than the read length cause adapter read-through.",
        note_=SIM, width=580))
    b.append(h2("5.4 Trimming with fastp (recommended default)"))
    b.append(p("fastp does adapter detection, quality trimming, poly-G/poly-X removal, length filtering, and produces "
               "its own HTML report &mdash; in one fast multi-threaded pass. It is the simplest good choice for most projects."))
    b.append(code('''
fastp \\
  -i 00_raw/sample1_R1.fastq.gz -I 00_raw/sample1_R2.fastq.gz \\
  -o 02_trimmed/sample1_R1.fq.gz -O 02_trimmed/sample1_R2.fq.gz \\
  --detect_adapter_for_pe \\
  --qualified_quality_phred 20 \\
  --unqualified_percent_limit 40 \\
  --cut_front --cut_tail --cut_window_size 4 --cut_mean_quality 20 \\
  --length_required 36 \\
  --trim_poly_g \\
  --correction \\
  --thread 8 \\
  --html 01_qc/sample1_fastp.html --json 01_qc/sample1_fastp.json \\
  2> logs/sample1_fastp.log
''', "bash"))
    b.append(details("What every flag means", kv([
        ("--detect_adapter_for_pe", "Auto-detect adapters by overlap analysis instead of you guessing the sequence."),
        ("--qualified_quality_phred 20", "A base is 'qualified' if Q &ge; 20."),
        ("--unqualified_percent_limit 40", "Discard the read if &gt;40% of bases are unqualified."),
        ("--cut_front / --cut_tail", "Sliding-window trimming from the 5&prime; and 3&prime; ends."),
        ("--cut_window_size 4 --cut_mean_quality 20", "Cut while the mean Q of a 4-base window is below 20."),
        ("--length_required 36", "Drop reads shorter than 36 bp after trimming (too short to map uniquely)."),
        ("--trim_poly_g", "Remove two-colour-chemistry poly-G artefacts (auto-enabled for NextSeq/NovaSeq)."),
        ("--correction", "For overlapping pairs, correct mismatched bases using the higher-quality mate."),
        ("--thread 8", "CPU threads."),
    ])))
    b.append(out('''
Read1 before filtering:
total reads: 24881354
total bases: 3732203100
Q20 bases: 3625841122(97.1499%)
Q30 bases: 3489002211(93.4838%)

Read1 after filtering:
total reads: 24102887
total bases: 3512994477
Q20 bases: 3466102934(98.6653%)
Q30 bases: 3354928811(95.5011%)

Filtering result:
reads passed filter: 48205774
reads failed due to low quality: 1382914
reads failed due to too many N: 4218
reads failed due to too short: 169802
reads with adapter trimmed: 5218844
bases trimmed due to adapters: 141892051

Duplication rate: 8.412%
Insert size peak (evaluated by paired-end reads): 218

JSON report: 01_qc/sample1_fastp.json
HTML report: 01_qc/sample1_fastp.html
'''))
    b.append(note("<p>Read that output as a report card: &gt;95% of reads passing, Q30 above 90%, adapter trimming "
                  "affecting a modest fraction, and an insert-size peak comfortably above your read length. "
                  "Here the peak (218) is only slightly above 2&times;150, which is exactly why 21% of reads needed adapter trimming.</p>", "tip"))

    b.append(h2("5.5 Trimmomatic &mdash; the classic, step-by-step trimmer"))
    b.append(p("Trimmomatic is the most widely cited read trimmer in the literature and is still the default in many "
               "institutional and published pipelines, so you will meet it constantly. Unlike fastp, it does not "
               "auto-detect anything: you hand it an explicit, <b>ordered list of operations</b> and it applies them "
               "one after another, left to right. That verbosity is its strength &mdash; the command is a complete, "
               "unambiguous record of exactly what was done to your reads."))
    b.append(note("<p><b>Order matters, and it is not commutative.</b> Trimmomatic executes steps in the order you write "
                  "them. Put <code>MINLEN</code> first and it filters on the untrimmed length, which is almost never "
                  "what you want. The near-universal convention is: <code>ILLUMINACLIP</code> &rarr; "
                  "<code>LEADING</code> &rarr; <code>TRAILING</code> &rarr; <code>SLIDINGWINDOW</code> &rarr; "
                  "<code>MINLEN</code> &mdash; clip adapters, tidy the ends, scan the interior, then discard whatever "
                  "became too short.</p>", "warn"))

    b.append(h3("Installation and invocation"))
    b.append(code('''
mamba create -n ngs-qc -y trimmomatic
conda activate ngs-qc

# The conda build provides a wrapper, so this works:
trimmomatic PE -version

# If you downloaded the .jar manually instead, call it through java:
java -jar /path/to/trimmomatic-0.39.jar PE -version

# Where are the bundled adapter FASTA files?
ls $CONDA_PREFIX/share/trimmomatic*/adapters/
''', "bash"))
    b.append(out('''
0.39
NexteraPE-PE.fa   TruSeq2-PE.fa   TruSeq2-SE.fa   TruSeq3-PE-2.fa
TruSeq3-PE.fa     TruSeq3-SE.fa
'''))
    b.append(note("<p>Note that path. Trimmomatic will <b>not</b> find the adapter file for you &mdash; if you pass a "
                  "filename that does not exist, older versions print a warning and carry on <i>without clipping any "
                  "adapters at all</i>. Always check the log line reporting how many read pairs were adapter-trimmed.</p>",
                  "warn", "The most common Trimmomatic mistake"))

    b.append(h3("Paired-end run &mdash; the standard recipe"))
    b.append(code('''
trimmomatic PE -threads 8 -phred33 \\
  -trimlog logs/sample1.trimlog \\
  00_raw/sample1_R1.fastq.gz 00_raw/sample1_R2.fastq.gz \\
  02_trimmed/sample1_R1.paired.fq.gz 02_trimmed/sample1_R1.unpaired.fq.gz \\
  02_trimmed/sample1_R2.paired.fq.gz 02_trimmed/sample1_R2.unpaired.fq.gz \\
  ILLUMINACLIP:$CONDA_PREFIX/share/trimmomatic/adapters/TruSeq3-PE-2.fa:2:30:10:2:True \\
  LEADING:3 \\
  TRAILING:3 \\
  SLIDINGWINDOW:4:20 \\
  MINLEN:36 \\
  2> logs/sample1.trimmomatic.log
''', "bash"))
    b.append(note("<p><b>Paired-end mode produces four output files, not two.</b> You must name all four, in the order "
                  "R1-paired, R1-unpaired, R2-paired, R2-unpaired. The <i>paired</i> files contain reads whose mate also "
                  "survived &mdash; those are what you feed to the aligner. The <i>unpaired</i> (orphan) files contain "
                  "reads whose mate was discarded; most people ignore them, though they can be aligned separately in "
                  "single-end mode to squeeze out a little extra coverage for assembly.</p>", "key"))
    b.append(out('''
TrimmomaticPE: Started with arguments:
 -threads 8 -phred33 -trimlog logs/sample1.trimlog ...
Using PrefixPair: 'TACACTCTTTCCCTACACGACGCTCTTCCGATCT' and 'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT'
Using Long Clipping Sequence: 'AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC'
Using Long Clipping Sequence: 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTA'
ILLUMINACLIP: Using 1 prefix pairs, 4 forward/reverse sequences, 0 forward only sequences, 0 reverse only sequences
Input Read Pairs: 24881354
  Both Surviving: 23884201 (95.99%)
  Forward Only Surviving: 621884 (2.50%)
  Reverse Only Surviving: 188402 (0.76%)
  Dropped: 186867 (0.75%)
TrimmomaticPE: Completed successfully
'''))
    b.append(p("Those five numbers are your report card. <b>Both Surviving</b> above ~90% is healthy. A large "
               "<b>Forward Only</b> fraction means read 2 was much worse than read 1 (common, since R2 is sequenced "
               "last). A high <b>Dropped</b> percentage means either genuinely poor data or &mdash; far more often "
               "&mdash; that your trimming settings are too aggressive."))

    b.append(h3("Every step explained"))
    b.append(table(["Step", "Syntax", "What it does", "When to use it"], [
        ["<b>ILLUMINACLIP</b>", "<code>fasta:seedMismatches:palindromeClip:simpleClip:minAdapterLen:keepBothReads</code>",
         "Finds and removes adapter sequence using both simple and palindrome alignment",
         "Always. This is the step that matters most"],
        ["<b>LEADING</b>", "<code>LEADING:3</code>",
         "Removes bases from the <i>start</i> of the read while quality is below the threshold",
         "Use a low value (3). Q3 in Illumina data marks a segment the instrument itself flagged as bad"],
        ["<b>TRAILING</b>", "<code>TRAILING:3</code>",
         "Same, from the <i>end</i> of the read", "Low value (3) for the same reason"],
        ["<b>SLIDINGWINDOW</b>", "<code>SLIDINGWINDOW:4:20</code>",
         "Scans with a 4-base window and cuts once the window's mean quality drops below 20",
         "The main quality trimmer. 4:20 is the standard; 4:15 is gentler"],
        ["<b>MINLEN</b>", "<code>MINLEN:36</code>",
         "Drops the read entirely if it is shorter than this <i>after</i> all previous steps",
         "Always last. 36 for typical DNA/RNA; raise to ~50 for assembly"],
        ["<b>CROP</b>", "<code>CROP:140</code>",
         "Truncates every read to this length from the start, regardless of quality",
         "When the last N cycles failed across the whole run"],
        ["<b>HEADCROP</b>", "<code>HEADCROP:10</code>",
         "Removes exactly N bases from the start of every read",
         "Random-hexamer bias in RNA-seq, or the fill-in bias in bisulfite libraries"],
        ["<b>AVGQUAL</b>", "<code>AVGQUAL:20</code>",
         "Drops the read if its mean quality is below the threshold", "Optional extra filter"],
        ["<b>TOPHRED33</b>", "<code>TOPHRED33</code>",
         "Converts quality encoding to Phred+33", "Rescuing ancient pre-2011 Phred+64 data"],
    ]))

    b.append(h3("Decoding the ILLUMINACLIP parameters"))
    b.append(p("This is the step everyone copies without understanding. The six colon-separated fields are:"))
    b.append(kv([
        ("<code>TruSeq3-PE-2.fa</code>", "The adapter FASTA. Use <b>TruSeq3-PE-2.fa</b> for modern paired-end Illumina "
                                         "(it contains the extra sequences needed for palindrome detection), "
                                         "<b>NexteraPE-PE.fa</b> for Nextera/tagmentation libraries including ATAC-seq."),
        ("<code>2</code> &mdash; seed mismatches", "How many mismatches are tolerated in the initial 16-base seed. "
                                                   "2 is standard; raising it slows things down for little gain."),
        ("<code>30</code> &mdash; palindrome clip threshold", "Alignment score required for palindrome (read-through) "
                                                              "detection. 30 corresponds to about 50 matching bases. "
                                                              "This mode is very accurate, so a high threshold is safe."),
        ("<code>10</code> &mdash; simple clip threshold", "Score required to clip an adapter found directly in one read. "
                                                          "10 is roughly 17 bases. Lowering it below ~8 starts trimming "
                                                          "real sequence by chance."),
        ("<code>2</code> &mdash; minAdapterLength", "<i>Optional, palindrome mode only.</i> The shortest adapter fragment "
                                                    "worth removing. The default is 8; setting <b>2</b> makes read-through "
                                                    "detection far more sensitive and is widely recommended."),
        ("<code>True</code> &mdash; keepBothReads", "<i>Optional, palindrome mode only.</i> After read-through, the two "
                                                    "mates carry the same insert, so R2 is technically redundant. "
                                                    "<b>Set this to True</b> &mdash; otherwise R2 is deleted and your "
                                                    "pairs silently become singletons, which breaks most aligners' "
                                                    "expectations."),
    ]))
    b.append(figure("illuminaclip.svg",
        "Trimmomatic clips adapters two ways. Simple mode aligns the adapter against a single read and needs roughly "
        "17 bases to trigger. Palindrome mode aligns read 1 against the reverse complement of read 2, so when the "
        "insert is shorter than the read length it can detect read-through down to a couple of bases.",
        note_="Schematic."))

    b.append(h3("Single-end mode"))
    b.append(code('''
trimmomatic SE -threads 8 -phred33 \\
  00_raw/sample1.fastq.gz 02_trimmed/sample1.trimmed.fq.gz \\
  ILLUMINACLIP:TruSeq3-SE.fa:2:30:10 \\
  LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:36
''', "bash"))
    b.append(p("Single-end mode takes one input and one output, and the <code>SE</code> adapter FASTA. Note that "
               "palindrome mode is unavailable here &mdash; with only one read there is nothing to align against &mdash; "
               "so short adapter tails are harder to catch. This is one concrete reason paired-end data is easier to "
               "clean."))

    b.append(h3("Looping over many samples"))
    b.append(code('''
#!/usr/bin/env bash
set -euo pipefail
ADAPTERS="$CONDA_PREFIX/share/trimmomatic/adapters/TruSeq3-PE-2.fa"
mkdir -p 02_trimmed logs

for r1 in 00_raw/*_R1.fastq.gz; do
    sample=$(basename "$r1" _R1.fastq.gz)
    echo "[$(date +%T)] Trimming $sample"
    trimmomatic PE -threads 8 -phred33 \\
      "00_raw/${sample}_R1.fastq.gz" "00_raw/${sample}_R2.fastq.gz" \\
      "02_trimmed/${sample}_R1.paired.fq.gz" "02_trimmed/${sample}_R1.unpaired.fq.gz" \\
      "02_trimmed/${sample}_R2.paired.fq.gz" "02_trimmed/${sample}_R2.unpaired.fq.gz" \\
      "ILLUMINACLIP:${ADAPTERS}:2:30:10:2:True" \\
      LEADING:3 TRAILING:3 SLIDINGWINDOW:4:20 MINLEN:36 \\
      2> "logs/${sample}.trimmomatic.log"
done

# MultiQC parses Trimmomatic logs natively
multiqc logs/ 01_qc/ -o 01_qc -n post_trim_report
''', "bash"))
    b.append(note("<p>Skip <code>-trimlog</code> for production runs. It writes one line per read &mdash; a 25 million "
                  "read pair sample produces a multi-gigabyte text file. Use it only when debugging on a small subset. "
                  "The summary written to stderr is what you actually want, and MultiQC reads it.</p>", "tip"))

    b.append(h3("Trimmomatic vs fastp vs Trim Galore &mdash; which should you use?"))
    b.append(table(["", "Trimmomatic", "fastp", "Trim Galore"], [
        ["Language / runtime", "Java", "C++", "Perl wrapper around Cutadapt"],
        ["Speed (30&times; WGS)", "Slowest (~3&ndash;5&times; fastp)", "Fastest", "Moderate"],
        ["Adapter detection", "Manual &mdash; you supply the FASTA", "Automatic (overlap analysis)", "Automatic for common kits"],
        ["QC report", "None (text summary only)", "HTML + JSON", "Runs FastQC for you"],
        ["Poly-G / poly-X removal", "No", "Yes", "Via <code>--nextseq</code>"],
        ["Overlap base correction", "No", "Yes (<code>--correction</code>)", "No"],
        ["Control over step order", "<b>Explicit and total</b>", "Fixed internal order", "Limited"],
        ["Output files (PE)", "4 (paired + unpaired)", "2", "2 + reports"],
        ["Best for", "Reproducing published pipelines; when you need exact, documented control",
         "New projects; speed and built-in QC", "RNA-seq and bisulfite (RRBS-aware)"],
    ]))
    b.append(note("<p><b>Practical recommendation.</b> For a new project, fastp is the better default: faster, "
                  "auto-detecting, and it hands you a QC report. Choose Trimmomatic when you are reproducing a "
                  "published analysis, following a lab SOP that specifies it, or when you genuinely need a step "
                  "sequence that other tools will not let you express. All three produce very similar results on "
                  "typical data &mdash; the choice matters far less than remembering to trim adapters at all.</p>", "tip"))

    b.append(h2("5.6 Other trimmers: Trim Galore and Cutadapt"))
    b.append(code('''
# Trim Galore (wrapper around Cutadapt + FastQC) - very popular for RNA-seq and bisulfite
trim_galore --paired --quality 20 --length 36 --fastqc \\
  --output_dir 02_trimmed 00_raw/sample1_R1.fastq.gz 00_raw/sample1_R2.fastq.gz

# RRBS bisulfite libraries need special handling of the MspI fill-in
trim_galore --paired --rrbs --output_dir 02_trimmed R1.fastq.gz R2.fastq.gz

# Cutadapt with explicit adapter sequences (when you know them)
cutadapt -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \\
         -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \\
         -q 20 -m 36 -j 8 \\
         -o 02_trimmed/s1_R1.fq.gz -p 02_trimmed/s1_R2.fq.gz \\
         00_raw/sample1_R1.fastq.gz 00_raw/sample1_R2.fastq.gz
''', "bash"))
    b.append(h3("Common adapter sequences"))
    b.append(table(["Kit", "Read 1 adapter", "Read 2 adapter", "Trimmomatic FASTA"], [
        ["Illumina TruSeq", "<code>AGATCGGAAGAGCACACGTCTGAACTCCAGTCA</code>",
         "<code>AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT</code>", "<code>TruSeq3-PE-2.fa</code>"],
        ["Nextera / Tn5 (incl. ATAC)", "<code>CTGTCTCTTATACACATCT</code>",
         "<code>CTGTCTCTTATACACATCT</code>", "<code>NexteraPE-PE.fa</code>"],
        ["BGI/MGI", "<code>AAGTCGGAGGCCAAGCGGTC</code>", "<code>AAGTCGGATCGTAGCCATGT</code>", "&mdash; (supply your own)"],
        ["Small RNA (TruSeq)", "<code>TGGAATTCTCGGGTGCCAAGG</code>", "&mdash;", "&mdash; (supply your own)"],
    ]))

    b.append(h2("5.7 How much trimming is too much?"))
    b.append(ul([
        "<b>Always</b> remove adapters. There is no downside.",
        "<b>Be gentle with quality trimming.</b> Modern aligners soft-clip bad ends themselves. Aggressive trimming "
        "(e.g. Q30 sliding windows) shortens reads, reduces mappability and can <i>bias</i> variant calling by removing "
        "the very reads carrying a mismatch.",
        "<b>Never quality-trim before base-quality-score-recalibration-based workflows more than necessary</b> &mdash; "
        "GATK best practices assume mild trimming only.",
        "<b>For RNA-seq quantification</b>, adapter trimming plus a light quality trim is enough; several benchmarks show "
        "aggressive trimming reduces accuracy.",
        "<b>For de novo assembly</b>, be stricter &mdash; errors cost you graph complexity.",
        "<b>Enforce a minimum length</b> (usually 30&ndash;36 bp) so short reads do not multi-map everywhere.",
    ]))

    b.append(h2("5.8 Contamination screening"))
    b.append(code('''
# Quick taxonomic screen of a subsample with Kraken2
seqkit sample -n 200000 -s 1 00_raw/sample1_R1.fastq.gz -o /tmp/sub.fq.gz
kraken2 --db /refs/kraken2/standard --threads 8 --report screen.report /tmp/sub.fq.gz > /dev/null
head -8 screen.report
''', "bash"))
    b.append(out('''
 92.41  184820  184820  U       0       unclassified
  7.59   15180     102  R       1       root
  7.12   14240      88  D       2         Bacteria
  0.31     620      12  D    2759         Eukaryota
  0.28     560     560  S    4932           Saccharomyces cerevisiae
'''))
    b.append(p("For human samples a high unclassified fraction is expected (the standard Kraken DB is microbial). "
               "What you are looking for is an unexpected <i>dominant</i> species &mdash; mycoplasma, E. coli, yeast, "
               "or mouse in a human xenograft."))

    b.append(h2("5.9 QC acceptance checklist"))
    b.append(table(["Metric", "Green", "Amber", "Red"], [
        ["% bases &ge; Q30", "&gt;90%", "80&ndash;90%", "&lt;80%"],
        ["Reads passing filter", "&gt;95%", "85&ndash;95%", "&lt;85%"],
        ["Adapter content after trimming", "&lt;0.1%", "0.1&ndash;1%", "&gt;1%"],
        ["Duplication (WGS)", "&lt;15%", "15&ndash;30%", "&gt;30%"],
        ["GC distribution", "Matches expectation", "Slight shoulder", "Clearly bimodal"],
        ["Insert size peak", "&gt; read length, unimodal", "Broad", "Peak below read length (huge read-through)"],
        ["Sample-to-sample consistency", "All similar in MultiQC", "One mild outlier", "Outliers correlate with condition (= batch effect)"],
    ]))
    b.append(note("<p>Look at MultiQC <b>before</b> you look at your biology. If one sample is an outlier in library size, "
                  "duplication or GC, decide what to do with it <i>now</i> &mdash; not after it has distorted your differential "
                  "expression results.</p>", "tip"))
    return write_page("qc.html", "5. QC &amp; trimming", "".join(b))


def alignment():
    b = [h1("6. Read alignment",
            "Mapping reads to a reference: which aligner, how indexes work, read groups, duplicate marking and BAM QC.")]

    b.append(h2("6.1 Choosing an aligner"))
    b.append(table(["Aligner", "Use for", "Splice-aware", "Notes"], [
        ["<b>BWA-MEM / BWA-MEM2</b>", "DNA short reads &ge;70 bp (WGS, WES, panels)", "No", "The de facto standard; MEM2 is ~2&times; faster, same output"],
        ["<b>Bowtie2</b>", "DNA, ChIP-seq, ATAC-seq, small genomes", "No", "Excellent end-to-end and local modes; standard for ATAC"],
        ["<b>HISAT2</b>", "RNA-seq", "Yes", "Fast, memory-light; good for a laptop or big cohorts"],
        ["<b>STAR</b>", "RNA-seq, fusion detection, single-cell", "Yes", "Most sensitive to junctions; needs ~32 GB RAM for human"],
        ["<b>minimap2</b>", "Long reads (ONT, PacBio), also spliced long reads", "Optional (<code>-x splice</code>)", "The universal long-read aligner"],
        ["<b>Bismark</b>", "Bisulfite / methylation", "No", "Wraps Bowtie2/HISAT2 with C&rarr;T conversion logic"],
        ["<b>Salmon / kallisto</b>", "RNA quantification without alignment", "n/a", "Selective alignment to the transcriptome; very fast"],
    ]))
    b.append(note("<p><b>Genome vs transcriptome.</b> Aligning RNA reads with a DNA aligner is a classic beginner error: "
                  "reads spanning exon&ndash;exon junctions will fail to map or be soft-clipped. Use a splice-aware aligner "
                  "(STAR/HISAT2) against the genome, or a transcriptome quantifier (Salmon/kallisto).</p>", "warn"))

    b.append(h2("6.2 Preparing the reference"))
    b.append(code('''
mkdir -p refs && cd refs

# Human primary assembly (no patches, no alt contigs) from GENCODE/Ensembl
wget ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_45/GRCh38.primary_assembly.genome.fa.gz
gunzip GRCh38.primary_assembly.genome.fa.gz
mv GRCh38.primary_assembly.genome.fa GRCh38.fa

# Indexes needed by different tools
samtools faidx GRCh38.fa                      # .fai  - random access
gatk CreateSequenceDictionary -R GRCh38.fa    # .dict - required by GATK/Picard
bwa index GRCh38.fa                           # ~1 hour, ~5 GB of index files
# or, much faster:
bwa-mem2 index GRCh38.fa
''', "bash"))
    b.append(out('''
[bwa_index] Pack FASTA... 22.37 sec
[bwa_index] Construct BWT for the packed sequence...
[BWTIncCreate] textLength=6199845082, availableWord=448041352
[bwa_index] 2653.44 seconds elapse.
[bwa_index] Update BWT... 18.55 sec
[bwa_index] Pack forward-only FASTA... 15.29 sec
[bwa_index] Construct SA from BWT and Occ... 1198.31 sec
'''))
    b.append(note("<p>Build the index <b>once</b> and share it (symlink into each project). Never rebuild per sample. "
                  "Keep the FASTA, .fai, .dict and aligner index together in one directory, and record the exact source URL "
                  "and release number in your README.</p>", "tip"))

    b.append(h2("6.3 Aligning with BWA-MEM"))
    b.append(code('''
SAMPLE=sample1
bwa mem -t 16 \\
  -R "@RG\\tID:${SAMPLE}\\tSM:${SAMPLE}\\tPL:ILLUMINA\\tLB:lib1\\tPU:HKNVTDRXX.1.${SAMPLE}" \\
  refs/GRCh38.fa \\
  02_trimmed/${SAMPLE}_R1.fq.gz 02_trimmed/${SAMPLE}_R2.fq.gz \\
  2> logs/${SAMPLE}.bwa.log \\
| samtools sort -@ 4 -m 2G -o 03_aligned/${SAMPLE}.sorted.bam -

samtools index 03_aligned/${SAMPLE}.sorted.bam
''', "bash"))
    b.append(h3("Read groups &mdash; do not skip this"))
    b.append(p("The <code>@RG</code> line tags every read with its sample and library. GATK and most multi-sample tools "
               "<b>refuse to run</b> without it, and it is how you merge lanes safely."))
    b.append(kv([
        ("ID", "Unique read group identifier (often flowcell.lane)."),
        ("SM", "Sample name &mdash; this is what appears as the column name in your VCF."),
        ("PL", "Platform: ILLUMINA, ONT, PACBIO, MGI."),
        ("LB", "Library &mdash; used by duplicate marking to know which reads could be PCR duplicates of each other."),
        ("PU", "Platform unit: flowcell.lane.barcode &mdash; the finest unit for base recalibration."),
    ]))
    b.append(h3("Useful BWA-MEM flags"))
    b.append(kv([
        ("-t 16", "Threads."),
        ("-M", "Mark shorter split hits as secondary (needed by some older Picard versions)."),
        ("-K 100000000", "Fixed chunk size &mdash; makes output deterministic regardless of thread count."),
        ("-Y", "Use soft clipping for supplementary alignments (helps SV callers)."),
        ("-p", "Input is interleaved paired FASTQ."),
    ]))
    b.append(out('''
[M::bwa_idx_load_from_disk] read 3171 ALT contigs
[M::process] read 1600000 sequences (240000000 bp)...
[M::mem_pestat] analyzing insert size distribution for orientation FR...
[M::mem_pestat] (25, 50, 75) percentile: (178, 214, 262)
[M::mem_pestat] low and high boundaries for proper pairs: (10, 430)
[M::mem_process_seqs] Processed 1600000 reads in 412.331 CPU sec, 26.442 real sec
[main] Real time: 4821.663 sec; CPU: 71204.882 sec
'''))
    b.append(note("<p>The <code>mem_pestat</code> lines are free QC: they tell you the observed insert size distribution. "
                  "If the median is far from what your TapeStation said, something is wrong with the library or the trimming.</p>", "tip"))

    b.append(h2("6.4 Other aligners, same shape"))
    b.append(code('''
# Bowtie2 (ATAC/ChIP): allow long fragments, no discordant/mixed junk
bowtie2 -x refs/GRCh38 -1 R1.fq.gz -2 R2.fq.gz \\
  --very-sensitive -X 2000 --no-mixed --no-discordant -p 16 \\
  --rg-id S1 --rg SM:S1 --rg PL:ILLUMINA \\
  2> logs/S1.bt2.log | samtools sort -@4 -o S1.bam -

# HISAT2 (RNA), reverse-stranded library
hisat2 -x refs/grch38_index -1 R1.fq.gz -2 R2.fq.gz \\
  --rna-strandness RF --dta -p 16 --summary-file logs/S1.hisat2.txt \\
  | samtools sort -@4 -o S1.rna.bam -

# STAR (RNA), two-pass, coordinate-sorted BAM + gene counts in one go
STAR --genomeDir refs/star_index --readFilesIn R1.fq.gz R2.fq.gz \\
  --readFilesCommand zcat --runThreadN 16 --twopassMode Basic \\
  --outSAMtype BAM SortedByCoordinate --quantMode GeneCounts \\
  --outFileNamePrefix 03_aligned/S1.

# minimap2 (long reads)
minimap2 -ax map-ont -t 16 refs/GRCh38.fa reads.fq.gz | samtools sort -@4 -o ont.bam -
minimap2 -ax map-hifi -t 16 refs/GRCh38.fa hifi.fq.gz | samtools sort -@4 -o hifi.bam -
''', "bash"))
    b.append(out('''
24881354 reads; of these:
  24881354 (100.00%) were paired; of these:
    412883 (1.66%) aligned concordantly 0 times
    19882117 (79.91%) aligned concordantly exactly 1 time
    4586354 (18.43%) aligned concordantly >1 times
98.72% overall alignment rate
'''))

    b.append(h2("6.5 Post-alignment processing"))
    b.append(flow("From raw BAM to analysis-ready BAM", [
        ("Sort by coordinate", "samtools sort"),
        ("Merge lanes/runs (if any)", "samtools merge, keeping distinct @RG per lane"),
        ("Mark duplicates", "gatk MarkDuplicates or samtools markdup"),
        ("(DNA/GATK) Base quality score recalibration", "gatk BaseRecalibrator + ApplyBQSR using known-sites VCFs"),
        ("Index", "samtools index &rarr; .bai"),
        ("QC the BAM", "flagstat, stats, mosdepth, qualimap, CollectInsertSizeMetrics"),
    ]))
    b.append(h3("Marking duplicates"))
    b.append(code('''
# GATK/Picard - the standard for DNA variant calling
gatk MarkDuplicates \\
  -I 03_aligned/sample1.sorted.bam \\
  -O 03_aligned/sample1.markdup.bam \\
  -M 01_qc/sample1.dupmetrics.txt \\
  --CREATE_INDEX true \\
  --VALIDATION_STRINGENCY LENIENT

# samtools alternative (faster, needs name-sort -> fixmate -> coord-sort)
samtools sort -n -@ 8 -o /tmp/name.bam 03_aligned/sample1.sorted.bam
samtools fixmate -m -@ 8 /tmp/name.bam /tmp/fix.bam
samtools sort -@ 8 -o /tmp/pos.bam /tmp/fix.bam
samtools markdup -@ 8 -s /tmp/pos.bam 03_aligned/sample1.markdup.bam
samtools index 03_aligned/sample1.markdup.bam
''', "bash"))
    b.append(out('''
## METRICS CLASS  picard.sam.DuplicationMetrics
LIBRARY  UNPAIRED_READS_EXAMINED  READ_PAIRS_EXAMINED  UNMAPPED_READS  UNPAIRED_READ_DUPLICATES  READ_PAIR_DUPLICATES  READ_PAIR_OPTICAL_DUPLICATES  PERCENT_DUPLICATION  ESTIMATED_LIBRARY_SIZE
lib1     65071                    24701059             211507          8812                      1531244               102883                        0.062147             198442183
'''))
    b.append(note("<p><b>Mark, do not remove.</b> Duplicates are flagged with FLAG bit 1024, and callers ignore them "
                  "automatically. Keeping them means you can always re-evaluate. "
                  "<b>Never</b> deduplicate amplicon/panel data by position (every read starts at the same primer site) &mdash; "
                  "use UMIs instead. <b>Do not</b> deduplicate standard bulk RNA-seq at all.</p>", "warn"))
    b.append(h3("Base quality score recalibration (BQSR)"))
    b.append(code('''
gatk BaseRecalibrator \\
  -I 03_aligned/sample1.markdup.bam -R refs/GRCh38.fa \\
  --known-sites refs/dbsnp_155.hg38.vcf.gz \\
  --known-sites refs/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz \\
  -O 03_aligned/sample1.recal.table

gatk ApplyBQSR \\
  -I 03_aligned/sample1.markdup.bam -R refs/GRCh38.fa \\
  --bqsr-recal-file 03_aligned/sample1.recal.table \\
  -O 03_aligned/sample1.analysisready.bam
''', "bash"))
    b.append(p("BQSR builds an empirical error model from mismatches at sites that are <i>not</i> known variants, and corrects "
               "systematic biases in the reported qualities. It needs a good known-sites VCF, so for non-model organisms it is "
               "often skipped (or bootstrapped from a first round of high-confidence calls)."))

    b.append(h2("6.6 BAM quality control"))
    b.append(code('''
samtools flagstat 03_aligned/sample1.markdup.bam > 01_qc/sample1.flagstat.txt
samtools stats    03_aligned/sample1.markdup.bam > 01_qc/sample1.stats.txt
samtools idxstats 03_aligned/sample1.markdup.bam | head

# Fast, accurate coverage (much faster than bedtools/GATK for this)
mosdepth --by 1000 --threads 4 01_qc/sample1 03_aligned/sample1.markdup.bam

# Exome/panel: coverage restricted to the capture targets
mosdepth --by targets.bed --thresholds 1,10,20,30,50 01_qc/sample1_target sample1.markdup.bam

# Insert size distribution
gatk CollectInsertSizeMetrics -I sample1.markdup.bam \\
  -O 01_qc/sample1.insert.txt -H 01_qc/sample1.insert.pdf

# Everything in one report
qualimap bamqc -bam sample1.markdup.bam -outdir 01_qc/qualimap_sample1 --java-mem-size=8G
multiqc 01_qc -o 01_qc -n alignment_multiqc
''', "bash"))
    b.append(out('''
chr1    248956422       4021883 12
chr2    242193529       4113092 9
chr3    198295559       3390118 7

>>> mosdepth summary (sample1.mosdepth.summary.txt)
chrom   length      bases        mean    min  max
chr1    248956422   7461234511   29.97   0    4821
chr2    242193529   7284119023   30.08   0    3910
total   3088269832  92531884420  29.96   0    9214

>>> region coverage thresholds (targets)
chrom   1X      10X     20X     30X     50X
total   0.9991  0.9942  0.9781  0.9203  0.6114
'''))
    b.append(figure("coverage_profile.svg",
        "Read depth along a chromosome. The mean is far less informative than the uniformity: deletions drop coverage, duplications raise it, and repetitive regions produce sharp dropouts where reads cannot be placed uniquely.",
        note_=SIM, width=680))
    b.append(h3("Metrics that matter, and their targets"))
    b.append(table(["Metric", "Target (human WGS)", "Interpretation if off"], [
        ["Overall mapping rate", "&gt;95%", "Low = wrong reference, contamination, or under-trimmed adapters"],
        ["Properly paired", "&gt;90%", "Low = library/insert problems, chimeras, or a rearranged genome"],
        ["Duplicate rate", "&lt;15&ndash;20%", "High = low input DNA, too many PCR cycles"],
        ["Mean depth", "As designed (e.g. 30&times;)", "Check the <i>uniformity</i>, not just the mean"],
        ["% target &ge;20&times; (exome)", "&gt;90%", "Low = poor capture efficiency or insufficient depth"],
        ["MAPQ0 fraction", "&lt;5&ndash;10%", "High = repetitive regions, or a reference with alt contigs handled incorrectly"],
        ["Insert size", "Unimodal, ~150&ndash;400 bp", "Bimodal = adapter dimer or mixed libraries"],
        ["Error rate (samtools stats)", "&lt;0.5%", "High = poor chemistry or wrong species"],
    ]))

    b.append(h2("6.7 Visual inspection with IGV"))
    b.append(p("You must be able to look at alignments. Load <code>sample.bam</code> + <code>.bai</code> and the reference "
               "into IGV (free desktop app, or igv.org/app in a browser)."))
    b.append(ul([
        "<b>Grey reads</b> = normal; coloured bases = mismatches to the reference.",
        "<b>Half-height / white reads</b> = MAPQ 0 (multi-mapping) &mdash; distrust variants supported only by these.",
        "<b>Coloured read outlines</b> = anomalous insert size or orientation &rarr; possible structural variant.",
        "<b>Soft-clip display</b> (right-click &rarr; Show soft-clipped bases) reveals breakpoints.",
        "<b>Strand bias</b>: a variant seen only on forward-strand reads is usually an artefact.",
        "<b>Group by / colour by</b> read group, sample or haplotype to compare tumour vs normal directly.",
    ]))
    b.append(code('''
# Make a tiny BAM slice you can download and open on your laptop
samtools view -b sample1.markdup.bam chr7:140,730,000-140,760,000 > tp53_region.bam
samtools index tp53_region.bam

# Batch-generate IGV screenshots for a list of variants
cat > igv_batch.txt <<'EOF'
new
genome hg38
load sample1.markdup.bam
snapshotDirectory ./igv_snaps
goto chr7:140753336
sort base
snapshot BRAF_V600E.png
exit
EOF
igv.sh -b igv_batch.txt
''', "bash"))
    return write_page("alignment.html", "6. Alignment", "".join(b))


def variants():
    b = [h1("7. DNA variant calling",
            "Germline and somatic SNVs and indels: GATK best practices, bcftools, filtering, annotation and interpretation.")]

    b.append(h2("7.1 What is a variant call, really?"))
    b.append(p("At each genomic position the caller asks: given the pile of reads, their base calls and their qualities, "
               "what genotype best explains the data? It is a probabilistic model, not a lookup. Modern callers "
               "(GATK HaplotypeCaller, FreeBayes, DeepVariant) do <b>local haplotype assembly</b>: they reassemble the reads "
               "in an active region into candidate haplotypes, which handles indels and clustered variants far better than "
               "naive per-base pileup counting."))
    b.append(table(["Variant class", "Size", "Typical caller"], [
        ["SNV / SNP", "1 bp substitution", "HaplotypeCaller, DeepVariant, bcftools, FreeBayes"],
        ["Indel", "1&ndash;50 bp insertion or deletion", "HaplotypeCaller, DeepVariant"],
        ["MNV", "Adjacent substitutions on the same haplotype", "HaplotypeCaller (as one record)"],
        ["Structural variant", "&gt;50 bp: DEL, DUP, INV, INS, TRA", "Manta, Delly, Sniffles &mdash; see chapter 8"],
        ["CNV", "Copy number gain/loss", "CNVkit, GATK gCNV, Control-FREEC &mdash; chapter 8"],
        ["Repeat expansion", "STR expansions", "ExpansionHunter, Straglr"],
    ]))

    b.append(figure("umi_duplicates.svg",
        "Without UMIs, reads sharing a start position are indistinguishable from PCR duplicates and get discarded. A UMI tags each original molecule before amplification, so genuine independent molecules are retained &mdash; essential for low-frequency somatic and ctDNA variant detection.",
        note_="Schematic."))
    b.append(h2("7.2 Germline calling: GATK best practices"))
    b.append(flow("Germline short variant discovery", [
        ("Analysis-ready BAM", "aligned, duplicate-marked, BQSR-applied (chapter 6)"),
        ("Per-sample calling in GVCF mode", "gatk HaplotypeCaller -ERC GVCF &rarr; sample.g.vcf.gz"),
        ("Consolidate samples", "GenomicsDBImport (or CombineGVCFs for small cohorts)"),
        ("Joint genotyping", "gatk GenotypeGVCFs &rarr; cohort.vcf.gz"),
        ("Filter", "VQSR for large cohorts, or hard filters for 1-few samples"),
        ("Normalise + decompose", "bcftools norm -m -both -f ref.fa"),
        ("Annotate", "VEP / SnpEff / ANNOVAR + gnomAD, ClinVar"),
        ("Prioritise &amp; review", "inheritance model, allele frequency, predicted impact, IGV check"),
    ]))
    b.append(h3("Step 1 &mdash; per-sample GVCF"))
    b.append(code('''
gatk --java-options "-Xmx8g" HaplotypeCaller \\
  -R refs/GRCh38.fa \\
  -I 03_aligned/sample1.analysisready.bam \\
  -O 04_variants/sample1.g.vcf.gz \\
  -ERC GVCF \\
  -L refs/wgs_calling_regions.interval_list \\
  --native-pair-hmm-threads 4
''', "bash"))
    b.append(p("A GVCF records <i>every</i> position, including reference blocks with their confidence. That is what makes "
               "joint genotyping possible later: the caller can distinguish 'this sample is hom-ref here' from 'we had no data here'."))
    b.append(out('''
chr1  10001  .  T  <NON_REF>  .  .  END=10056  GT:DP:GQ:MIN_DP:PL  0/0:24:60:21:0,63,945
chr1  17385  .  G  A,<NON_REF>  842.77  .  DP=54  GT:AD:DP:GQ:PL  0/1:27,27,0:54:99:873,0,861,954,942,1896
'''))
    b.append(h3("Step 2 &mdash; joint genotyping"))
    b.append(code('''
# Build a GenomicsDB from all sample GVCFs (scale to hundreds of samples)
gatk GenomicsDBImport \\
  --genomicsdb-workspace-path 04_variants/gdb_chr1 \\
  -L chr1 \\
  --sample-name-map metadata/gvcf_map.txt \\
  --batch-size 50 --reader-threads 4

# gvcf_map.txt is two tab-separated columns: sampleName <TAB> path/to/sample.g.vcf.gz

gatk GenotypeGVCFs \\
  -R refs/GRCh38.fa \\
  -V gendb://04_variants/gdb_chr1 \\
  -O 04_variants/cohort.chr1.vcf.gz
''', "bash"))
    b.append(h3("Step 3 &mdash; filtering"))
    b.append(p("With &ge;30 exomes or &ge;10 WGS samples, use <b>VQSR</b> (machine learning against known truth sets). "
               "With one or a few samples, use <b>hard filters</b>. Split SNPs and indels &mdash; they need different thresholds."))
    b.append(code('''
# Separate SNPs and indels
gatk SelectVariants -V cohort.vcf.gz -select-type SNP   -O snps.vcf.gz
gatk SelectVariants -V cohort.vcf.gz -select-type INDEL -O indels.vcf.gz

# Recommended GATK hard filters for SNPs
gatk VariantFiltration -V snps.vcf.gz -O snps.filt.vcf.gz \\
  -filter "QD < 2.0"                --filter-name "QD2" \\
  -filter "QUAL < 30.0"             --filter-name "QUAL30" \\
  -filter "SOR > 3.0"               --filter-name "SOR3" \\
  -filter "FS > 60.0"               --filter-name "FS60" \\
  -filter "MQ < 40.0"               --filter-name "MQ40" \\
  -filter "MQRankSum < -12.5"       --filter-name "MQRankSum-12.5" \\
  -filter "ReadPosRankSum < -8.0"   --filter-name "ReadPosRankSum-8"

# Recommended hard filters for indels
gatk VariantFiltration -V indels.vcf.gz -O indels.filt.vcf.gz \\
  -filter "QD < 2.0"              --filter-name "QD2" \\
  -filter "QUAL < 30.0"           --filter-name "QUAL30" \\
  -filter "FS > 200.0"            --filter-name "FS200" \\
  -filter "ReadPosRankSum < -20.0" --filter-name "ReadPosRankSum-20"

gatk MergeVcfs -I snps.filt.vcf.gz -I indels.filt.vcf.gz -O cohort.filtered.vcf.gz
''', "bash"))
    b.append(details("What those annotations mean", kv([
        ("QD", "Quality by Depth &mdash; variant confidence divided by depth. Low QD = lots of reads but weak evidence."),
        ("FS", "Fisher Strand &mdash; Phred-scaled strand bias. High FS = the variant appears mostly on one strand (artefact)."),
        ("SOR", "Strand Odds Ratio &mdash; another strand bias measure, better for high-coverage data."),
        ("MQ", "Root-mean-square mapping quality of reads at the site. Low MQ = repetitive region."),
        ("MQRankSum", "Do alt-supporting reads have systematically worse mapping quality than ref-supporting ones?"),
        ("ReadPosRankSum", "Does the alt allele always appear near read ends? That is a classic artefact signature."),
    ])))

    b.append(h2("7.3 The lightweight alternative: bcftools"))
    b.append(p("For bacteria, small genomes, teaching, or a quick look, the bcftools pipeline is one line and needs no "
               "known-sites resources."))
    b.append(code('''
bcftools mpileup -Ou -f refs/genome.fa -q 20 -Q 20 --annotate FORMAT/AD,FORMAT/DP sample.bam \\
| bcftools call -mv -Ou \\
| bcftools norm -f refs/genome.fa -m -both -Oz -o calls.vcf.gz

tabix -p vcf calls.vcf.gz

# Quality filtering
bcftools filter -s LOWQUAL -e 'QUAL<30 || DP<10 || MQ<40' calls.vcf.gz -Oz -o calls.filt.vcf.gz
bcftools view -f PASS calls.filt.vcf.gz | bcftools stats - | grep "^SN"
''', "bash"))
    b.append(out('''
SN      0       number of records:      28471
SN      0       number of SNPs: 26109
SN      0       number of indels:       2362
SN      0       number of multiallelic sites:   0
'''))
    b.append(note("<p><code>-m -both</code> in <code>bcftools norm</code> splits multiallelic sites into separate rows and "
                  "left-aligns indels. Do this before any comparison, annotation or merging &mdash; otherwise the same variant "
                  "written two different ways will look like two different variants.</p>", "tip"))

    b.append(h2("7.4 Somatic variant calling (tumour vs normal)"))
    b.append(p("Somatic calling is harder: variants are present in only a fraction of cells (subclonal), tumours are "
               "aneuploid and impure, and you must separate somatic from germline. The standard is a matched normal sample "
               "plus a panel of normals to catch recurrent artefacts."))
    b.append(flow("Somatic short variant workflow (GATK Mutect2)", [
        ("Tumour + matched normal BAMs", "same pipeline, same reference, ideally same batch"),
        ("Panel of Normals (PoN)", "call on many normals, keep recurrent artefact sites"),
        ("Mutect2", "joint tumour/normal calling with a germline resource (gnomAD AF)"),
        ("GetPileupSummaries + CalculateContamination", "estimate cross-sample contamination"),
        ("LearnReadOrientationModel", "model FFPE / oxoG artefacts"),
        ("FilterMutectCalls", "apply all the above into FILTER"),
        ("Annotate + review", "VEP, OncoKB/CIViC, IGV inspection of every reportable variant"),
    ]))
    b.append(code('''
# 1. Call
gatk Mutect2 \\
  -R refs/GRCh38.fa \\
  -I tumour.bam -I normal.bam \\
  -normal NORMAL_SAMPLE_NAME \\
  --germline-resource refs/af-only-gnomad.hg38.vcf.gz \\
  --panel-of-normals refs/pon.vcf.gz \\
  --f1r2-tar-gz f1r2.tar.gz \\
  -O somatic.unfiltered.vcf.gz

# 2. Read orientation artefacts (FFPE C>T, oxoG G>T)
gatk LearnReadOrientationModel -I f1r2.tar.gz -O read-orientation-model.tar.gz

# 3. Contamination
gatk GetPileupSummaries -I tumour.bam -V refs/small_exac_common_3.hg38.vcf.gz \\
  -L refs/small_exac_common_3.hg38.vcf.gz -O tumour.pileups.table
gatk CalculateContamination -I tumour.pileups.table -O contamination.table \\
  --tumor-segmentation segments.table

# 4. Filter
gatk FilterMutectCalls -R refs/GRCh38.fa -V somatic.unfiltered.vcf.gz \\
  --contamination-table contamination.table \\
  --tumor-segmentation segments.table \\
  --ob-priors read-orientation-model.tar.gz \\
  -O somatic.filtered.vcf.gz

bcftools view -f PASS somatic.filtered.vcf.gz -Oz -o somatic.pass.vcf.gz
''', "bash"))
    b.append(out('''
chr7  140753336  .  A  T  .  PASS  AS_FilterStatus=SITE;DP=412;TLOD=88.42;POPAF=6.00
  GT:AD:AF:DP:F1R2:F2R1  0/1:298,114:0.276:412:142,55:156,59
'''))
    b.append(p("Read that as: 114 of 412 reads support the alt allele, giving a variant allele fraction (AF) of 0.276. "
               "The F1R2/F2R1 counts are balanced, so this is not an orientation artefact. This is the BRAF V600E hotspot."))
    b.append(note("<p><b>No matched normal?</b> Tumour-only calling is possible but you will need aggressive filtering against "
                  "gnomAD population frequencies to remove germline variants, and your false-positive rate will be much higher. "
                  "Never report tumour-only somatic calls clinically without orthogonal validation.</p>", "warn"))

    b.append(h2("7.5 Annotation"))
    b.append(code('''
# Ensembl VEP - the most complete annotator
vep -i somatic.pass.vcf.gz -o annotated.vcf --vcf --cache --offline \\
    --assembly GRCh38 --species homo_sapiens \\
    --everything --fork 8 \\
    --custom refs/clinvar.vcf.gz,ClinVar,vcf,exact,0,CLNSIG,CLNDN \\
    --plugin CADD,refs/whole_genome_SNVs.tsv.gz

# SnpEff - lighter and faster
snpEff -v GRCh38.105 input.vcf.gz > annotated.vcf
SnpSift annotate refs/clinvar.vcf.gz annotated.vcf > annotated.clinvar.vcf

# Pull an analysis table out of the annotated VCF
bcftools +split-vep annotated.vcf -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%SYMBOL\\t%Consequence\\t%IMPACT\\t%gnomADg_AF\\t%CLNSIG\\n' \\
  -d -A tab > variants_table.tsv
head -4 variants_table.tsv
''', "bash"))
    b.append(out('''
chr1   17385     G  A  WASH7P   downstream_gene_variant  MODIFIER  0.2841   .
chr7   140753336 A  T  BRAF     missense_variant         MODERATE  .        Pathogenic
chr17  7674220   C  T  TP53     stop_gained              HIGH      .        Pathogenic
chr13  32340301  AG A  BRCA2    frameshift_variant       HIGH      1.2e-05  Pathogenic
'''))
    b.append(table(["Annotation source", "Gives you"], [
        ["<b>Consequence (SO terms)</b>", "missense, stop_gained, frameshift, splice_acceptor, synonymous, intron..."],
        ["<b>IMPACT</b>", "HIGH / MODERATE / LOW / MODIFIER &mdash; a quick triage axis"],
        ["<b>gnomAD AF</b>", "Population allele frequency &mdash; common = almost never a rare disease cause"],
        ["<b>ClinVar CLNSIG</b>", "Curated clinical significance (Pathogenic / Benign / VUS)"],
        ["<b>CADD, REVEL, SIFT, PolyPhen</b>", "In-silico deleteriousness predictions (supporting evidence only)"],
        ["<b>SpliceAI</b>", "Predicted splicing impact, including deep intronic variants"],
        ["<b>COSMIC / OncoKB / CIViC</b>", "Somatic cancer relevance and actionability"],
    ]))

    b.append(h2("7.6 Filtering strategy for rare disease"))
    b.append(code('''
# A typical prioritisation cascade for a trio / singleton
bcftools view -f PASS annotated.vcf.gz \\
| bcftools filter -i 'INFO/gnomADg_AF < 0.001 || INFO/gnomADg_AF="."' \\
| bcftools filter -i 'INFO/IMPACT="HIGH" || INFO/IMPACT="MODERATE"' \\
| bcftools filter -i 'FORMAT/DP >= 10 & FORMAT/GQ >= 20' \\
  -Oz -o candidates.vcf.gz

bcftools stats candidates.vcf.gz | grep "number of records"
''', "bash"))
    b.append(out('''
SN      0       number of records:      37
'''))
    b.append(ol([
        "<b>Quality:</b> keep PASS, depth &ge;10&ndash;20, GQ &ge;20.",
        "<b>Frequency:</b> for a rare dominant disorder, AF &lt; 0.0001; recessive, AF &lt; 0.01.",
        "<b>Impact:</b> HIGH (LoF) and MODERATE (missense) first; do not forget splice and deep-intronic if nothing is found.",
        "<b>Inheritance:</b> de novo (absent in both parents), homozygous recessive, compound heterozygous, X-linked.",
        "<b>Gene relevance:</b> intersect with a phenotype-driven gene panel (HPO terms, PanelApp, Exomiser).",
        "<b>Manual review:</b> open every surviving candidate in IGV before you believe it.",
    ]))
    b.append(note("<p><b>ACMG/AMP guidelines</b> define how to classify a variant as Pathogenic, Likely Pathogenic, VUS, "
                  "Likely Benign or Benign using weighted evidence codes (PVS1, PS1&ndash;4, PM1&ndash;6, PP1&ndash;5, BA1, BS1&ndash;4, BP1&ndash;7). "
                  "Any clinical interpretation must follow them &mdash; a bioinformatic filter is not a diagnosis.</p>", "key"))

    b.append(h2("7.7 Benchmarking your calls"))
    b.append(p("The Genome in a Bottle (GIAB) consortium provides truth sets for reference samples (HG001&ndash;HG007). "
               "Running your pipeline on GIAB data and comparing to truth is the only honest way to know your sensitivity "
               "and precision."))
    b.append(code('''
# hap.py / rtg vcfeval - the standard comparison tools
hap.py truth.vcf.gz query.vcf.gz \\
  -f HG002_confident_regions.bed \\
  -r refs/GRCh38.fa \\
  -o benchmark_results --engine=vcfeval --threads 8
''', "bash"))
    b.append(out('''
Type    Filter  TRUTH.TOTAL  TP       FN     QUERY.TOTAL  FP     METRIC.Recall  METRIC.Precision  METRIC.F1_Score
INDEL   PASS    525469       509821   15648  521003       9214   0.970218       0.982314          0.976229
SNP     PASS    3365152      3341887  23265  3352104      10217  0.993087       0.996962          0.995021
'''))
    return write_page("variants.html", "7. Variant calling", "".join(b))


def svcnv():
    b = [h1("8. Structural variants &amp; copy number",
            "Everything larger than 50 bp: deletions, duplications, inversions, translocations and copy-number profiles.")]

    b.append(h2("8.1 The classes of structural variation"))
    b.append(table(["Type", "Abbrev.", "Description", "Short-read signature"], [
        ["Deletion", "DEL", "Segment lost", "Larger-than-expected insert size; drop in coverage; split reads"],
        ["Duplication", "DUP", "Segment present in extra copies", "Smaller/inverted insert pairs; coverage increase"],
        ["Insertion", "INS", "Novel sequence inserted", "Unmapped mates, soft clips &mdash; hardest for short reads"],
        ["Inversion", "INV", "Segment flipped", "Read pairs in FF or RR orientation instead of FR"],
        ["Translocation", "BND/TRA", "Segment moved between chromosomes", "Read pairs mapping to two chromosomes"],
        ["Copy number variant", "CNV", "Gain/loss of copies (quantitative)", "Read-depth change over a region"],
        ["Mobile element insertion", "MEI", "Alu/LINE-1/SVA insertion", "Clipped reads matching repeat consensus"],
    ]))
    b.append(note("<p>SVs affect far more base pairs per genome than SNVs and cause many Mendelian diseases and cancers, "
                  "yet short reads detect them poorly. If SVs are your primary question, use long reads &mdash; "
                  "sensitivity roughly doubles.</p>", "key"))

    b.append(figure("sv_signatures.svg",
        "Short-read structural variant callers work from anomalies in how read pairs map. A deletion stretches the apparent insert size, a duplication reverses mate order, and an inversion puts both mates on the same strand.",
        note_="Schematic."))
    b.append(h2("8.2 The four evidence types"))
    b.append(flow("How callers find a structural variant", [
        ("Read pair (PE) signature", "insert size or orientation deviates from the library distribution"),
        ("Split read (SR) signature", "one read aligns in two pieces across the breakpoint &rarr; base-pair resolution"),
        ("Read depth (RD)", "coverage rises or falls &rarr; copy number, good for large events"),
        ("De novo assembly", "assemble the locus and align contigs to the reference &rarr; the most accurate, slowest"),
    ]))
    b.append(p("Good callers combine several. Manta and Delly use PE+SR(+assembly); CNVkit and Control-FREEC use RD; "
               "long-read callers (Sniffles2, cuteSV) mostly use within-read signatures, which is why they are so much better."))

    b.append(h2("8.3 Calling SVs from short reads with Manta"))
    b.append(code('''
# Configure, then run - Manta uses a two-step workflow
configManta.py \\
  --bam 03_aligned/sample1.markdup.bam \\
  --referenceFasta refs/GRCh38.fa \\
  --runDir 05_sv/manta_sample1

05_sv/manta_sample1/runWorkflow.py -j 16

# Results
ls 05_sv/manta_sample1/results/variants/
''', "bash"))
    b.append(out('''
candidateSmallIndels.vcf.gz    diploidSV.vcf.gz    candidateSV.vcf.gz
diploidSV.vcf.gz.tbi           candidateSV.vcf.gz.tbi

>>> zcat diploidSV.vcf.gz | grep -v "^#" | head -3
chr1  1234500  MantaDEL:1:0:1:0:0:0  N  <DEL>  621  PASS  END=1239800;SVTYPE=DEL;SVLEN=-5300;IMPRECISE  GT:GQ:PR     0/1:621:32,18
chr5  8891201  MantaDUP:2:1:1:0:0:0  N  <DUP:TANDEM>  480  PASS  END=8904100;SVTYPE=DUP;SVLEN=12899  GT:GQ:PR:SR  0/1:480:41,22:19,11
chr9  1300012  MantaBND:3:0:1:0:0:0  N  N[chr22:2380011[  512  PASS  SVTYPE=BND;MATEID=MantaBND:3:0:1:0:0:1  GT:GQ:PR  0/1:512:28,15
'''))
    b.append(kv([
        ("SVTYPE", "DEL, DUP, INV, INS, BND (breakend, used for translocations)."),
        ("SVLEN", "Length; negative for deletions."),
        ("END", "The other coordinate of the event."),
        ("IMPRECISE / CIPOS / CIEND", "Breakpoint known only within a confidence interval (no split-read support)."),
        ("PR / SR", "Paired-read and split-read support, as ref,alt counts."),
        ("&lt;DEL&gt; symbolic ALT", "The ALT is a symbol, not a sequence &mdash; SV VCFs need SV-aware tools to interpret."),
    ]))
    b.append(h3("Other short-read SV callers"))
    b.append(code('''
# Delly - very good for germline + somatic, one command per type or all at once
delly call -g refs/GRCh38.fa -o sample1.bcf 03_aligned/sample1.markdup.bam
bcftools view sample1.bcf > sample1.sv.vcf

# Somatic mode with a matched normal
delly call -g refs/GRCh38.fa -o tumour.bcf tumour.bam normal.bam
delly filter -f somatic -o somatic.sv.bcf -s samples.tsv tumour.bcf

# LUMPY/smoove - convenient wrapper, good for cohorts
smoove call --name sample1 --fasta refs/GRCh38.fa -p 8 \\
  --genotype 03_aligned/sample1.markdup.bam --outdir 05_sv/
''', "bash"))
    b.append(note("<p>Short-read SV callers disagree a lot. Standard practice is to run 2&ndash;3 callers and keep the "
                  "consensus (<code>SURVIVOR merge</code> or <code>Jasmine</code>), then manually inspect anything you will report.</p>", "tip"))
    b.append(code('''
# Merge callsets: within 1000 bp, agreeing on type, supported by >=2 callers
ls manta.vcf delly.vcf lumpy.vcf > vcf_list.txt
SURVIVOR merge vcf_list.txt 1000 2 1 1 0 50 merged_consensus.vcf
''', "bash"))

    b.append(h2("8.4 Copy number analysis"))
    b.append(p("CNV callers work from read depth, normalised against a reference of matched normal samples to remove "
               "GC and capture biases. The output is log2 copy ratio per bin, segmented into regions of constant copy number."))
    b.append(code('''
# CNVkit - designed for targeted/exome data, works on WGS too
# 1. Build a reference from several normal samples (essential!)
cnvkit.py batch normal*.bam --normal \\
  --targets targets.bed --fasta refs/GRCh38.fa \\
  --annotate refFlat.txt --output-reference my_reference.cnn

# 2. Call CNVs in tumours against it
cnvkit.py batch tumour*.bam -r my_reference.cnn \\
  --output-dir 05_cnv/ --diagram --scatter -p 8

# 3. Absolute copy number, adjusting for purity and ploidy
cnvkit.py call 05_cnv/tumour1.cns -y -m clonal --purity 0.7 \\
  -o 05_cnv/tumour1.call.cns
''', "bash"))
    b.append(out('''
chromosome  start      end        gene      log2       depth    probes  weight   cn
chr7        55019017   55211628   EGFR      2.1841     412.7    188     162.3    9
chr9        21802635   22120000   CDKN2A    -2.8712    12.4      42      38.1    0
chr17       7565097    7590856    TP53      -0.9821    98.2      31      28.7    1
chr8        127735434  127742951  MYC       1.4402     288.1     14      12.9    5
'''))
    b.append(figure("cnv_log2.svg",
        "A tumour copy-number profile. Each dot is a genomic bin and the black lines are segmented copy-number calls. Focal high-level amplification (EGFR) and homozygous deletion (CDKN2A) are the classic driver events in glioblastoma.",
        note_=SIM, width=700))
    b.append(p("log2 ratio 0 = normal diploid; +1 &asymp; 4 copies; &minus;1 &asymp; 1 copy (heterozygous deletion); "
               "strongly negative &asymp; homozygous deletion. Here EGFR is highly amplified and CDKN2A is homozygously deleted "
               "&mdash; a textbook glioblastoma profile."))
    b.append(code('''
# GATK germline CNV (gCNV) - for rare disease exome/WGS cohorts
gatk PreprocessIntervals -R refs/GRCh38.fa -L targets.bed \\
  --bin-length 0 --interval-merging-rule OVERLAPPING_ONLY -O targets.preprocessed.interval_list
gatk CollectReadCounts -I sample1.bam -L targets.preprocessed.interval_list \\
  --interval-merging-rule OVERLAPPING_ONLY -O sample1.counts.hdf5
gatk DetermineGermlineContigPloidy --input sample1.counts.hdf5 \\
  --contig-ploidy-priors priors.tsv --output ploidy --output-prefix cohort
gatk GermlineCNVCaller --run-mode COHORT --input sample1.counts.hdf5 \\
  --contig-ploidy-calls ploidy/cohort-calls -L targets.preprocessed.interval_list \\
  --interval-merging-rule OVERLAPPING_ONLY --output gcnv --output-prefix cohort
''', "bash"))

    b.append(h2("8.5 Long-read SV calling &mdash; the better way"))
    b.append(code('''
# Align long reads
minimap2 -ax map-ont -t 16 --MD refs/GRCh38.fa reads.fq.gz \\
  | samtools sort -@ 4 -o ont.bam - && samtools index ont.bam

# Sniffles2 - fast, accurate, supports population merging
sniffles --input ont.bam --vcf sample.sniffles.vcf.gz \\
  --reference refs/GRCh38.fa --threads 16 --minsupport auto

# cuteSV - another strong option, tunable per platform
cuteSV ont.bam refs/GRCh38.fa sample.cutesv.vcf ./tmp \\
  --max_cluster_bias_INS 100 --diff_ratio_merging_INS 0.3 \\
  --max_cluster_bias_DEL 100 --diff_ratio_merging_DEL 0.3 -t 16
''', "bash"))
    b.append(out('''
chr2  47641559  Sniffles2.DEL.3F2S  N  <DEL>  60  PASS  SVTYPE=DEL;SVLEN=-2841;END=47644400;SUPPORT=38;AF=0.487  GT:GQ:DR:DV  0/1:60:40:38
chr16 2103871   Sniffles2.INS.11A   N  <INS>  60  PASS  SVTYPE=INS;SVLEN=3120;END=2103871;SUPPORT=41;AF=0.512   GT:GQ:DR:DV  0/1:60:39:41
'''))
    b.append(table(["", "Short reads", "Long reads"], [
        ["Deletions &gt;1 kb", "Good", "Excellent"],
        ["Insertions", "Poor (cannot span)", "Excellent &mdash; the biggest gain"],
        ["Repeat-region SVs", "Very poor", "Good"],
        ["Breakpoint resolution", "Approximate unless split reads", "Base-pair, with the inserted sequence"],
        ["SVs found per human genome", "~5,000&ndash;10,000", "~20,000&ndash;25,000"],
        ["Cost", "Low", "Higher"],
    ]))

    b.append(h2("8.6 Annotating and interpreting SVs"))
    b.append(code('''
# AnnotSV - the standard for clinical SV annotation
AnnotSV -SVinputFile diploidSV.vcf.gz -genomeBuild GRCh38 \\
        -outputFile annotated_SV.tsv -SVminSize 50

# Quick gene overlap with bedtools
bcftools query -f '%CHROM\\t%POS\\t%INFO/END\\t%INFO/SVTYPE\\n' diploidSV.vcf.gz \\
  | awk '$3!="." && $3>$2' | sort -k1,1 -k2,2n > sv.bed
bedtools intersect -a sv.bed -b refs/genes.bed -wa -wb | cut -f1-4,8 | head
''', "bash"))
    b.append(out('''
chr1  1234500  1239800  DEL  NPHP4
chr5  8891201  8904100  DUP  TRIO
chr9  21802635 22120000 DEL  CDKN2A
'''))
    b.append(ul([
        "<b>Frequency filter:</b> compare against gnomAD-SV, DGV, 1000G SV. Common SVs are usually benign.",
        "<b>Gene content:</b> does it delete a whole gene, truncate one, or fuse two? Whole-gene deletions of "
        "haploinsufficient genes (pLI &gt; 0.9) are strong candidates.",
        "<b>Regulatory impact:</b> does it disrupt a TAD boundary or delete an enhancer?",
        "<b>Fusion potential:</b> in cancer, in-frame gene fusions (BCR-ABL1, EML4-ALK, TMPRSS2-ERG) are directly actionable.",
        "<b>Always visualise:</b> IGV with 'view as pairs' and soft clips shown, or samplot/IGV-reports for batch review.",
    ]))
    b.append(code('''
# Generate review images for a list of SVs
samplot vcf --vcf diploidSV.vcf.gz -d 05_sv/plots/ -O png \\
  -b 03_aligned/sample1.markdup.bam > samplot_commands.sh
''', "bash"))
    return write_page("sv-cnv.html", "8. SV &amp; CNV", "".join(b))


if __name__ == "__main__":
    for f in (qc, alignment, variants, svcnv):
        print("wrote", f())
