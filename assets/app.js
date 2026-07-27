/* NGS Academy - tiny front-end: theme, nav, TOC, search, copy, highlight */
(function () {
  "use strict";

  /* ---------- theme ---------- */
  var root = document.documentElement;
  var saved = null;
  try { saved = localStorage.getItem("ngs-theme"); } catch (e) {}
  root.setAttribute("data-theme", saved || "light");
  var tb = document.getElementById("themeToggle");
  if (tb) tb.addEventListener("click", function () {
    var next = root.getAttribute("data-theme") === "dark" ? "light" : "dark";
    root.setAttribute("data-theme", next);
    try { localStorage.setItem("ngs-theme", next); } catch (e) {}
  });

  /* ---------- mobile nav ---------- */
  var sb = document.getElementById("sidebar");
  var nt = document.getElementById("navToggle");
  if (nt && sb) nt.addEventListener("click", function () { sb.classList.toggle("open"); });
  document.addEventListener("click", function (e) {
    if (window.innerWidth < 820 && sb && sb.classList.contains("open") &&
        !sb.contains(e.target) && e.target !== nt) sb.classList.remove("open");
  });

  /* ---------- sidebar filter ---------- */
  var s = document.getElementById("search");
  if (s) s.addEventListener("input", function () {
    var q = s.value.toLowerCase().trim();
    document.querySelectorAll("#sidebar li").forEach(function (li) {
      li.classList.toggle("hide", q !== "" && li.textContent.toLowerCase().indexOf(q) === -1);
    });
    document.querySelectorAll(".nav-sec").forEach(function (sec) {
      var ul = sec.nextElementSibling, any = false;
      if (ul) ul.querySelectorAll("li").forEach(function (li) { if (!li.classList.contains("hide")) any = true; });
      sec.classList.toggle("hide", !any);
    });
  });
  document.addEventListener("keydown", function (e) {
    if (e.key === "/" && document.activeElement !== s) { e.preventDefault(); if (s) s.focus(); }
  });

  /* ---------- table of contents ---------- */
  var list = document.getElementById("tocList");
  var heads = document.querySelectorAll(".content h2, .content h3");
  if (list && heads.length) {
    heads.forEach(function (h) {
      if (!h.id) return;
      var li = document.createElement("li");
      if (h.tagName === "H3") li.className = "lv3";
      var a = document.createElement("a");
      a.href = "#" + h.id;
      a.textContent = h.textContent.replace(/\s+/g, " ").trim();
      li.appendChild(a); list.appendChild(li);
    });
    var links = list.querySelectorAll("a");
    var obs = new IntersectionObserver(function (entries) {
      entries.forEach(function (en) {
        if (!en.isIntersecting) return;
        links.forEach(function (l) {
          l.classList.toggle("on", l.getAttribute("href") === "#" + en.target.id);
        });
      });
    }, { rootMargin: "-70px 0px -75% 0px" });
    heads.forEach(function (h) { if (h.id) obs.observe(h); });
  }

  /* ---------- copy buttons ---------- */
  document.querySelectorAll(".copy").forEach(function (btn) {
    btn.addEventListener("click", function () {
      var code = btn.closest(".codeblock").querySelector("code");
      var txt = code.innerText;
      var done = function () { btn.textContent = "Copied!"; setTimeout(function () { btn.textContent = "Copy"; }, 1400); };
      if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(txt).then(done, done);
      } else {
        var ta = document.createElement("textarea");
        ta.value = txt; document.body.appendChild(ta); ta.select();
        try { document.execCommand("copy"); } catch (e) {}
        document.body.removeChild(ta); done();
      }
    });
  });

  /* ---------- lightweight shell/python highlighter ---------- */
  var KW = /\b(if|then|else|elif|fi|for|in|do|done|while|case|esac|function|return|export|source|import|from|def|lambda|library|process|workflow|rule|input|output|script|shell|params|channel|not|and|or|None|True|False)\b/g;
  var TOOLS = /\b(fastqc|multiqc|fastp|trimmomatic|cutadapt|bwa|bwa-mem2|bowtie2|bowtie2-build|hisat2|hisat2-build|STAR|minimap2|samtools|bcftools|bedtools|bgzip|tabix|gatk|picard|freebayes|salmon|kallisto|featureCounts|htseq-count|macs3|macs2|bamCoverage|bamCompare|computeMatrix|plotHeatmap|plotProfile|plotCorrelation|alignmentSieve|multiBigwigSummary|bamPEFragmentSize|bismark|deduplicate_bismark|bismark_methylation_extractor|bismark_genome_preparation|bismark2report|bismark2summary|kraken2|bracken|metaphlan|humann|megahit|spades\.py|metaspades\.py|unicycler|flye|canu|hifiasm|verkko|racon|medaka|medaka_consensus|polypolish|pilon|quast\.py|busco|checkm2|gtdbtk|metabat2|NanoPlot|filtlong|dorado|modkit|sniffles|cuteSV|clair3|whatshap|qualimap|vep|snpEff|SnpSift|nextflow|snakemake|seqkit|prefetch|fasterq-dump|fastq-dump|trim_galore|cellranger|scanpy|salmon|stringtie|gffread|mosdepth|vcftools|plink|jellyfish|meryl|merqury\.sh|purge_dups|yahs|bakta|prokka|braker\.pl|RepeatMasker|RepeatModeler|BuildDatabase|eggnog-mapper|interproscan\.sh|annotatePeaks\.pl|findMotifsGenome\.pl|meme-chip|idr|hap\.py|SURVIVOR|samplot|AnnotSV|delly|smoove|cnvkit\.py|isoseq3|pbmm2|flair|arriba|qiime|conda|mamba|docker|singularity|sbatch|squeue|sacct|scancel|awk|sed|grep|cut|sort|uniq|wc|head|tail|zcat|gzip|xargs|wget|curl|md5sum|chmod|mkdir|paste|tr|less|python3|Rscript|java)\b/g;

  function esc(s) { return s.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;"); }

  document.querySelectorAll(".codeblock:not(.output) pre code").forEach(function (c) {
    var lines = c.textContent.split("\n");
    var html = lines.map(function (raw) {
      // whole-line comment
      var m = raw.match(/^(\s*)(#.*)$/);
      if (m) return esc(m[1]) + '<span class="tok-cmt">' + esc(m[2]) + "</span>";

      var body = raw, tail = "";
      var ci = body.search(/\s#(\s|$)/);
      if (ci > -1) { tail = body.slice(ci); body = body.slice(0, ci); }

      // tokenise the code part so we never match inside emitted markup
      var out = "";
      var re = /("[^"]*"|'[^']*'|(?:^|(?<=\s))--?[A-Za-z][\w-]*|\b\d+(?:\.\d+)?\b|[A-Za-z_][\w.\-]*)/g;
      var last = 0, mm;
      while ((mm = re.exec(body)) !== null) {
        out += esc(body.slice(last, mm.index));
        var t = mm[0], cls = null;
        if (/^["']/.test(t)) cls = "tok-str";
        else if (/^-/.test(t)) cls = "tok-flag";
        else if (/^\d/.test(t)) cls = "tok-num";
        else {
          TOOLS.lastIndex = 0; KW.lastIndex = 0;
          var mt = t.match(TOOLS);
          if (mt && mt[0] === t) cls = "tok-fn";
          else { var mk = t.match(KW); if (mk && mk[0] === t) cls = "tok-kw"; }
        }
        out += cls ? '<span class="' + cls + '">' + esc(t) + "</span>" : esc(t);
        last = mm.index + t.length;
      }
      out += esc(body.slice(last));
      if (tail) out += '<span class="tok-cmt">' + esc(tail) + "</span>";
      return out;
    });
    c.innerHTML = html.join("\n");
  });

  /* ---------- interactive flowcharts ---------- */
  document.querySelectorAll("[data-flow]").forEach(function (fig) {
    var nodes = Array.prototype.slice.call(fig.querySelectorAll(".fnode"));
    var total = nodes.length;
    var prevBtn  = fig.querySelector("[data-fprev]");
    var nextBtn  = fig.querySelector("[data-fnext]");
    var resetBtn = fig.querySelector("[data-freset]");
    var bar      = fig.querySelector(".flow-prog i");
    var count    = fig.querySelector(".flow-count");
    var cursor   = -1;

    function panelOf(node) {
      var p = node.nextElementSibling;
      return (p && p.classList.contains("fdetail")) ? p : null;
    }
    function collapse(node) {
      node.setAttribute("aria-expanded", "false");
      var p = panelOf(node);
      if (p) { p.classList.remove("open"); p.style.maxHeight = null; }
    }
    function expand(node) {
      node.setAttribute("aria-expanded", "true");
      var p = panelOf(node);
      if (p) { p.classList.add("open"); p.style.maxHeight = p.scrollHeight + "px"; }
    }
    function sync() {
      nodes.forEach(function (n, i) { n.classList.toggle("done", i < cursor); });
      var pct = total ? Math.max(0, (cursor + 1)) / total * 100 : 0;
      if (bar) bar.style.width = pct + "%";
      if (count) count.textContent = Math.max(0, cursor + 1) + " / " + total;
      if (prevBtn) prevBtn.disabled = cursor <= 0;
      if (nextBtn) {
        nextBtn.disabled = cursor >= total - 1;
        nextBtn.textContent = cursor < 0 ? "Start \u2192" : "Next step \u2192";
      }
    }
    function goTo(i, scroll) {
      if (i < 0 || i >= total) return;
      nodes.forEach(collapse);
      cursor = i;
      expand(nodes[i]);
      sync();
      if (scroll) {
        var r = nodes[i].getBoundingClientRect();
        if (r.top < 70 || r.bottom > window.innerHeight - 20) {
          nodes[i].scrollIntoView({ behavior: "smooth", block: "center" });
        }
      }
    }

    nodes.forEach(function (node, i) {
      node.addEventListener("click", function () {
        if (node.getAttribute("aria-expanded") === "true") {
          collapse(node); cursor = i - 1; sync();
        } else { goTo(i, false); }
      });
      node.addEventListener("keydown", function (e) {
        if (e.key === "ArrowDown" && nodes[i + 1]) { e.preventDefault(); nodes[i + 1].focus(); }
        if (e.key === "ArrowUp"   && nodes[i - 1]) { e.preventDefault(); nodes[i - 1].focus(); }
      });
    });
    if (nextBtn)  nextBtn.addEventListener("click",  function () { goTo(cursor + 1, true); });
    if (prevBtn)  prevBtn.addEventListener("click",  function () { goTo(cursor - 1, true); });
    if (resetBtn) resetBtn.addEventListener("click", function () {
      nodes.forEach(function (n) { collapse(n); n.classList.remove("done"); });
      cursor = -1; sync();
    });
    sync();
  });

  // keep open panels correctly sized on resize
  window.addEventListener("resize", function () {
    document.querySelectorAll(".fdetail.open").forEach(function (p) {
      p.style.maxHeight = p.scrollHeight + "px";
    });
  });

  /* ---------- heading anchors ---------- */
  document.querySelectorAll(".content h2[id], .content h3[id]").forEach(function (h) {
    h.style.cursor = "pointer";
    h.title = "Click to copy link to this section";
    h.addEventListener("click", function () { location.hash = h.id; });
  });
})();
