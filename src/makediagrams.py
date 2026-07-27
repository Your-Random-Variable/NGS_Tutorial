"""Hand-built SVG schematic diagrams for NGS Tutorial by Ankur.

These are conceptual illustrations (molecules, read pileups, file structure) that
cannot be produced from data. Written as plain SVG so they scale crisply and stay tiny.
"""
import os

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "assets", "fig")
os.makedirs(OUT, exist_ok=True)

NAVY, TEAL, ORANGE, PURPLE, RED = "#0b5d8f", "#0e7c6b", "#a8620b", "#5b4a9e", "#a92a2a"
GREY, LINE, TXT, MUT = "#8fa1b5", "#d9e1ea", "#16212e", "#5f7288"
MONO = "ui-monospace,'SFMono-Regular',Consolas,monospace"
SANS = "-apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,Helvetica,Arial,sans-serif"


def write(name, w, h, body, title=""):
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" '
           f'width="100%" role="img" aria-label="{title}" '
           f'font-family="{SANS}">\n<rect width="{w}" height="{h}" fill="white"/>\n'
           f'{body}\n</svg>')
    with open(os.path.join(OUT, name), "w", encoding="utf-8") as fh:
        fh.write(svg)
    print("  fig/" + name)


def t(x, y, s, size=11, fill=TXT, anchor="start", weight="normal", mono=False, style=""):
    fam = f' font-family="{MONO}"' if mono else ""
    st = f' font-style="{style}"' if style else ""
    return (f'<text x="{x}" y="{y}" font-size="{size}" fill="{fill}" '
            f'text-anchor="{anchor}" font-weight="{weight}"{fam}{st}>{s}</text>')


def rect(x, y, w, h, fill="none", stroke=LINE, rx=3, sw=1, extra=""):
    return (f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{rx}" fill="{fill}" '
            f'stroke="{stroke}" stroke-width="{sw}" {extra}/>')


def line(x1, y1, x2, y2, stroke=GREY, sw=1, dash=""):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{stroke}" stroke-width="{sw}"{d}/>'


ARROW = ('<defs><marker id="a" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" '
         f'markerHeight="6" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="{MUT}"/></marker>'
         '<marker id="ar" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" '
         f'markerHeight="6" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="{RED}"/></marker></defs>')


# ---------------------------------------------------------------- 1. Paired-end reads
def diag_paired_end():
    b = [ARROW]
    b.append(t(300, 18, "Paired-end sequencing: what the machine actually reads", 12, TXT, "middle", "bold"))
    # fragment
    b.append(rect(60, 40, 480, 20, "#eef2f7", "#c3ceda"))
    b.append(t(300, 54, "DNA fragment  (insert size = 320 bp)", 10, MUT, "middle"))
    # adapters
    b.append(rect(20, 40, 40, 20, "#e0d7f5", PURPLE))
    b.append(rect(540, 40, 40, 20, "#e0d7f5", PURPLE))
    b.append(t(40, 54, "AD", 8.5, PURPLE, "middle", "bold"))
    b.append(t(560, 54, "AD", 8.5, PURPLE, "middle", "bold"))
    # R1 / R2
    b.append(f'<path d="M62,78 L212,78" stroke="{NAVY}" stroke-width="9" stroke-linecap="round"/>')
    b.append(f'<path d="M200,78 l12,0" stroke="{NAVY}" stroke-width="9" marker-end="url(#a)"/>')
    b.append(t(66, 71, "Read 1  →  150 bp", 9.5, NAVY, "start", "bold"))
    b.append(f'<path d="M538,102 L388,102" stroke="{TEAL}" stroke-width="9" stroke-linecap="round"/>')
    b.append(t(534, 95, "←  Read 2   150 bp", 9.5, TEAL, "end", "bold"))
    # unknown middle
    b.append(line(215, 90, 385, 90, GREY, 1, "3 3"))
    b.append(t(300, 87, "20 bp not sequenced", 8.5, MUT, "middle"))
    b.append(line(60, 122, 540, 122, MUT, 1))
    b.append(line(60, 117, 60, 127, MUT, 1)); b.append(line(540, 117, 540, 127, MUT, 1))
    b.append(t(300, 137, "insert size — inferred from where the pair maps", 9, MUT, "middle"))
    b.append(t(300, 158, "If the insert were shorter than 150 bp, each read would run into the "
                         "adapter on the far side (read-through).", 9, RED, "middle"))
    write("paired_end.svg", 600, 172, "\n".join(b), "Paired-end read layout")


# ---------------------------------------------------------------- 2. SV signatures
def diag_sv_signatures():
    b = []
    b.append(t(330, 16, "How structural variants look in short-read alignments", 12, TXT, "middle", "bold"))

    def read(x, w, right, c, y):
        """Draw a read as a bar with a small proportional arrowhead."""
        hh, ah = 4.0, 7.0
        if right:
            body = f'<rect x="{x}" y="{y-hh}" width="{w-ah}" height="{2*hh}" fill="{c}" rx="1"/>'
            head = f'<path d="M{x+w-ah},{y-hh-2} L{x+w},{y} L{x+w-ah},{y+hh+2} z" fill="{c}"/>'
        else:
            body = f'<rect x="{x+ah}" y="{y-hh}" width="{w-ah}" height="{2*hh}" fill="{c}" rx="1"/>'
            head = f'<path d="M{x+ah},{y-hh-2} L{x},{y} L{x+ah},{y+hh+2} z" fill="{c}"/>'
        return body + head

    panels = [
        ("Normal", 0, "reads map at the expected distance,", "both in F/R orientation", TEAL),
        ("Deletion", 1, "mates map further apart", "than the insert distribution predicts", NAVY),
        ("Duplication", 2, "mates in the wrong order", "(R/F instead of F/R)", ORANGE),
        ("Inversion", 3, "both mates on the same strand", "(F/F or R/R)", PURPLE),
    ]
    for name, i, d1, d2, col in panels:
        y = 34 + i * 84
        b.append(rect(10, y, 640, 76, "white", LINE, 4))
        b.append(t(22, y + 18, name, 10.5, col, "start", "bold"))
        b.append(t(22, y + 33, d1, 8.4, MUT))
        b.append(t(22, y + 45, d2, 8.4, MUT))
        rx, rw = 240, 396
        b.append(rect(rx, y + 14, rw, 13, "#eef2f7", "#c3ceda", 2))
        b.append(t(rx + rw / 2, y + 24, "reference genome", 8, MUT, "middle"))
        yy = y + 52
        if i == 0:
            b.append(read(300, 58, True, TEAL, yy)); b.append(read(430, 58, False, TEAL, yy))
            b.append(line(358, yy, 430, yy, GREY, 1, "3 2"))
            b.append(t(394, yy - 9, "320 bp — as expected", 7.6, MUT, "middle"))
        elif i == 1:
            b.append(read(262, 58, True, NAVY, yy)); b.append(read(560, 58, False, NAVY, yy))
            b.append(line(320, yy, 560, yy, RED, 1.1, "3 2"))
            b.append(t(440, yy - 9, "1,850 bp — far too long", 7.6, RED, "middle", "bold"))
            b.append(rect(372, y + 14, 130, 13, "#fbe6e6", RED, 2, 1))
            b.append(t(437, y + 24, "deleted segment", 7.4, RED, "middle", "bold"))
        elif i == 2:
            b.append(read(300, 58, False, ORANGE, yy)); b.append(read(452, 58, True, ORANGE, yy))
            b.append(t(404, yy - 9, "mates point away from each other", 7.6, ORANGE, "middle"))
        else:
            b.append(read(300, 58, True, PURPLE, yy)); b.append(read(452, 58, True, PURPLE, yy))
            b.append(t(404, yy - 9, "both point the same way", 7.6, PURPLE, "middle"))
    write("sv_signatures.svg", 660, 372, "\n".join(b), "Structural variant read signatures")


# ---------------------------------------------------------------- 3. Bisulfite
def diag_bisulfite():
    b = []
    b.append(t(382, 16, "Bisulfite conversion turns methylation into a C/T difference", 12, TXT, "middle", "bold"))
    seq = "ACGTTACGATGCGTAAC"
    meth_idx = {6, 11}   # methylated C positions (both real CpG cytosines)
    x0, dx = 132, 26
    rows = [
        ("Genomic DNA", seq, 52, None),
        ("After bisulfite", None, 108, "bis"),
        ("After PCR / read", None, 164, "read"),
    ]
    for label, s, y, mode in rows:
        b.append(t(122, y + 4, label, 9.5, MUT, "end", "bold"))
        for i, ch in enumerate(seq):
            x = x0 + i * dx
            disp, col, fill = ch, TXT, "white"
            if mode is None:
                if ch == "C":
                    if i in meth_idx:
                        col, fill = RED, "#fbe6e6"
                    else:
                        col, fill = NAVY, "#e6f0f8"
            elif mode == "bis":
                if ch == "C":
                    if i in meth_idx:
                        disp, col, fill = "C", RED, "#fbe6e6"
                    else:
                        disp, col, fill = "U", NAVY, "#e6f0f8"
            else:
                if ch == "C":
                    if i in meth_idx:
                        disp, col, fill = "C", RED, "#fbe6e6"
                    else:
                        disp, col, fill = "T", NAVY, "#e6f0f8"
            b.append(rect(x, y - 13, 22, 22, fill, "#c3ceda", 3))
            b.append(t(x + 11, y + 4, disp, 11, col, "middle", "bold", mono=True))
        if mode is None:
            for i in meth_idx:
                b.append(t(x0 + i * dx + 11, y - 19, "CH₃", 8, RED, "middle", "bold"))
    for y1, y2 in [(66, 92), (122, 148)]:
        b.append(f'<path d="M382,{y1} L382,{y2}" stroke="{MUT}" stroke-width="1.2" '
                 f'marker-end="url(#a)"/>')
    b.append(ARROW)
    b.append(t(394, 82, "unmethylated C → U", 9, NAVY))
    b.append(t(394, 138, "U reads as T", 9, NAVY))
    b.append(rect(132, 194, 500, 44, "#f7f9fb", "#c3ceda", 4))
    b.append(t(146, 212, "Read a C at a CpG  →  that molecule was METHYLATED", 9.5, RED, "start", "bold"))
    b.append(t(146, 229, "Read a T at a CpG  →  that molecule was UNMETHYLATED", 9.5, NAVY, "start", "bold"))
    b.append(t(382, 254, "Methylation level = C / (C + T), counted per site across all reads",
               9, MUT, "middle"))
    write("bisulfite.svg", 692, 268, "\n".join(b), "Bisulfite conversion principle")


# ---------------------------------------------------------------- 4. 10x barcoding
def diag_10x():
    b = [ARROW]
    b.append(t(320, 16, "Droplet single-cell: two tags make counting possible", 12, TXT, "middle", "bold"))
    # droplet
    b.append(f'<circle cx="105" cy="90" r="60" fill="#eef6fb" stroke="{NAVY}" stroke-width="1.4"/>')
    b.append(f'<circle cx="88" cy="82" r="19" fill="#cfe4f2" stroke="{NAVY}" stroke-width="1"/>')
    b.append(t(88, 86, "cell", 8.5, NAVY, "middle", "bold"))
    b.append(f'<circle cx="130" cy="108" r="13" fill="#e0d7f5" stroke="{PURPLE}" stroke-width="1"/>')
    b.append(t(130, 112, "bead", 7.5, PURPLE, "middle", "bold"))
    b.append(t(105, 166, "one droplet", 9, MUT, "middle"))
    for i, (yy, lab) in enumerate([(66, "mRNA"), (100, ""), (122, "")]):
        b.append(f'<path d="M{62+i*6},{yy} q10,-6 20,0 q10,6 20,0" fill="none" '
                 f'stroke="{TEAL}" stroke-width="1.6"/>')
    b.append(t(52, 58, "mRNA", 8, TEAL, "start"))
    b.append(f'<path d="M175,90 L215,90" stroke="{MUT}" stroke-width="1.4" marker-end="url(#a)"/>')
    b.append(t(195, 82, "RT", 8.5, MUT, "middle"))
    # read structure
    x = 232
    parts = [("cell barcode", 16, "#cfe4f2", NAVY, "16 bp"),
             ("UMI", 12, "#e0d7f5", PURPLE, "12 bp")]
    b.append(t(x, 52, "Read 1  (28 bp)", 9.5, TXT, "start", "bold"))
    cx = x
    for lab, w, fill, col, sub in parts:
        ww = w * 8.2
        b.append(rect(cx, 60, ww, 26, fill, col, 3))
        b.append(t(cx + ww / 2, 72, lab, 8.5, col, "middle", "bold"))
        b.append(t(cx + ww / 2, 82, sub, 7.5, col, "middle"))
        cx += ww + 4
    b.append(t(x, 108, "Read 2  (90 bp)", 9.5, TXT, "start", "bold"))
    b.append(rect(x, 116, 235, 26, "#e3f3e8", TEAL, 3))
    b.append(t(x + 117, 133, "cDNA — the actual transcript sequence", 8.5, TEAL, "middle", "bold"))
    b.append(rect(232, 158, 385, 62, "#f7f9fb", "#c3ceda", 4))
    b.append(t(244, 176, "Cell barcode", 9, NAVY, "start", "bold"))
    b.append(t(330, 176, "which droplet (= which cell) this molecule came from", 8.7, MUT))
    b.append(t(244, 194, "UMI", 9, PURPLE, "start", "bold"))
    b.append(t(330, 194, "which original molecule — PCR copies share a UMI", 8.7, MUT))
    b.append(t(244, 212, "Result", 9, TEAL, "start", "bold"))
    b.append(t(330, 212, "counts are molecules, not reads → no PCR duplicate inflation", 8.7, MUT))
    write("tenx_barcoding.svg", 640, 234, "\n".join(b), "10x Genomics read structure")


# ---------------------------------------------------------------- 5. CIGAR / soft clip
def diag_cigar():
    b = [ARROW]
    b.append(t(330, 16, "Reading a CIGAR string in an alignment", 12, TXT, "middle", "bold"))
    b.append(rect(40, 40, 600, 18, "#eef2f7", "#c3ceda", 2))
    b.append(t(340, 53, "reference", 9, MUT, "middle"))
    rows = [
        ("100M", "perfect 100 bp match", [(120, 300, TEAL, "100M")], TEAL, 82),
        ("60M2D40M", "2 bp deleted from the read", 
         [(120, 170, NAVY, "60M"), (170, 182, RED, "2D"), (182, 300, NAVY, "40M")], NAVY, 124),
        ("30S70M", "30 bp soft-clipped — possible SV breakpoint",
         [(60, 120, ORANGE, "30S"), (120, 300, PURPLE, "70M")], PURPLE, 166),
        ("50M1200N50M", "spliced RNA read across an intron",
         [(120, 200, TEAL, "50M"), (200, 460, "#c3ceda", "1200N"), (460, 540, TEAL, "50M")], TEAL, 208),
    ]
    for cig, desc, segs, col, y in rows:
        b.append(t(40, y + 4, cig, 10, col, "start", "bold", mono=True))
        b.append(t(140, y + 4, desc, 8.7, MUT))
        yy = y + 20
        for x1, x2, c, lab in segs:
            if lab.endswith("N"):
                b.append(line(x1, yy, x2, yy, c, 2, "5 3"))
                b.append(t((x1 + x2) / 2, yy - 5, lab, 7.5, MUT, "middle"))
            elif lab.endswith("D"):
                b.append(line(x1, yy, x2, yy, c, 2, "2 2"))
                b.append(t((x1 + x2) / 2, yy - 6, lab, 7.5, c, "middle", "bold"))
            else:
                dash = ' stroke-dasharray="3 2" opacity="0.55"' if lab.endswith("S") else ""
                b.append(f'<line x1="{x1}" y1="{yy}" x2="{x2}" y2="{yy}" stroke="{c}" '
                         f'stroke-width="8" stroke-linecap="round"{dash}/>')
                b.append(t((x1 + x2) / 2, yy + 3.2, lab, 7.5, "white", "middle", "bold"))
        if cig == "30S70M":
            b.append(t(90, yy + 17, "clipped bases are kept in SEQ but not aligned",
                       7.8, ORANGE, "start", style="italic"))
    b.append(rect(40, 246, 600, 26, "#fdf3e3", "#e0b878", 4))
    b.append(t(52, 263, "A pile of soft clips at the same coordinate is the classic signature of a "
                        "structural variant breakpoint.", 9, "#8a6420"))
    write("cigar.svg", 660, 284, "\n".join(b), "CIGAR string anatomy")


# ---------------------------------------------------------------- 6. Duplicates & UMI
def diag_umi():
    b = [ARROW]
    b.append(t(330, 16, "Why UMIs are needed: PCR duplicates vs independent molecules", 12, TXT, "middle", "bold"))
    for col_i, (title, col, sub) in enumerate([
            ("Without UMIs", RED, "identical start positions look like duplicates"),
            ("With UMIs", TEAL, "different tags prove independent molecules")]):
        x0 = 20 + col_i * 330
        b.append(rect(x0, 34, 310, 210, "white", LINE, 4))
        b.append(t(x0 + 155, 52, title, 10.5, col, "middle", "bold"))
        b.append(t(x0 + 155, 66, sub, 8.2, MUT, "middle"))
        b.append(rect(x0 + 20, 78, 270, 12, "#eef2f7", "#c3ceda", 2))
        tags = ["AACC", "GGTA", "TTCG", "AACC"]
        for i in range(4):
            y = 104 + i * 26
            b.append(f'<line x1="{x0+40}" y1="{y}" x2="{x0+200}" y2="{y}" '
                     f'stroke="{NAVY}" stroke-width="8" stroke-linecap="round"/>')
            if col_i == 1:
                tg = tags[i]
                fill = "#fbe6e6" if i == 3 else "#e3f3e8"
                tc = RED if i == 3 else TEAL
                b.append(rect(x0 + 206, y - 8, 42, 16, fill, tc, 3))
                b.append(t(x0 + 227, y + 4, tg, 8, tc, "middle", "bold", mono=True))
            b.append(t(x0 + 30, y + 3.5, f"r{i+1}", 7.5, MUT, "end"))
        if col_i == 0:
            b.append(t(x0 + 155, 222, "3 of 4 discarded as duplicates", 9, RED, "middle", "bold"))
            b.append(t(x0 + 155, 236, "real signal is lost", 8.2, MUT, "middle"))
        else:
            b.append(t(x0 + 155, 222, "3 distinct molecules + 1 true duplicate", 9, TEAL, "middle", "bold"))
            b.append(t(x0 + 155, 236, "accurate molecular count", 8.2, MUT, "middle"))
    write("umi_duplicates.svg", 660, 256, "\n".join(b), "PCR duplicates and UMIs")


# ---------------------------------------------------------------- 7. Coordinate systems
def diag_coords():
    b = []
    b.append(t(320, 16, "The off-by-one trap: 0-based vs 1-based coordinates", 12, TXT, "middle", "bold"))
    seq = "ACGTACGTAC"
    x0, dx = 110, 44
    for i, ch in enumerate(seq):
        x = x0 + i * dx
        b.append(rect(x, 46, 38, 30, "#eef2f7", "#c3ceda", 3))
        b.append(t(x + 19, 67, ch, 13, TXT, "middle", "bold", mono=True))
    b.append(t(100, 40, "1-based (SAM, VCF, GTF)", 9, NAVY, "end", "bold"))
    for i in range(10):
        b.append(t(x0 + i * dx + 19, 40, str(i + 1), 8.5, NAVY, "middle"))
    b.append(t(100, 96, "0-based (BED, BAM internals)", 9, TEAL, "end", "bold"))
    for i in range(11):
        b.append(line(x0 + i * dx, 80, x0 + i * dx, 88, TEAL, 1))
        b.append(t(x0 + i * dx, 98, str(i), 8.5, TEAL, "middle"))
    y = 126
    b.append(rect(x0 + 2 * dx, 46, 3 * dx, 30, "none", RED, 3, 2))
    b.append(f'<path d="M{x0+2*dx},{y} L{x0+5*dx},{y}" stroke="{RED}" stroke-width="1.4"/>')
    b.append(line(x0 + 2 * dx, y - 4, x0 + 2 * dx, y + 4, RED, 1.4))
    b.append(line(x0 + 5 * dx, y - 4, x0 + 5 * dx, y + 4, RED, 1.4))
    b.append(t(x0 + 3.5 * dx, y + 18, "the same 3 bases (GTA)", 9, RED, "middle", "bold"))
    b.append(rect(60, 156, 520, 56, "#f7f9fb", "#c3ceda", 4))
    b.append(t(74, 176, "BED", 9.5, TEAL, "start", "bold"))
    b.append(t(120, 176, "chr1  2  5", 9.5, TXT, "start", mono=True))
    b.append(t(250, 176, "start is 0-based, end is exclusive", 8.7, MUT))
    b.append(t(74, 198, "VCF/GTF", 9.5, NAVY, "start", "bold"))
    b.append(t(140, 198, "chr1  3  5", 9.5, TXT, "start", mono=True))
    b.append(t(250, 198, "both 1-based and inclusive", 8.7, MUT))
    b.append(t(320, 232, "Mixing these silently shifts every feature by one base.",
               9.2, RED, "middle", "bold"))
    write("coordinates.svg", 640, 246, "\n".join(b), "0-based versus 1-based coordinates")


# ---------------------------------------------------------------- 8. Repeat problem
def diag_repeats():
    b = [ARROW]
    b.append(t(330, 16, "Why long reads solve assembly: the repeat problem", 12, TXT, "middle", "bold"))
    b.append(rect(40, 40, 600, 20, "white", "#c3ceda", 2))
    for x, w, lab, c in [(40, 150, "unique A", "#eef2f7"), (190, 110, "REPEAT", "#fdf3e3"),
                         (300, 90, "unique B", "#eef2f7"), (390, 110, "REPEAT", "#fdf3e3"),
                         (500, 140, "unique C", "#eef2f7")]:
        b.append(rect(x, 40, w, 20, c, "#c3ceda", 2))
        col = ORANGE if lab == "REPEAT" else MUT
        b.append(t(x + w / 2, 54, lab, 8.5, col, "middle", "bold"))
    b.append(t(30, 54, "genome", 9, MUT, "end", "bold"))
    b.append(t(30, 88, "short reads", 9, NAVY, "end", "bold"))
    for x in [60, 120, 200, 240, 330, 400, 440, 520, 580]:
        b.append(f'<line x1="{x}" y1="88" x2="{x+52}" y2="88" stroke="{NAVY}" '
                 f'stroke-width="7" stroke-linecap="round"/>')
    b.append(t(245, 110, "reads inside the repeat could come from either copy —", 8.5, RED, "middle"))
    b.append(t(245, 122, "the assembler cannot tell them apart", 8.5, RED, "middle"))
    b.append(t(30, 150, "long read", 9, TEAL, "end", "bold"))
    b.append(f'<line x1="60" y1="150" x2="600" y2="150" stroke="{TEAL}" '
             f'stroke-width="9" stroke-linecap="round"/>')
    b.append(t(330, 172, "one read spans both repeat copies and the unique sequence between them "
                         "→ the order is unambiguous", 8.7, TEAL, "middle", "bold"))
    b.append(rect(40, 188, 600, 44, "#f7f9fb", "#c3ceda", 4))
    b.append(t(54, 206, "Short-read assembly", 9, NAVY, "start", "bold"))
    b.append(t(180, 206, "breaks into contigs at every repeat longer than the read", 8.7, MUT))
    b.append(t(54, 224, "Long-read assembly", 9, TEAL, "start", "bold"))
    b.append(t(180, 224, "resolves them, giving chromosome-scale, often closed genomes", 8.7, MUT))
    write("repeat_problem.svg", 660, 244, "\n".join(b), "Repeats and read length in assembly")


# ---------------------------------------------------------------- 9. ChIP vs input
def diag_chip():
    b = [ARROW]
    b.append(t(320, 16, "Why ChIP-seq needs an input control", 12, TXT, "middle", "bold"))
    import math
    def track(y, label, col, peaks, noise_h=6):
        b.append(t(30, y + 4, label, 9, col, "end", "bold"))
        b.append(line(40, y + 14, 610, y + 14, "#c3ceda", 1))
        pts = []
        for x in range(40, 611, 3):
            h = noise_h * (0.5 + 0.5 * math.sin(x * 0.7) * math.cos(x * 0.31))
            for px, pw, ph in peaks:
                h += ph * math.exp(-((x - px) / pw) ** 2)
            pts.append(f"{x},{y + 14 - h:.1f}")
        b.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{col}" stroke-width="1.3"/>')
    track(46, "ChIP", NAVY, [(150, 16, 34), (300, 14, 12), (455, 15, 30)])
    track(112, "Input", MUT, [(300, 16, 11)])
    b.append(f'<rect x="286" y="30" width="30" height="98" fill="{RED}" opacity="0.07"/>')
    b.append(line(300, 30, 300, 128, RED, 1, "3 3"))
    b.append(t(300, 142, "present in BOTH → open chromatin artefact, not a real binding site",
               8.5, RED, "middle", "bold"))
    for x, lab in [(150, "true peak"), (455, "true peak")]:
        b.append(t(x, 26, lab, 8.5, TEAL, "middle", "bold"))
    b.append(rect(40, 156, 570, 26, "#e6f0f8", "#9ec4de", 4))
    b.append(t(54, 173, "MACS3 compares ChIP against input at every position, so shared "
                        "background is subtracted rather than called.", 8.8, NAVY))
    write("chip_input.svg", 630, 194, "\n".join(b), "ChIP-seq versus input control")


# ---------------------------------------------------------------- 10. ILLUMINACLIP modes
def diag_illuminaclip():
    b = []
    b.append(t(340, 16, "How Trimmomatic's ILLUMINACLIP finds adapters", 12, TXT, "middle", "bold"))

    # ---- simple mode ----
    b.append(rect(14, 32, 652, 116, "white", LINE, 4))
    b.append(t(28, 52, "Simple mode", 10.5, NAVY, "start", "bold"))
    b.append(t(120, 52, "aligns the adapter sequence directly against each read", 8.6, MUT))
    b.append(t(28, 68, "needs ~17 bases to reach a score of 10 — short adapter tails are missed",
               8.2, MUT, style="italic"))
    b.append(rect(150, 82, 330, 20, "#e6f0f8", NAVY, 2))
    b.append(t(315, 96, "read (insert sequence)", 8.5, NAVY, "middle"))
    b.append(rect(480, 82, 130, 20, "#e0d7f5", PURPLE, 2))
    b.append(t(545, 96, "adapter", 8.5, PURPLE, "middle", "bold"))
    b.append(t(140, 96, "R1", 9, MUT, "end", "bold"))
    b.append(rect(480, 110, 130, 14, "#f2edfb", PURPLE, 2))
    b.append(t(545, 121, "adapter reference", 7.6, PURPLE, "middle"))
    b.append(f'<path d="M545,106 L545,110" stroke="{PURPLE}" stroke-width="1"/>')
    b.append(t(545, 140, "long enough to detect", 7.8, TEAL, "middle", "bold"))

    # ---- palindrome mode ----
    b.append(rect(14, 158, 652, 168, "white", LINE, 4))
    b.append(t(28, 178, "Palindrome mode", 10.5, TEAL, "start", "bold"))
    b.append(t(160, 178, "aligns R1 against the reverse complement of R2", 8.6, MUT))
    b.append(t(28, 194, "when the insert is shorter than the read, both mates read through into the "
                        "adapter", 8.2, MUT, style="italic"))

    # insert region shared by both reads
    b.append(rect(190, 214, 250, 20, "#e3f3e8", TEAL, 2))
    b.append(t(315, 228, "insert (only 120 bp)", 8.5, TEAL, "middle"))
    b.append(rect(440, 214, 175, 20, "#e0d7f5", PURPLE, 2))
    b.append(t(527, 228, "adapter read-through", 8.2, PURPLE, "middle", "bold"))
    b.append(t(180, 228, "R1 →", 9, NAVY, "end", "bold"))

    b.append(rect(190, 244, 250, 20, "#e3f3e8", TEAL, 2))
    b.append(t(315, 258, "same insert, reverse complement", 8.2, TEAL, "middle"))
    b.append(rect(15, 244, 175, 20, "#e0d7f5", PURPLE, 2))
    b.append(t(102, 258, "adapter read-through", 8.2, PURPLE, "middle", "bold"))
    b.append(t(628, 258, "← R2", 9, NAVY, "start", "bold"))

    # bracket showing overlap
    b.append(f'<path d="M190,272 L190,278 L440,278 L440,272" fill="none" stroke="{TEAL}" '
             f'stroke-width="1.2"/>')
    b.append(t(315, 292, "the two mates overlap perfectly — a 'palindrome'", 8.4, TEAL,
               "middle", "bold"))
    b.append(t(315, 306, "so the adapter can be detected down to a single base, and the pair "
                         "is trimmed to the true insert", 8.2, MUT, "middle"))

    b.append(rect(14, 336, 652, 30, "#fdf3e3", "#e0b878", 4))
    b.append(t(28, 355, "This is why paired-end trimming is more accurate than single-end — and why "
                        "keepBothReads should normally be TRUE.", 8.8, "#8a6420"))
    write("illuminaclip.svg", 680, 378, "\n".join(b), "Trimmomatic ILLUMINACLIP simple vs palindrome mode")


if __name__ == "__main__":
    print("Generating diagrams ->", OUT)
    for f in [diag_paired_end, diag_sv_signatures, diag_bisulfite, diag_10x, diag_cigar,
              diag_umi, diag_coords, diag_repeats, diag_chip, diag_illuminaclip]:
        f()
    print("done")
