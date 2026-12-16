"""Supplementary figure: overview of the WGS copy number pipeline (wgs_cnv_workflow).

Companion to MicrohaplotypeCNV/dev_figures/supplement/Figure_S_pipeline (same layout, palette and
type sizes). Writes a self-contained SVG (no external CSS, no scripts). Export with:
    rsvg-convert -f pdf -o Figure_S_wgs_pipeline.pdf Figure_S_wgs_pipeline.svg
    rsvg-convert -w 2250 -o Figure_S_wgs_pipeline.png Figure_S_wgs_pipeline.svg   # 7.5 in at 300 dpi

Stage content follows main.nf, src/pf_cnv/integrate.py (truth table and confidence rules),
docs/README.md, docs/COVSCAN.md, docs/METHODS.md and conf/params/pf_cnv.config defaults.
Colours are from the 8-colour palette (blue, green, orange, vermilion, yellow).
"""
import sys

BLUE, GREEN, ORANGE, VERM = "#2271B2", "#359B73", "#E69F00", "#D55E00"
INK, GREY = "#111111", "#6B6B6B"
FILL = {"grey": ("#F2F2F2", GREY), "blue": ("#E3EEF7", BLUE), "green": ("#E4F2EC", GREEN),
        "verm": ("#FBE6DA", VERM), "orange": ("#FCF1DC", ORANGE), "dash": ("#FFFFFF", GREY)}

W = 720
BX, BW, BH = 58, 250, 44          # step boxes
CX = BX + BW / 2                  # arrow column
DX = 326                          # description column
PX, PW = 24, 672                  # panel containers
GAP = 18                          # between panels

out = []
def add(s): out.append(s)

def panel(y, h, letter, title):
    add(f'<rect x="{PX}" y="{y}" width="{PW}" height="{h}" rx="6" fill="none" stroke="#BDBDBD" stroke-width="0.75"/>')
    add(f'<text x="{PX + 14}" y="{y + 22}" class="pl">{letter}</text>')
    add(f'<text x="{PX + 32}" y="{y + 22}" class="pt">{title}</text>')

def box(y, colour, title, sub, h=BH):
    fill, stroke = FILL[colour]
    dash = ' stroke-dasharray="4 2.5"' if colour == "dash" else ""
    add(f'<rect x="{BX}" y="{y}" width="{BW}" height="{h}" rx="5" fill="{fill}" stroke="{stroke}" stroke-width="1"{dash}/>')
    m = y + (h - BH) / 2
    add(f'<text x="{CX}" y="{m + 19}" text-anchor="middle" class="bt">{title}</text>')
    add(f'<text x="{CX}" y="{m + 34}" text-anchor="middle" class="bs">{sub}</text>')

def desc(y, lines):
    ys = {1: [26], 2: [19, 33], 3: [12, 26, 40]}[len(lines)]
    for dy, ln in zip(ys, lines):
        for lead in ("Gives:",):
            if ln.startswith(lead):
                ln = f'<tspan font-weight="bold">{lead}</tspan>{ln[len(lead):]}'
        add(f'<text x="{DX}" y="{y + dy}" class="d">{ln}</text>')

def arrow(y1, y2, x=CX):
    add(f'<line x1="{x}" y1="{y1}" x2="{x}" y2="{y2 - 2}" stroke="#444444" stroke-width="1.2" marker-end="url(#a)"/>')

def group(y, colour, label):
    add(f'<text x="{BX}" y="{y}" class="gh" fill="{colour}" style="fill:{colour}">{label}</text>')

# ------------------------------------------------------------- A: inputs + glyph
yA = 20
panel(yA, 164, "A", "Inputs and the three kinds of evidence")
box(yA + 38, "grey", "Aligned reads", "per-sample BAMs; Pf3D7 contigs only")
arrow(yA + 38 + BH, yA + 98)
box(yA + 98, "grey", "Sample context", "library-prep groups; monoclonality (Fws)")

# Glyph: what a tandem duplication looks like to each kind of evidence.
x0, x1, a, b = 386, 688, 486, 616           # track span; duplicated segment [a, b)
t0, t1 = 506, 590                            # divergence tract inside it
yd_lo, yd_hi = yA + 60, yA + 42              # depth: one copy, two copies
yp = yA + 80                                 # read pairs
yv1, yv0 = yA + 96, yA + 120                # VAF 1 and 0
for x in (a, b):
    add(f'<line x1="{x}" y1="{yA + 38}" x2="{x}" y2="{yv0 + 4}" stroke="#9A9A9A" stroke-width="0.75" stroke-dasharray="2 2"/>')
lab_x = x0 - 8
add(f'<text x="{lab_x}" y="{yd_lo - 4}" text-anchor="end" class="l">depth</text>')
add(f'<text x="{lab_x}" y="{yp + 4}" text-anchor="end" class="l">read pairs</text>')
add(f'<text x="{lab_x}" y="{(yv0 + yv1) / 2 + 4}" text-anchor="end" class="l">SNP VAF</text>')
# depth step
add(f'<path d="M{x0} {yd_lo} H{a} V{yd_hi} H{b} V{yd_lo} H{x1}" fill="none" stroke="{BLUE}" stroke-width="1.6"/>')
add(f'<text x="{(a + b) / 2}" y="{yd_hi - 4}" text-anchor="middle" class="l" style="fill:{BLUE}">one extra copy</text>')
# everted pair: reverse read just inside a, forward read just inside b, joined as mates
add(f'<line x1="{x0}" y1="{yp}" x2="{x1}" y2="{yp}" stroke="#D0D0D0" stroke-width="0.75"/>')
for xs, xe in ((a + 26, a + 6), (b - 26, b - 6)):
    add(f'<line x1="{xs}" y1="{yp}" x2="{xe}" y2="{yp}" stroke="{VERM}" stroke-width="2" marker-end="url(#r)"/>')
add(f'<path d="M{a + 16} {yp - 3} Q{(a + b) / 2} {yp - 16} {b - 16} {yp - 3}" fill="none" stroke="{VERM}" stroke-width="0.9" stroke-dasharray="2.5 2"/>')
add(f'<text x="{(a + b) / 2}" y="{yp - 12}" text-anchor="middle" class="l" style="fill:{VERM}">everted mates</text>')
# VAF track: hom sites at 0 or 1 everywhere except the divergence tract (~0.5)
add(f'<line x1="{x0}" y1="{yv0}" x2="{x1}" y2="{yv0}" stroke="#D0D0D0" stroke-width="0.75"/>')
add(f'<line x1="{x0}" y1="{yv1}" x2="{x1}" y2="{yv1}" stroke="#D0D0D0" stroke-width="0.75"/>')
add(f'<line x1="{t0}" y1="{(yv0 + yv1) / 2}" x2="{t1}" y2="{(yv0 + yv1) / 2}" stroke="#D0D0D0" stroke-width="0.75" stroke-dasharray="2 2"/>')
hom = [394, 408, 421, 437, 452, 466, 479, 494, 598, 609, 626, 640, 655, 668, 681]
for i, x in enumerate(hom):
    y = yv1 if i % 3 == 1 else yv0
    add(f'<circle cx="{x}" cy="{y}" r="2.1" fill="{GREY}"/>')
het = [(511, .46), (520, .55), (531, .49), (541, .60), (552, .42), (562, .52), (573, .45), (584, .57)]
for x, v in het:
    add(f'<circle cx="{x}" cy="{yv0 - v * (yv0 - yv1)}" r="2.3" fill="{GREEN}"/>')
add(f'<text x="{x1 + 2}" y="{yv1 + 3}" class="s">1</text>')
add(f'<text x="{x1 + 2}" y="{yv0 + 3}" class="s">0</text>')
cy = yv0 + 20
add(f'<text x="{x0 - 50}" y="{cy}" class="l"><tspan style="fill:{BLUE}" font-weight="bold">Depth</tspan> gives the extent, '
    f'<tspan style="fill:{VERM}" font-weight="bold">read pairs</tspan> the edges,</text>')
add(f'<text x="{x0 - 50}" y="{cy + 13}" class="l">and <tspan style="fill:{GREEN}" font-weight="bold">heterozygous SNPs</tspan> '
    'the tract where the copies differ.</text>')
yA_end = yA + 164
arrow(yA_end, yA_end + GAP)

# ------------------------------------------------------------ B: evidence lines
yB = yA_end + GAP
rows_b = [
 ("Read depth", BLUE, [
  ("blue", "GATK gCNV", "HMM over 500 bp bins, per prep group",
   ["Model-based: denoised copy ratio and HMM segments,",
    "each with a quality score.",
    "Gives: copy number and the extent of the event."]),
  ("blue", "covscan", "model-free 500 bp window scan",
   ["z against a null built from the group's quiet samples;",
    "a catalogued-footprint line and a sliding-window line.",
    "Reports its own QC tier and null quality."]),
  ("blue", "naivecov", "coverage ratio across ±250 kb",
   ["Windows normalised to chromosome, then cohort median;",
    "sustained blocks ≥ 10 kb at ≥ 1.5× or ≤ 0.5×.",
    "Gives: whether a block covers the gene body."]),
 ]),
 ("Read pairs and junctions", VERM, [
  ("verm", "faceaway", "everted pairs at curated breakpoints",
   ["Fraction of everted or same-direction read pairs; counts",
    "at ≥ 0.025 with ≥ 40 reads, the Pf8 thresholds.",
    "Gives: the junction, i.e. the edges of the duplication."]),
  ("verm", "delbreak", "hrp2 / hrp3 deletion patterns",
   ["Coverage pattern on unique sequence plus TARE1 telomere",
    "healing or a discordant-mate junction; also places the",
    "chr5→chr13 transposition that carries an extra MDR1."]),
  ("verm", "microdup", "sub-kilobase tandem duplications",
   ["Depth steps at both flanks plus clipped reads joining the",
    "two edges; built for the 437 bp GCH1 promoter duplication,",
    "smaller than one 500 bp coverage window."]),
 ]),
 ("Allele balance", GREEN, [
  ("green", "hetblock", "blocks of heterozygous SNPs",
   ["In a haploid genome a run of sites at VAF 0.2–0.8 means",
    "two divergent copies. Monoclonal samples only (Fws ≥ 0.95).",
    "Gives: the divergence tract."]),
 ]),
]
y = yB + 34
for gi, (label, colour, items) in enumerate(rows_b):
    if gi: y += 8
    for ci, (c, t, s, d) in enumerate(items):
        box(y, c, t, s); desc(y, d)
        y += BH + 8
yB_end = y + 8
panel(yB, yB_end - yB, "B", "Evidence lines (independent, run in parallel)")
for lx, (label, colour, items) in zip((372, 452, 590), rows_b):
    add(f'<rect x="{lx}" y="{yB + 14}" width="9" height="9" fill="{FILL[items[0][0]][0]}" stroke="{colour}" stroke-width="1"/>')
    add(f'<text x="{lx + 13}" y="{yB + 22}" class="s">{label.lower()}</text>')
arrow(yB_end, yB_end + GAP)

# -------------------------------------------------------------- C: integration
yC = yB_end + GAP
y = yC + 36
rows_c = [
 ("Per-line gates", "each line judged on its own terms",
  ["gCNV by segment quality, covscan by its QC tier and null;",
   "het only in monoclonal samples, and only where its block",
   "overlaps the depth call, so het never calls on its own."]),
]
prev = None
for t, s, d in rows_c:
    if prev is not None: arrow(prev + BH, y)
    box(y, "orange", t, s); desc(y, d); prev = y; y += BH + 14

# truth table row
TH = 6 + 16 + 6 * 13 + 13           # header, six rows, footnote
arrow(prev + BH, y)
box(y, "orange", "Evidence truth table", "depth × het × read pairs", h=TH)
tx = {"depth": 340, "het": 370, "pairs": 400, "class": 424, "call": 540, "conf": 628}
ty = y + 10
for k, lab in (("depth", "depth"), ("het", "het"), ("pairs", "pairs")):
    add(f'<text x="{tx[k]}" y="{ty}" text-anchor="middle" class="th">{lab}</text>')
add(f'<text x="{tx["class"]}" y="{ty}" class="th">concordance class</text>')
add(f'<text x="{tx["call"]}" y="{ty}" class="th">call</text>')
add(f'<text x="{tx["conf"]}" y="{ty}" class="th">confidence</text>')
add(f'<line x1="{DX + 2}" y1="{ty + 4}" x2="{688}" y2="{ty + 4}" stroke="#BDBDBD" stroke-width="0.75"/>')
table = [
 ((1, 1, 1), "divergent copies", "amplification", "high"),
 ((1, 0, 1), "identical copies", "amplification", "high"),
 ((1, 1, 0), "junction in a repeat", "amplification", "moderate"),
 ((1, 0, 0), "depth only", "tentative", "low"),
 ((0, 0, 1), "read pairs only", "tentative", "low"),
 ((0, 0, 0), "no evidence", "no call", "high"),
]
for r, (marks, cls, call, conf) in enumerate(table):
    ry = ty + 16 + r * 13
    for k, m, col in zip(("depth", "het", "pairs"), marks, (BLUE, GREEN, VERM)):
        if m: add(f'<circle cx="{tx[k]}" cy="{ry - 3.5}" r="3.4" fill="{col}"/>')
        else: add(f'<line x1="{tx[k] - 3}" y1="{ry - 3.5}" x2="{tx[k] + 3}" y2="{ry - 3.5}" stroke="#9A9A9A" stroke-width="1"/>')
    add(f'<text x="{tx["class"]}" y="{ry}" class="l">{cls}</text>')
    add(f'<text x="{tx["call"]}" y="{ry}" class="l">{call}</text>')
    add(f'<text x="{tx["conf"]}" y="{ry}" class="l">{conf}</text>')
foot = ty + 16 + len(table) * 13 + 2
add(f'<text x="{DX + 2}" y="{foot}" class="s">Deletions rest on depth plus a delbreak pattern; microdup and the</text>')
add(f'<text x="{DX + 2}" y="{foot + 11}" class="s">chr5→chr13 transposition have their own rules.</text>')
y_tt_end = y + TH; y = y_tt_end + 14

rows_c2 = [
 ("Confidence adjustments", "sample coverage QC and covscan",
  ["Lowered one level on hyperamplified (sWGA) samples, on",
   "hypoamplified samples unless pairs or het corroborate,",
   "and where an admissible covscan sees no duplication."]),
]
prev_end = y_tt_end
for t, s, d in rows_c2:
    arrow(prev_end, y)
    box(y, "orange", t, s); desc(y, d); prev_end = y + BH; y += BH + 14
arrow(prev_end, y)
box(y, "orange", "Call", "one row per sample and locus")
sy, sh = y + 4, 22
segs = [(326, 96, "#F8DCC8", VERM, "amplification"),
        (422, 116, "#FBF6C2", "#A89C00", "tentative amplification"),
        (538, 74, "#DCE9F5", BLUE, "deletion"),
        (612, 76, "#EFEFEF", GREY, "no call")]
for x, w, fill, stroke, lab in segs:
    add(f'<rect x="{x}" y="{sy}" width="{w}" height="{sh}" fill="{fill}" stroke="{stroke}" stroke-width="1"/>')
    add(f'<text x="{x + w / 2}" y="{sy + 15}" text-anchor="middle" class="l">{lab}</text>')
add(f'<text x="{DX}" y="{sy + sh + 14}" class="s">plus copy estimate, confidence, concordance class, and every line that fired</text>')
yC_end = y + BH + 18
panel(yC, yC_end - yC, "C", "Integration (one call per sample and locus)")
arrow(yC_end, yC_end + GAP)

# ------------------------------------------- D: reported alongside, not called
yD = yC_end + GAP
y = yD + 36
rows_d = [
 ("Discovery", "novel blocks and junctions",
  ["covscan's genome-wide scan, and everted-pair clusters",
   "inside coverage blocks: leads for follow-up, never a call."]),
 ("Delly (optional, off by default)", "translocations and copy-neutral events",
  ["Trusted events need split and paired reads; libraries",
   "flooded with inversions (phi29 chimeras) are flagged."]),
]
for t, s, d in rows_d:
    box(y, "dash", t, s); desc(y, d); y += BH + 8
yD_end = y + 8
panel(yD, yD_end - yD, "D", "Reported alongside the calls, not used to make them")

H = yD_end + 20
style = ("text{font-family:Helvetica,Arial,sans-serif;fill:" + INK + "}"
         ".pl{font-size:14px;font-weight:bold}.pt{font-size:13px;font-weight:bold}"
         ".bt{font-size:12px;font-weight:bold}.bs{font-size:10.5px;fill:#333333}"
         ".d{font-size:11px}.l{font-size:10px}.s{font-size:9.5px;fill:#555555}"
         ".th{font-size:9.5px;font-weight:bold;fill:#333333}.gh{font-size:10.5px;font-weight:bold}")
svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" role="img">'
       '<title>Overview of the WGS copy number pipeline</title>'
       f'<style>{style}</style>'
       '<defs><marker id="a" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto">'
       '<path d="M0 0L10 5L0 10z" fill="#444444"/></marker>'
       '<marker id="r" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="4" markerHeight="4" orient="auto">'
       f'<path d="M0 0L10 5L0 10z" fill="{VERM}"/></marker></defs>'
       f'<rect x="0" y="0" width="{W}" height="{H}" fill="#FFFFFF"/>' + "".join(out) + "</svg>")
open(sys.argv[1] if len(sys.argv) > 1 else "Figure_S_wgs_pipeline.svg", "w").write(svg)
print(f"wrote {W}x{H}")
