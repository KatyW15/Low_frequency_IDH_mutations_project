#!/usr/bin/env python3
"""Compare every IDH hotspot call set in this project against the collaborator's VCFs.

Sources (set1 + set2, 27 samples; the collaborator has no set3/VA data):
  Collaborator   IDH_only        collaborator_vcf_files/IDH_only/Set*_IDH_lofreq/*.IDH.vcf   (paper LoFreq source)
  Collaborator   Oncozoom        collaborator_vcf_files/Oncozoom_panel/Set*/*.vcf  (raw)
  Collaborator   Oncozoom .flt   collaborator_vcf_files/Oncozoom_panel/Set*/*.flt.vcf
  Mine   exact positions vcf_files/IDH_exact_positions
  Mine   20bp windows    vcf_files/IDH_20bp_windows
  Mine   IDH amplicons   vcf_files/IDH_only
  Mine   Oncozoom        vcf_files/Oncozoom_panel
  Mine   final LoFreq    final_IDH_lofreq_results.tsv
  Mine   final bcftools  final_IDH_bcftools_results.tsv  ("called" = VAF >= 0.1%)
  Paper  Table S1        NGS and Lofreq columns (R132C, R132H, R172K only)

The collaborator's IDH_only run is the reference for every concordance number.

Writes (project root):
  IDH_collaborator_comparison_long.tsv     one row per sample x allele x source
  IDH_collaborator_comparison_summary.tsv  per-source concordance vs Collaborator IDH_only
  IDH_collaborator_comparison_report.html

Run from the project root: python3 scripts/troubleshooting/compare_vs_collaborator.py
"""

import csv
import glob
import html
import math
import os
import re
import statistics
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "generating_figures"))
from make_updated_sup_table1 import PUBLISHED, RESULTS_NAME  # noqa: E402

COLLABORATOR = "collaborator_vcf_files"
BCF_MIN_VAF = 0.001

# label, chrom, 1-based pos, ref, alt (+ strand)
ALLELES = [
    ("IDH1 R132C", "chr2", 208248389, "G", "A"),
    ("IDH1 R132H", "chr2", 208248388, "C", "T"),
    ("IDH2 R172K", "chr15", 90088606, "C", "T"),
    ("IDH1 R132L", "chr2", 208248388, "C", "A"),
    ("IDH1 R132G", "chr2", 208248389, "G", "C"),
    ("IDH1 R132S", "chr2", 208248389, "G", "T"),
    ("IDH2 R140Q", "chr15", 90088702, "C", "T"),
    ("IDH2 R172M", "chr15", 90088606, "C", "A"),
    ("IDH2 R172T", "chr15", 90088606, "C", "G"),
    ("IDH2 R172G", "chr15", 90088607, "T", "C"),
    ("IDH2 R172S (c.516G>C)", "chr15", 90088605, "C", "G"),
    ("IDH2 R172S (c.516G>T)", "chr15", 90088605, "C", "A"),
    ("IDH2 R172= (c.516G>A, syn)", "chr15", 90088605, "C", "T"),
]
ALLELE_KEY = {(c, p, r, a): lab for lab, c, p, r, a in ALLELES}
MAIN3 = ["IDH1 R132C", "IDH1 R132H", "IDH2 R172K"]

# positions each LoFreq run was restricted to (None = every hotspot base)
COLLABORATOR_POS = {("chr2", 208248388), ("chr2", 208248389), ("chr15", 90088605),
            ("chr15", 90088606), ("chr15", 90088702)}  # IDH_positions.txt
FINAL_POS = COLLABORATOR_POS | {("chr15", 90088607)}           # IDH_hotspots_hg38.bed
WINDOW_POS = {("chr2", p) for p in range(208248378, 208248400)} | \
             {("chr15", p) for p in range(90088596, 90088617)}  # IDH_mut_20bp_windows.bed


def sample_key():
    key = {}
    with open("sample_key.txt") as fh:
        next(fh)
        for line in fh:
            sample, file_id = line.split()
            key[file_id] = sample
    return key


KEY = sample_key()
SAMPLES = list(KEY.values())


def sample_of(path):
    m = re.search(r"19118XD-\d\d-\d\d", os.path.basename(path))
    return KEY.get(m.group(0)) if m else None


def parse_dp4(s):
    return [int(x) for x in s.split(",")] if s and s != "NA" else None


def load_vcfs(pattern, exclude=None):
    """{(sample, allele): {vaf, dp, dp4, qual}} for PASS records at the hotspot alleles."""
    calls = {}
    files = [f for f in glob.glob(pattern) if not (exclude and exclude in f)]
    for path in files:
        sample = sample_of(path)
        with open(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                label = ALLELE_KEY.get((f[0], int(f[1]), f[3], f[4]))
                if label is None or f[6] not in ("PASS", "."):
                    continue
                info = dict(kv.partition("=")[::2] for kv in f[7].split(";"))
                calls[(sample, label)] = {"vaf": float(info["AF"]), "dp": int(info["DP"]),
                                          "dp4": parse_dp4(info.get("DP4")), "qual": float(f[5])}
    return calls, len(files)


def tsv_col(label):
    name = label.split(" (")[0].replace(" ", "_")
    m = re.search(r"\((c\.\d+\w>\w)", label)
    return f"{name}_{m.group(1)}" if "R172S" in label else name


def load_final_lofreq():
    calls = {}
    with open("final_IDH_lofreq_results.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["set"] not in ("set1", "set2"):
                continue
            for label, *_ in ALLELES:
                col = tsv_col(label)
                if col + "_VAF" in r and r[col + "_VAF"] not in ("0", "NA"):
                    dp4 = parse_dp4(r[col + "_DP4"])
                    calls[(r["sample_id"], label)] = {"vaf": float(r[col + "_VAF"]),
                                                      "dp": sum(dp4), "dp4": dp4, "qual": None}
            for call in filter(None, r["other_calls"].split(";")):
                m = re.match(r"(chr\w+):(\d+)(\w)>(\w)\(AF=([\d.e-]+),QUAL=([\d.]+)", call)
                if m:
                    label = ALLELE_KEY.get((m.group(1), int(m.group(2)), m.group(3), m.group(4)))
                    if label:
                        calls[(r["sample_id"], label)] = {"vaf": float(m.group(5)), "dp": None,
                                                          "dp4": None, "qual": float(m.group(6))}
    return calls


def load_final_bcftools():
    """All alleles with a bcftools value; 'called' flag at VAF >= BCF_MIN_VAF."""
    values = {}
    with open("final_IDH_bcftools_results.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["set"] not in ("set1", "set2"):
                continue
            for label, *_ in ALLELES:
                col = tsv_col(label)
                if col + "_VAF" in r and r[col + "_VAF"] != "NA":
                    dp4 = parse_dp4(r[col + "_DP4"])
                    values[(r["sample_id"], label)] = {"vaf": float(r[col + "_VAF"]), "dp": sum(dp4),
                                                       "dp4": dp4, "qual": None}
    return values


def load_published(col_idx):
    """Table S1 NGS (col_idx 0) or Lofreq (2) for R132C/R132H/R172K."""
    calls = {}
    for row in PUBLISHED:
        diag = row[1]
        sample = RESULTS_NAME.get(diag, diag)
        if sample not in SAMPLES:
            continue
        for label, block in zip(MAIN3, row[4:7]):
            cell = block[col_idx]
            if cell.startswith("Yes"):
                m = re.search(r"\(([\d.]+)\)", cell)
                calls[(sample, label)] = {"vaf": float(m.group(1)) / 100 if m else None,
                                          "dp": None, "dp4": None, "qual": None}
    return calls


# ---------------------------------------------------------------- sources
SOURCES = []  # dicts: id, owner, name, desc, calls, values, assessed(sample, allele) -> bool


def add_source(sid, owner, name, desc, calls, positions=None, alleles=None, values=None):
    def assessed(sample, label, positions=positions, alleles=alleles):
        _, c, p, _, _ = next(a for a in ALLELES if a[0] == label)
        if alleles is not None:
            return label in alleles
        return positions is None or (c, p) in positions
    SOURCES.append(dict(id=sid, owner=owner, name=name, desc=desc, calls=calls,
                        values=values or calls, assessed=assessed))


def build_sources():
    g_idh, n1 = load_vcfs(f"{COLLABORATOR}/IDH_only/Set*_IDH_lofreq/*.IDH.vcf")
    g_oz, n2 = load_vcfs(f"{COLLABORATOR}/Oncozoom_panel/Set*/*.vcf", exclude=".flt.")
    g_ozf, n3 = load_vcfs(f"{COLLABORATOR}/Oncozoom_panel/Set*/*.flt.vcf")
    m_exact, _ = load_vcfs("vcf_files/IDH_exact_positions/*.vcf")
    m_win, _ = load_vcfs("vcf_files/IDH_20bp_windows/*.vcf")
    m_amp, _ = load_vcfs("vcf_files/IDH_only/*.vcf")
    m_oz, _ = load_vcfs("vcf_files/Oncozoom_panel/*.vcf")
    bcf = load_final_bcftools()
    bcf_calls = {k: v for k, v in bcf.items() if v["vaf"] >= BCF_MIN_VAF}

    add_source("collaborator_idh", "Collaborator", "IDH_only", f"LoFreq, -l IDH_positions.txt (5 bases), merged reads; Q22–23 cutoff; {n1} files", g_idh, COLLABORATOR_POS)
    add_source("collaborator_oz", "Collaborator", "Oncozoom", f"LoFreq, whole panel BED, raw output; Q64–65 cutoff; {n2} files", g_oz)
    add_source("collaborator_ozf", "Collaborator", "Oncozoom .flt", f"The collaborator's Oncozoom calls with AF ≥ 0.1% filter; {n3} files", g_ozf)
    add_source("paper_lofreq", "Paper", "Table S1 Lofreq", "Published Lofreq column (R132C, R132H, R172K)", load_published(2), alleles=set(MAIN3))
    add_source("paper_ngs", "Paper", "Table S1 NGS", "Published NGS column (R132C, R132H, R172K)", load_published(0), alleles=set(MAIN3))
    add_source("my_exact", "Mine", "Exact positions", "LoFreq, -l IDH_positions.txt, merged reads; Q22–23", m_exact, COLLABORATOR_POS)
    add_source("my_win", "Mine", "20bp windows", "LoFreq, IDH_mut_20bp_windows.bed, merged reads; Q33–34", m_win, WINDOW_POS)
    add_source("my_amp", "Mine", "IDH amplicons", "LoFreq, IDH_only_mut_from_oncozoom.bed, merged + unmerged reads; Q45", m_amp)
    add_source("my_oz", "Mine", "Oncozoom", "LoFreq, whole panel BED; Q65", m_oz)
    add_source("final_lofreq", "Mine", "Final LoFreq", "Final run: LoFreq, IDH_hotspots_hg38.bed (6 bases), merged reads, re-aligned from FASTQ", load_final_lofreq(), FINAL_POS)
    add_source("final_bcf", "Mine", "Final bcftools", "Final run: bcftools mpileup alt fraction, 'call' = VAF ≥ 0.1%", bcf_calls,
               alleles={a[0] for a in ALLELES if not a[0].endswith("syn)")}, values=bcf)


# ---------------------------------------------------------------- comparison
def compare(src, ref):
    both = only_ref = only_src = neither = 0
    diffs, pairs, depth_ratios, dp4_same, dp4_n = [], [], [], 0, 0
    discordant = []
    for s in SAMPLES:
        for lab, *_ in ALLELES:
            if not (src["assessed"](s, lab) and ref["assessed"](s, lab)):
                continue
            a, b = ref["calls"].get((s, lab)), src["calls"].get((s, lab))
            if a and b:
                both += 1
                if a["vaf"] is not None and b["vaf"] is not None:
                    diffs.append(abs(a["vaf"] - b["vaf"]) * 100)
                    pairs.append((a["vaf"], b["vaf"]))
                if a["dp4"] and b["dp4"]:
                    dp4_n += 1
                    dp4_same += a["dp4"] == b["dp4"]
                    depth_ratios.append(sum(b["dp4"]) / sum(a["dp4"]))
            elif a:
                only_ref += 1
                discordant.append((s, lab, "Collaborator only"))
            elif b:
                only_src += 1
                discordant.append((s, lab, "this source only"))
            else:
                neither += 1
    union = both + only_ref + only_src
    return dict(both=both, only_ref=only_ref, only_src=only_src, neither=neither,
                pct=100 * both / union if union else float("nan"),
                med_diff=statistics.median(diffs) if diffs else None,
                max_diff=max(diffs) if diffs else None,
                r=pearson(pairs), depth=statistics.median(depth_ratios) if depth_ratios else None,
                dp4=f"{dp4_same}/{dp4_n}" if dp4_n else "–", discordant=discordant, pairs=pairs)


def pearson(pairs):
    if len(pairs) < 3:
        return None
    xs, ys = zip(*pairs)
    mx, my = statistics.mean(xs), statistics.mean(ys)
    sxy = sum((x - mx) * (y - my) for x, y in pairs)
    sx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    sy = math.sqrt(sum((y - my) ** 2 for y in ys))
    return sxy / (sx * sy) if sx and sy else None


def fmt(x, nd=2, suffix=""):
    return "–" if x is None else f"{x:.{nd}f}{suffix}"


# ---------------------------------------------------------------- outputs
def write_long():
    with open("IDH_collaborator_comparison_long.tsv", "w") as out:
        out.write("sample\tallele\tsource_owner\tsource\tassessed\tcalled\tVAF_pct\tDP\tDP4\tQUAL\n")
        for s in SAMPLES:
            for lab, *_ in ALLELES:
                for src in SOURCES:
                    ok = src["assessed"](s, lab)
                    v = src["values"].get((s, lab))
                    called = (s, lab) in src["calls"]
                    out.write("\t".join([
                        s, lab, src["owner"], src["name"], "yes" if ok else "no", "yes" if called else "no",
                        fmt(v["vaf"] * 100, 4) if v and v["vaf"] is not None else "NA",
                        str(v["dp"]) if v and v["dp"] is not None else "NA",
                        ",".join(map(str, v["dp4"])) if v and v["dp4"] else "NA",
                        fmt(v["qual"], 0) if v and v["qual"] is not None else "NA"]) + "\n")


def write_summary(results):
    cols = ["owner", "source", "description", "both_called", "collaborator_only", "source_only", "neither",
            "call_agreement_pct", "median_abs_VAF_diff_pctpt", "max_abs_VAF_diff_pctpt", "VAF_pearson_r",
            "median_depth_ratio_vs_collaborator", "identical_DP4"]
    with open("IDH_collaborator_comparison_summary.tsv", "w") as out:
        out.write("\t".join(cols) + "\n")
        for src, res in results:
            out.write("\t".join(map(str, [src["owner"], src["name"], src["desc"], res["both"], res["only_ref"],
                                          res["only_src"], res["neither"], fmt(res["pct"], 1),
                                          fmt(res["med_diff"], 3), fmt(res["max_diff"], 3), fmt(res["r"], 4),
                                          fmt(res["depth"], 3), res["dp4"]])) + "\n")


def scatter_svg(pairs, title, ylab, w=360, h=330):
    """Log-log Collaborator VAF (x) vs source VAF (y), in %."""
    lo, hi = math.log10(0.05), math.log10(40)
    L, R, T, B = 52, 14, 30, 44
    sx = lambda v: L + (math.log10(v) - lo) / (hi - lo) * (w - L - R)
    sy = lambda v: h - B - (math.log10(v) - lo) / (hi - lo) * (h - T - B)
    out = [f'<svg viewBox="0 0 {w} {h}" role="img" aria-label="{html.escape(title)}">',
           f'<text x="{L}" y="18" class="lab">{html.escape(title)}</text>']
    for t, lab in [(0.1, "0.1%"), (0.3, "0.3%"), (1, "1%"), (3, "3%"), (10, "10%"), (30, "30%")]:
        out.append(f'<line x1="{sx(t):.1f}" x2="{sx(t):.1f}" y1="{T}" y2="{h-B}" class="grid"/>'
                   f'<text x="{sx(t):.1f}" y="{h-B+16}" class="ax" text-anchor="middle">{lab}</text>'
                   f'<line x1="{L}" x2="{w-R}" y1="{sy(t):.1f}" y2="{sy(t):.1f}" class="grid"/>'
                   f'<text x="{L-6}" y="{sy(t)+4:.1f}" class="ax" text-anchor="end">{lab}</text>')
    out.append(f'<line x1="{sx(0.05):.1f}" y1="{sy(0.05):.1f}" x2="{sx(40):.1f}" y2="{sy(40):.1f}" class="bgl"/>')
    for s, lab, gx, gy in pairs:
        out.append(f'<circle cx="{sx(gx):.1f}" cy="{sy(gy):.1f}" r="4" class="pt cA">'
                   f'<title>{s} {lab}: Collaborator {gx:.2f}% vs {gy:.2f}%</title></circle>')
    out.append(f'<text x="{(L + w - R) / 2}" y="{h-8}" class="ax" text-anchor="middle">Collaborator IDH_only VAF</text>'
               f'<text x="14" y="{(T + h - B) / 2}" class="ax" text-anchor="middle" '
               f'transform="rotate(-90 14 {(T + h - B) / 2})">{html.escape(ylab)}</text></svg>')
    return "".join(out)


def scatter_pairs(src, ref, use_values=False):
    pts = []
    for s in SAMPLES:
        for lab, *_ in ALLELES:
            a = ref["calls"].get((s, lab))
            b = (src["values"] if use_values else src["calls"]).get((s, lab))
            if a and b and a["vaf"] and b["vaf"]:
                pts.append((s, lab, a["vaf"] * 100, max(b["vaf"] * 100, 0.05)))
    return pts


def call_grid():
    """Every sample x allele that at least one LoFreq/published source called."""
    callers = [s for s in SOURCES if s["id"] != "final_bcf"]
    rows = []
    for s in SAMPLES:
        for lab, *_ in ALLELES:
            if any((s, lab) in src["calls"] for src in callers):
                rows.append((s, lab))
    ref = SOURCES[0]
    head = "".join(f"<th>{src['owner']}<br>{html.escape(src['name'])}</th>" for src in SOURCES)
    body = []
    for s, lab in rows:
        collaborator_called = (s, lab) in ref["calls"]
        cells = []
        for src in SOURCES:
            if not src["assessed"](s, lab):
                cells.append('<td class="na">n.t.</td>')
                continue
            called = (s, lab) in src["calls"]
            v = src["values"].get((s, lab))
            txt = (fmt(v["vaf"] * 100, 2) if v and v["vaf"] is not None else "Yes") if called else \
                  (f'<span class="faint">{fmt(v["vaf"] * 100, 2)}</span>' if v and v["vaf"] is not None else "–")
            cls = "y" if called else ""
            if called != collaborator_called and ref["assessed"](s, lab):
                cls += " d"
            cells.append(f'<td class="n {cls}">{txt}</td>')
        body.append(f"<tr><td>{s}</td><td>{html.escape(lab)}</td>{''.join(cells)}</tr>")
    return (f'<div class="tw"><table class="grid-t"><thead><tr><th>Sample</th><th>Allele</th>{head}</tr></thead>'
            f'<tbody>{"".join(body)}</tbody></table></div>'), len(rows)


CSS = """
:root{--bg:#fbfaf7;--fg:#1d1d1b;--mut:#66635c;--line:#dcd8cf;--card:#fff;--A:#1f7a4d;--B:#b26b00;--C:#b23a3a;--pt:#9a968c;--Abg:#e3f2ea;--Bbg:#fbefd9;--Cbg:#f8e2e2}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){--bg:#171715;--fg:#ecebe6;--mut:#a29f96;--line:#3a3934;--card:#1f1f1c;--A:#5cc28f;--B:#e0a040;--C:#e07070;--pt:#77746c;--Abg:#1b3328;--Bbg:#3a2c12;--Cbg:#3d1f1f}}
:root[data-theme="dark"]{--bg:#171715;--fg:#ecebe6;--mut:#a29f96;--line:#3a3934;--card:#1f1f1c;--A:#5cc28f;--B:#e0a040;--C:#e07070;--pt:#77746c;--Abg:#1b3328;--Bbg:#3a2c12;--Cbg:#3d1f1f}
body{background:var(--bg);color:var(--fg);font:15px/1.55 -apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,Arial,sans-serif;margin:0}
main{max-width:1100px;margin:0 auto;padding:32px 16px 64px}
h1{font-size:26px;margin:0 0 4px} h2{font-size:19px;margin:36px 0 10px;padding-top:8px;border-top:1px solid var(--line)}
.sub{color:var(--mut);margin:0 0 24px} p,li{max-width:80ch}
.key{background:var(--card);border:1px solid var(--line);border-radius:8px;padding:14px 18px} .key li{margin:6px 0}
.tw{overflow-x:auto;border:1px solid var(--line);border-radius:8px;background:var(--card)}
table{border-collapse:collapse;width:100%;font-size:13px} th,td{padding:6px 9px;border-bottom:1px solid var(--line);text-align:left;white-space:nowrap}
th{font-weight:600;color:var(--mut);font-size:12px;vertical-align:bottom} td.n{text-align:right;font-variant-numeric:tabular-nums} tr:last-child td{border-bottom:0}
td.y{background:var(--Abg);color:var(--A);font-weight:600} td.d{box-shadow:inset 0 0 0 2px var(--C)} td.na{color:var(--pt);text-align:right}
.faint{color:var(--pt);font-weight:400}
.grid-t th,.grid-t td{padding:5px 7px}
.pair{display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:12px}
svg{width:100%;height:auto;display:block} .grid{stroke:var(--line)} .ax,.lab{fill:var(--mut);font-size:12px} .lab{fill:var(--fg);font-weight:600}
.bgl{stroke:var(--fg);stroke-width:1.2;stroke-dasharray:3 3;opacity:.5} .pt{opacity:.8} .cA{fill:var(--A)}
.legend{display:flex;gap:16px;flex-wrap:wrap;font-size:13px;color:var(--mut);margin:8px 0}
.sw{display:inline-block;width:14px;height:12px;border-radius:2px;margin-right:5px;vertical-align:-1px}
code{font-size:13px} .note{color:var(--mut);font-size:13px}
"""

# Written after reviewing the numbers this script produces (2026-10-09); the {placeholders}
# are filled from the current results, but re-check the wording if the inputs change.
KEY_FINDINGS = """
<li><b>The final run reproduces the collaborator's IDH calls exactly,</b> even though it was re-trimmed and re-aligned from the FASTQs.
It matches all {final_both} of their calls, with {final_only_src} extra and {final_only_ref} missed, and identical VAF and DP4 everywhere.
Its only additions are at IDH2 R172G (c.514A&gt;G), which the collaborator's position list didn't target: {r172g_n} samples, all at 0.1–0.2%.</li>
<li><b>Your earlier exact-position run is also identical</b> ({exact_both}/{exact_both} calls, same DP4).</li>
<li><b>bcftools sees exactly the same reads.</b> Its strand counts equal LoFreq's DP4 at all {bcf_dp4} of the collaborator's calls that have DP4, so VAFs match to the read.
With "Yes" at ≥ 0.1%, it adds {bcf_only} sample × allele hits the collaborator didn't call. These are background-level R132C/R132H/R172K/R172G signal.</li>
<li><b>The paper's Lofreq column has 3 omissions relative to the collaborator's VCFs:</b> {paper_note}
All three are PASS in their VCFs (QUAL 28, 40 and 28), and the paper's NGS column shows each at the same VAF. The other {paper_both} published Lofreq calls match the collaborator to within rounding (max {paper_maxdiff} pct-pt).</li>
<li><b>Differences between runs come from QUAL cutoffs and read handling, not from the data.</b> LoFreq's Bonferroni cutoff grows with region size: exact positions Q22–23, 20bp windows Q34 ({win_miss} missed), amplicon BED Q45 ({amp_miss} missed), whole panel Q64–65 (Collaborator {goz_miss} missed, yours {moz_miss} missed).
The collaborator's panel run has identical DP4 to their IDH run. Your amplicon and panel runs added unmerged reads, so their DP4 differs, but VAFs still agree within {amp_maxdiff} pct-pt.
The collaborator's <code>.flt</code> panel files keep only the two SCH R132C calls (14.9% and 25.3%).</li>
"""


def by_id_calls(sid):
    return next(s for s in SOURCES if s["id"] == sid)["calls"]


def main():
    build_sources()
    ref = SOURCES[0]
    results = [(src, compare(src, ref)) for src in SOURCES[1:]]
    write_long()
    write_summary(results)

    res = {src["id"]: r for src, r in results}
    fl, bc, pl = res["final_lofreq"], res["final_bcf"], res["paper_lofreq"]
    r172g_n = sum(1 for (smp, lab) in by_id_calls("final_lofreq") if lab == "IDH2 R172G")
    paper_note = "; ".join(
        f"{s} {l} ({ref['calls'][(s, l)]['vaf'] * 100:.2f}%)" for s, l, k in pl["discordant"] if k == "Collaborator only"
    ) + " are called by the collaborator but listed as \"No\"."
    findings = KEY_FINDINGS.format(
        final_both=fl["both"], final_only_src=fl["only_src"], final_only_ref=fl["only_ref"], r172g_n=r172g_n,
        exact_both=res["my_exact"]["both"], bcf_dp4=bc["dp4"].split("/")[0], bcf_only=bc["only_src"],
        paper_note=html.escape(paper_note), paper_both=pl["both"], paper_maxdiff=fmt(pl["max_diff"], 3),
        win_miss=res["my_win"]["only_ref"], amp_miss=res["my_amp"]["only_ref"],
        goz_miss=res["collaborator_oz"]["only_ref"], moz_miss=res["my_oz"]["only_ref"],
        amp_maxdiff=fmt(res["my_amp"]["max_diff"], 3))

    src_rows = "".join(f"<tr><td>{s['owner']}</td><td>{html.escape(s['name'])}</td><td>{html.escape(s['desc'])}</td>"
                       f"<td class=n>{len(s['calls'])}</td></tr>" for s in SOURCES)
    conc_rows = "".join(
        f"<tr><td>{s['owner']}</td><td>{html.escape(s['name'])}</td><td class=n>{r['both']}</td><td class=n>{r['only_ref']}</td>"
        f"<td class=n>{r['only_src']}</td><td class=n>{fmt(r['pct'], 1, '%')}</td><td class=n>{fmt(r['med_diff'], 3)}</td>"
        f"<td class=n>{fmt(r['max_diff'], 3)}</td><td class=n>{fmt(r['r'], 3)}</td><td class=n>{fmt(r['depth'], 2)}</td>"
        f"<td class=n>{r['dp4']}</td></tr>" for s, r in results)
    by_id = {s["id"]: s for s in SOURCES}
    plots = "".join(f"<div class='tw' style='padding:8px'>{scatter_svg(scatter_pairs(by_id[i], ref, use_values=uv), t, y)}</div>"
                    for i, t, y, uv in [("final_lofreq", "Final LoFreq vs Collaborator", "Final LoFreq VAF", False),
                                        ("final_bcf", "Final bcftools vs Collaborator", "Final bcftools VAF", True),
                                        ("my_amp", "IDH amplicons (merged + unmerged) vs Collaborator", "IDH amplicon VAF", False)])
    grid, n_grid = call_grid()

    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>IDH Calls vs Collaborator</title><style>{CSS}</style></head><body><main>
<h1>IDH hotspot calls: all runs vs the collaborator's</h1>
<p class="sub">Set1 + set2 (27 samples) × {len(ALLELES)} IDH hotspot alleles · reference = the collaborator's IDH_only LoFreq VCFs (source of the paper's Lofreq column) · generated by <code>scripts/compare_vs_collaborator.py</code></p>
<div class="key"><b>Key findings</b><ul>{findings}</ul></div>

<h2>Call sets compared</h2>
<p>The collaborator has no data for the visceral (VA) samples, so they're left out here. "Called" means a PASS LoFreq record at that exact allele. For the published table it means "Yes", and for bcftools it means VAF ≥ 0.1%.</p>
<div class="tw"><table><thead><tr><th>Owner</th><th>Source</th><th>What it is</th><th>Calls</th></tr></thead><tbody>{src_rows}</tbody></table></div>

<h2>Agreement with the collaborator's IDH_only calls</h2>
<p>Counted only over sample × allele pairs that both runs assessed. The "Agreement" column is calls in both ÷ calls in either. VAF differences are in percentage points (shared calls only). Depth ratio is total DP4 for this source ÷ the collaborator's.</p>
<div class="tw"><table><thead><tr><th>Owner</th><th>Source</th><th>Both</th><th>Collaborator only</th><th>This only</th><th>Agreement</th><th>Median |ΔVAF|</th><th>Max |ΔVAF|</th><th>VAF r</th><th>Depth ratio</th><th>Identical DP4</th></tr></thead><tbody>{conc_rows}</tbody></table></div>

<h2>VAF agreement on shared calls</h2>
<p>Each point is one sample × allele that the collaborator called. The dashed line is y = x. The bcftools panel uses its VAF at every one of the collaborator's calls, whether or not it reached 0.1%. Hover a point for the sample.</p>
<div class="pair">{plots}</div>

<h2>Call-by-call grid</h2>
<p>All {n_grid} sample × allele pairs called by at least one LoFreq run or by the paper. Green cells are calls, with VAF in %. Grey numbers are bcftools VAFs below 0.1%. <b>Red outline</b>: disagrees with the collaborator's IDH_only call. "n.t." means that run didn't target that base.</p>
<div class="legend"><span><span class="sw" style="background:var(--Abg);border:1px solid var(--A)"></span>called</span><span><span class="sw" style="box-shadow:inset 0 0 0 2px var(--C)"></span>differs from Collaborator IDH_only</span></div>
{grid}

<h2>Files</h2>
<ul><li><code>IDH_collaborator_comparison_summary.tsv</code>: the agreement table above</li>
<li><code>IDH_collaborator_comparison_long.tsv</code>: every sample × allele × source, with VAF, DP, DP4 and QUAL</li></ul>
</main></body></html>"""
    with open("IDH_collaborator_comparison_report.html", "w") as out:
        out.write(page)
    for s, r in results:
        print(f"{s['owner']:5} {s['name']:16} both={r['both']:3} collaborator_only={r['only_ref']:2} src_only={r['only_src']:3} "
              f"agree={fmt(r['pct'],1)} maxdiff={fmt(r['max_diff'],3)} r={fmt(r['r'],3)} depth={fmt(r['depth'],3)} dp4={r['dp4']}")
        for d in r["discordant"]:
            if s["id"] in ("final_lofreq", "paper_lofreq", "paper_ngs", "my_exact", "my_win"):
                print("      ", d)


if __name__ == "__main__":
    main()
