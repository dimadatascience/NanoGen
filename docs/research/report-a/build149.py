#!/usr/bin/env python3
"""Report (A): QC report on UMI collapse and genotyping (ticket 159, map 106).

Format, section order, flag presentation and figures are fixed by the resolution of
ticket 149. This script reads aggregate tables only (the q112 / q113 collect tables, the
k_min decision, and the ticket-157 / 158 outputs). It writes:

  <out>/report_A.html   self-contained HTML, inline SVG, no CDN, deterministic
  <out>/report-a.md     aggregate-only summary for docs/research/ (no per-cell rows)
  <out>/inputs.sha256   SHA-256 of every input (logical name, relative path)
  <out>/assertions.tsv  every build assertion with its result

Input paths are read at run time from an inputs table (key <TAB> path relative to
--base); nothing patient-specific is hard-coded here. The build fails (exit 1) if any
assertion fails: headline fired/evaluable counts must equal the frozen summaries
umi-qc.md @ 20d0f27 and call-qc.md @ 550414a, and the outputs must carry no gene
symbol, coordinate, barcode-like string or absolute path.

Usage: build149.py --base <dir> --inputs <inputs.tsv> --out <dir> [--build-sha <sha>]
"""
import argparse
import hashlib
import html
import math
import re
import sys

import numpy as np
import pandas as pd

D1_MIN_PAIRS = 10  # display only: D1 points on fewer pairs are listed in the table view, not drawn
POOL = ["PALM07_E", "PALM08_E", "PALM11_E", "PALM14_E", "PALM21_E", "AML4", "AML5", "sAML1"]
GH = "https://github.com/dimadatascience/NanoGen"
UMI_MD_SHA, CALL_MD_SHA = "20d0f27", "550414a"
CATALOGUE = ("f10195c", "70a71bd")
KMIN_SHA = "c43bd7a"
VERSIONS_SHA = "bf37ccc"
VERDICT_SHA = "c637110"
TKEY_SHA256 = "1f55a033030afcc3641c108db88297f890a86dadc411212c46348b328bc934bf"
CODE = [  # (step, where, version)
    ("v1 calls", "main (q109)", "9fe147a"),
    ("v3 calls", "genotype-v3 (q79)", "61d8809"),
    ("v3-ub calls", "research/94-v3ub-calls (q94)", "23bdfd7"),
    ("read-level dump", "research/110-read-dump (q110)", "c87894a"),
    ("UMI-layer QC", "research/112-umi-qc (q112)", "8926076"),
    ("call-layer QC", "research/113-call-qc (q113)", "ff3b1d0"),
    ("k_min decision", "research/114-kmin (q114)", KMIN_SHA),
    ("U3 per-target reference", "HPC only (ticket 157), u3ref157.py md5", "3b617ba560c6c4096bb7253dd814e3db"),
    ("het-exclusion survivors", "research/158-kmin-survivors (ticket 158)", "be1b68d"),
]


INTRO_HTML = '<section id="intro"><h2>Introduction</h2><h3>Why this report</h3><p>NanoGen genotypes single cells from nanopore reads. Each mRNA molecule carries a random barcode, the UMI. Reads from the same molecule share that UMI, but nanopore sequencing adds errors to it. The pipeline first <strong>groups reads into molecules</strong> by UMI, gives each molecule one allele (REF or ALT), then <strong>calls each cell</strong> MUT, WT or NA at each target from its molecule counts (m mutant and k wild-type molecules).</p><p>Both steps changed between v1 (<code>main</code>) and v3-ub. This report asks two questions on the same 8 patients and the same BAMs:</p><ul><li><strong>UMI layer:</strong> does the new grouping put reads into molecules correctly? It should not split one molecule into several (over-splitting, which inflates counts) or merge different molecules into one (over-merging, which can hide a mutant molecule inside a WT one).</li><li><strong>Call layer:</strong> how do MUT, WT and NA calls change from version to version? Above all, do the newer versions remove real tumour calls (over-correction)?</li></ul><p>It also records the k_min decision: how many WT molecules a cell needs before it is called WT.</p><h3>What changed between the versions</h3><p><strong>v1 → v2 changed grouping and counting.</strong> v1 grouped reads in two steps. First, umi_tools took reads that start at exactly the same position and corrected UMIs one edit apart (the corrected UMI is BX). Then v1 joined reads with the same BX whose start falls in the same 100 bp window, to bring back reads of one molecule, whose starts vary by 6–15 bp. This recovery was only partial. UMI errors were corrected only between reads with the same start, so a read with an error in its UMI and a different start got a different BX and was never joined. The windows are fixed, so a molecule whose reads start either side of a window edge was split: on PALM14E, 31 % of multi-read molecules spanned more than one window. v1 also counted every record, including supplementary alignments. Together, <code>main</code> counted each molecule 5.4–8.1 times on average. v2 groups all primary reads of one cell at one target together, whatever their start, and merges UMIs up to 2 edits apart under a rule that lets a big UMI family absorb a small one. Counts fell to about a fifth (0.19× WT, 0.18× MUT on PALM14E). v2 also estimates the error rate per target instead of per cell.</p><p><strong>v2 → v3 changed only the caller.</strong> A stray mutant molecule (ambient RNA, a PCR chimera, a barcode swap) gives a clean MUT molecule that the error model cannot see, so under v2 a single MUT UMI was significant in every cell. v3 measures this contamination in negative-control cells (T, B and NK cells, which cannot carry the tumour mutations): c is the share of their molecules that read MUT at the target. The caller\'s null becomes error + c. Grouping and counts are identical to v2.</p><p><strong>v3 → v3-ub changed only the null again.</strong> Where a target has few negative-control molecules, c is estimated from very little data and is often 0. v3-ub uses the upper 95 % bound of c instead, so it is stricter exactly at those thin targets. It is a re-call of v3\'s counts; nothing upstream changes.</p><table class="t"><thead><tr><th></th><th>v1 (main)</th><th>v2</th><th>v3</th><th>v3-ub</th></tr></thead><tbody><tr><td>reads grouped together</td><td>same exact start; then same BX within a fixed 100 bp window</td><td>same cell, same target</td><td>as v2</td><td>as v2</td></tr><tr><td>UMIs merged if</td><td>1 edit apart, only among reads with the same start</td><td>≤ 2 edits apart, big family absorbs small</td><td>as v2</td><td>as v2</td></tr><tr><td>molecule unit</td><td>UMI × 100 bp window</td><td>UMI cluster</td><td>as v2</td><td>as v2</td></tr><tr><td>records counted</td><td>all, incl. supplementary</td><td>primary, MAPQ ≥ 20</td><td>as v2</td><td>as v2</td></tr><tr><td>caller null</td><td>error rate per cell</td><td>error rate per target</td><td>error + c (contamination)</td><td>error + upper bound of c</td></tr></tbody></table><p class="muted">Full details, with code SHAs: <a href="{GH}/blob/main/docs/versions.md"><code>docs/versions.md</code></a>. Because v2, v3 and v3-ub share grouping, the UMI layer compares v1 with v2 only. The call layer compares v1, v3 and v3-ub.</p><h3>How every check works</h3><ul><li><strong>Observed against a reference.</strong> No number is judged on its own. Each check compares what we see with what we would expect if nothing were wrong. The reference is one of three things: a <em>null</em> (what chance alone produces), the <em>other version</em>, or an <em>outside truth</em> (short-read UMIs, WES).</li><li><strong>Over the limit only when the whole CI is past it.</strong> A point estimate past the line is not enough. This stops small, noisy groups from being counted. The threshold is the larger of a stated effect size and the measured run-to-run noise.</li><li><strong>CIs come from resampling cells</strong> (1,000 times, within patient and cell group). Cells, not molecules, are the independent units.</li><li><strong>Fixed weights.</strong> Where a rate pools several targets, each target is weighted by its v1 coverage, the same for every version. Otherwise a version that covers a target better would change the mix of targets and look different for that reason alone.</li><li><strong>The patient is the unit.</strong> Rates are computed per patient and variant class and never pooled across patients. A flag counts patients.</li></ul><p class="muted">All definitions were frozen before any number was computed: <a href="{GH}/blob/{CAT}/docs/research/qc-catalogue.md">qc-catalogue.md @ {CAT}</a>.</p></section>'
EXPLAIN = {'U1': '<div class="explain"><div class="phl">How to read this plot</div><p>Each row is one patient and variant class. The dot is v2\'s <em>excess</em>: the share of UMIs whose nearest other UMI in the same cell and target is 1–2 edits away, minus the same share in the null.</p><p><strong>The null:</strong> for each cell, the same number of UMIs is drawn from <em>other</em> cells at the same target (200 draws). UMIs from different cells cannot belong to the same molecule, so any close pairs among them arise by chance, from the UMI length and how diverse the UMIs are. That is the level of closeness we expect between genuinely different molecules.</p><p><strong>Why it works:</strong> if v2 left pieces of one molecule unmerged, those pieces would sit 1–2 edits apart and the cell would have more close pairs than the null. An excess near 0 means v2 merged what it should. The limit is +0.02. v1 is not drawn: its excess is 0.28–0.63 because it never merges across read starts.</p></div>', 'U2': '<div class="explain"><div class="phl">How to read this plot</div><p>Each row is one patient and variant class. 10x short reads read UMIs almost without error, so for the same cell and gene they give the true molecules. Each long-read cluster is matched to a short-read UMI (unique matches only).</p><p><strong>Over-split</strong> (first plot): the share of short-read molecules that v2 cut into 2 or more clusters. 0.10 means 1 in 10 molecules split; 0.01 means 1 in 100. Limit: 0.10. Measured: v2 0.001 to 0.022 (at most about 2 in 100), v1 0.79 to 0.93 (8 to 9 in 10).</p><p><strong>Over-merge</strong> (second plot): the share of v2 clusters that hold 2 or more short-read molecules, meaning two real molecules were joined into one. 0.02 means 2 in 100 clusters hold more than one molecule. Measured: v2 0.0008 to 0.016 (at most about 2 in 100); v1 almost 0, because v1 rarely merges.</p><p>The plot does not show v2\'s share directly. It shows <strong>v2 minus v1, minus the allowance</strong>:</p><ul><li><strong>The allowance</strong> is the merging that v2\'s rule causes even with perfect UMIs. Two different molecules can get UMIs within 2 edits of each other by chance, and v2\'s rule then joins them. To measure this, the short-read UMIs themselves (true, error-free molecules) in each cell and gene are clustered with v2\'s rule, and the clusters holding 2 or more of them are counted. That share is the price of the rule, not an error. Measured: 0.002 or less (2 in 1,000).</li><li><strong>Minus v1:</strong> v1 is the comparison version, so any over-merge v1 already shows is not counted against v2.</li></ul><p>What is left is merging beyond both. Limit: 0.02, so beyond v1 and the allowance at most 2 in 100 v2 clusters may hold two molecules. The highest is PALM08E SNV at 0.025: the estimate is above 0.02, but its CI (0.016 to 0.034) is not entirely above, so it is within the limit.</p><p><strong>Where the limits come from:</strong> both 0.10 and 0.02 were set in the QC catalogue before any number was computed (first in the round-3 draft 9f3e97e, frozen unchanged at f10195c). No reason for either value is recorded: they are stated limits, not derived from data. For over-split the exact value does not change the result: with v2 at 0.022 or less and v1 at 0.79 or more, any limit from about 0.03 to 0.78 gives the same answer.</p></div>',
 'U6': '<div class="explain"><div class="phl">How to read this plot</div><p>Each row is one patient and variant class. A cluster\'s <em>diameter</em> is the largest edit distance between any two of its UMIs. v2 merges UMIs up to 2 edits apart, so a diameter above 4 needs a chain of merges. The dot is v2\'s share of such wide clusters, minus the share expected by chance.</p><p><strong>The null:</strong> the same clustering is run on UMIs drawn from other cells, at the same density. Those UMIs come from different molecules, so any wide cluster there is a chance merge of different molecules. That is the rate of wrong merges we would expect.</p><p><strong>Caveat:</strong> a single molecule whose UMI picked up many errors can also chain past 4 edits, and the null does not contain such molecules. So an excess does not by itself mean wrong merges. The headline rows are the patients where U2 cannot check over-merging directly. Limit: 0.01.</p></div>', 'U3': '<div class="explain"><div class="phl">How to read this plot</div><p>A single molecule should carry one allele. In cells that carry both alleles (at least 2 REF and 2 ALT reads), a cluster with at least 20 % of its reads on the minority allele is <em>mixed</em>. The dot is the share of mixed clusters, minus the same share in the reference. Blue is v1 and orange is v2.</p><p><strong>The reference:</strong> clusters in negative-control cells at myeloid-restricted targets, where the mutation should not exist. There, reads of the other allele can only come from errors, so the mixing there is the error-only baseline. It is reweighted to the same cluster sizes, because big clusters mix differently from small ones.</p><p><strong>Reading it:</strong> an excess above 0.02 means more mixing than errors explain: merged molecules, chimeras or barcode swaps. If v2 over-merged, v2 would mix more than v1. Look at whether the blue and orange dots sit together.</p></div>', 'U3t': '<div class="explain"><div class="phl">How to read this plot</div><p>Each row is one myeloid-restricted target in the U3 reference. The dot is how often control-cell clusters at that target mix alleles. If the reference were error-only, every target would sit low, near the other patients\' level (≤ 0.13). Targets far to the right mean the reference itself contains real two-allele molecules, so U3\'s baseline is too high or uneven in that patient.</p></div>', 'C1': '<div class="explain"><div class="phl">How to read this plot</div><p>Each row is one patient and variant class. The dot is the share of the earlier version\'s tumour MUT calls, at clonal targets, that the later version calls WT.</p><p><strong>Why clonal targets:</strong> WES says nearly every tumour cell carries these mutations. A tumour MUT call there is very likely real, so turning it into WT is the clearest sign of a lost true call. Turning it into NA (no call) is less harmful and is shown separately in the bars below.</p><p><strong>The reference</strong> is the earlier version. The grey band around 0 is v1\'s run-to-run noise: two identical v1 runs differ by that much, so a change inside the band means nothing. Limit: 0.02 (or the noise, if larger).</p></div>', 'C2': '<div class="explain"><div class="phl">How to read this plot</div><p>C1 cannot tell whether the lost calls were real, because v1 is not ground truth. C2 checks this. Take tumour MUT calls at a clonal target that the later version lost, and ones it kept. For each, look at <em>another</em> clonal target in the same cell. Is the cell MUT there?</p><p><strong>Why it works:</strong> a real tumour cell carries all clonal mutations. If the lost calls were real, their cells would be MUT elsewhere at least as often as the kept ones (odds ratio ≥ 1). If the lost calls were noise in cells that are not really mutant, their cells would be MUT elsewhere <em>less</em> often (odds ratio below 1).</p><p>The odds ratio is combined across depth bins at the other target (Mantel–Haenszel), because deeper cells get called more often. Log scale. Over the limit if the whole CI is above 1.5.</p></div>', 'SEL': '<div class="explain"><div class="phl">How to read this plot</div><p>Each row is one patient and variant class. The dot is the removal rate in negative-control cells divided by the removal rate in tumour cells.</p><p><strong>Why it works:</strong> MUT calls in negative-control cells are false by definition, while those in tumour cells at clonal targets are mostly real. A good correction should remove far more of the first than the second. A ratio of 1 means it removes them equally, so it does not separate false from real. Over the limit if the whole CI is below 2. Log scale.</p></div>', 'BAR': '<div class="explain"><div class="phl">How to read this plot</div><p>Each bar is one patient: all of the earlier version\'s tumour MUT calls at clonal targets, with the total at right. Blue is the share still MUT in the later version, orange the share turned WT, green the share turned NA. Orange is the worrying part (a likely real call now reads WT); green means the later version abstains.</p></div>', 'C10': '<div class="explain"><div class="phl">How to read this plot</div><p>Lymphoid-plausible (LP) targets are in genes that blood cells can carry from clonal haematopoiesis, or mutations that WES places early. Negative-control cells may truly carry them. Myeloid-restricted (MR) targets should never be mutated in those cells.</p><p><strong>C10a:</strong> for each class, the MUT rate in control cells divided by the MUT rate in tumour cells; then LP divided by MR. A ratio above 2 means control cells read MUT much more at LP targets, a sign they carry real mutations there. The contamination estimate c would then be too high at those targets. Log scale.</p><p><strong>C10b:</strong> v3→v3-ub tumour removal at LP minus MR targets. If c is inflated at LP targets, v3-ub would remove more real calls there. Limit: 0.05.</p></div>', 'C7': '<div class="explain"><div class="phl">How to read this plot</div><p>Each row is one clonal target with enough data. The model fits each cell\'s counts as a mix of mutant cells (mutant allele fraction a, with overdispersion) and WT cells (error only). π is the fitted share of mutant tumour cells; the dot is π with its CI.</p><p><strong>The reference</strong> is the WES cancer cell fraction (CCF), drawn as a grey band: the share of tumour cells carrying the mutation, measured in bulk DNA. π and the CCF should agree. Over the limit if π\'s whole CI falls more than 0.15 outside the CCF interval. The dashed line marks π = 1.</p></div>', 'D1': '<div class="explain"><div class="phl">How to read this plot</div><p>Each small chart is one patient. For tumour cells at clonal targets, it shows the share of called cells that are WT, at each WT depth k (number of WT molecules). A mutant cell with few molecules can show only WT ones by chance, so the WT share is inflated at low k and should level off as k grows. Where it levels off is the depth at which WT calls stop being driven by missing the mutant allele. This was one of the inputs to k_min.</p></div>'}

ASSERTS = []  # (name, ok, detail)


def check(name, ok, detail=""):
    ASSERTS.append((name, bool(ok), str(detail)))
    return ok


def disp(s):
    """PALM14_E -> PALM14E (display form used in the frozen summaries)."""
    return s.replace("_E", "E")


def esc(s):
    return html.escape(str(s), quote=True)


def f(x, d=3):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "–"
    if isinstance(x, float) and math.isinf(x):
        return "∞"
    return f"{x:.{d}f}"


def ci(e, lo, hi, d=3):
    if pd.isna(e):
        return "–"
    return f"{f(e, d)} [{f(lo, d)}, {f(hi, d)}]"


def tf(x):
    return str(x).strip() == "True"


# ----------------------------------------------------------------------------- inputs
def load_inputs(base, table):
    keys = {}
    for line in open(table):
        line = line.rstrip("\n")
        if not line or line.startswith("#"):
            continue
        k, p = line.split("\t")
        keys[k] = p
    sha = {}
    for k, p in sorted(keys.items()):
        with open(f"{base}/{p}", "rb") as fh:
            sha[k] = hashlib.sha256(fh.read()).hexdigest()
    return keys, sha


def tsv(base, keys, k):
    return pd.read_csv(f"{base}/{keys[k]}", sep="\t", dtype=str, keep_default_na=False)


def num(df, cols):
    for c in cols:
        df[c] = pd.to_numeric(df[c].replace({"inf": "inf", "": "nan"}), errors="coerce")
    return df


# ----------------------------------------------------------------------------- flags
def derive_flags(al, tier="headline"):
    """Per (alarm, ver): patient evaluable if any stratum is; fired if any evaluable stratum fired."""
    out = {}
    a = al[al.tier == tier]
    for (alarm, ver), g in a.groupby(["alarm", "ver"], sort=True):
        ev, fi = [], []
        for s, gs in g.groupby("sample"):
            e = gs.evaluable.map(tf)
            if e.any():
                ev.append(s)
                if (gs.fired.map(tf) & e).any():
                    fi.append(s)
        flag = len(fi) >= 2 or "PALM14_E" in fi
        out[(alarm, ver)] = dict(ev=sorted(ev, key=POOL.index), fi=sorted(fi, key=POOL.index), flag=flag)
    return out


def check_flags_tsv(derived, ft, layer):
    for _, r in ft.iterrows():
        d = derived.get((r.alarm, r.ver))
        if d is None:
            check(f"{layer} flags.tsv row present in per-patient table: {r.alarm} {r.ver}", False)
            continue
        got = (len(d["ev"]), len(d["fi"]), "/".join(sorted(d["fi"])), "yes" if d["flag"] else "no")
        exp = (int(r.evaluable_patients), int(r.fired_patients), "/".join(sorted(x for x in r.fired.split("/") if x)), r.flag)
        check(f"{layer} re-derived = flags.tsv: {r.alarm} [{r.ver}]", got == exp, f"{got} vs {exp}")


NAME_RE = re.compile(r"(PALM\d+E|sAML\d+|AML\d+)")


def md_rows(text, start, stop):
    body = text.split(start, 1)[1].split(stop, 1)[0]
    rows = []
    for line in body.splitlines():
        if line.startswith("|") and not re.match(r"^\|\s*-", line):
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            rows.append(cells)
    return rows[1:]  # drop header


def parse_counts(cell):
    segs = re.split(r"\s/\s(?=\d)", cell.replace("**", ""))
    out = []
    for s in segs:
        m = re.match(r"\s*(\d+)/(\d+)", s)
        if m:
            out.append((int(m.group(1)), int(m.group(2)), sorted(set(NAME_RE.findall(s)))))
    return out


UMI_MAP = [
    ("U1 over-split", "v2", [("U1 over-split (v2 excess over cross-cell null)", "v2")]),
    ("U2 over-split", "v2", [("U2 over-split (v2)", "v2")]),
    ("U2 over-merge", "v2 vs v1", [("U2 over-merge ((v2 - v1) - allowance)", "v2-v1")]),
    ("U3 allele purity", "v1", [("U3 allele purity (v1)", "v1")]),
    ("U3 allele purity", "v2", [("U3 allele purity (v2)", "v2")]),
    ("U6 cluster diameter", "v2", [("U6 cluster diameter > 4 (v2 excess over chance)", "v2")]),
    ("C6", "v1", [("C6 indel own-ALT minus strict-ALT (v1)", "v1")]),
    ("C6", "v2", [("C6 indel own-ALT minus strict-ALT (v2)", "v2")]),
]
CALL_MAP = [
    ("C1 tumour MUT→WT", "v1→v3", [("C1 tumour MUT->WT", "v1>v3")]),
    ("C1 tumour MUT→WT", "v3→v3-ub", [("C1 tumour MUT->WT", "v3>ub")]),
    ("C1 removal selectivity", "v1→v3", [("C1 selectivity", "v1>v3")]),
    ("C1 removal selectivity", "v3→v3-ub", [("C1 selectivity", "v3>ub")]),
    ("C2 cross-target", "v1→v3 / v3→v3-ub", [("C2 cross-target OR", "v1>v3"), ("C2 cross-target OR", "v3>ub")]),
    ("C7 mixture", "v1 / v3 counts", [("C7 pi vs CCF", "v1"), ("C7 pi vs CCF", "v3")]),
    ("C10a class ratio", "v1 / v3", [("C10a class ratio", "v1"), ("C10a class ratio", "v3")]),
    ("C10b", "v3→v3-ub", [("C10b removal LP-MR", "v3>ub")]),
]


def check_against_md(derived, rows, mapping, layer, sha):
    """Every mapped frozen row must equal the re-derived fired/evaluable count, patients and flag."""
    rule_text = {}
    for needle, ver, keys in mapping:
        hit = [r for r in rows if r[0].replace("**", "").startswith(needle) and r[1] == ver]
        if not check(f"{layer} md @ {sha} row found: {needle} [{ver}]", len(hit) == 1, f"{len(hit)} rows"):
            continue
        r = hit[0]
        counts = parse_counts(r[2])
        md_flag = "yes" in r[3].lower()
        check(f"{layer} md row parses into {len(keys)} counts: {needle} [{ver}]", len(counts) == len(keys), r[2])
        for k, c in zip(keys, counts):
            d = derived[k]
            got = (len(d["fi"]), len(d["ev"]), sorted(disp(s) for s in d["fi"]))
            check(f"{layer} over limit / with data = md @ {sha}: {k[0]} [{k[1]}]", got == (c[0], c[1], c[2]),
                  f"derived {got[0]}/{got[1]} {got[2]} vs md {c[0]}/{c[1]} {c[2]}")
            check(f"{layer} flag rule = md @ {sha}: {k[0]} [{k[1]}]", d["flag"] == md_flag,
                  f"derived {d['flag']} vs md {md_flag}")
            rule_text[k] = r[0].replace("**", "")
    return rule_text


# ----------------------------------------------------------------------------- markdown -> html (small subset)
def md_inline(s, refs=None):
    s = esc(s)
    s = re.sub(r"`([^`]+)`", r"<code>\1</code>", s)
    s = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", s)
    s = re.sub(r"(?<![*\w])\*([^*]+)\*(?!\w)", r"<em>\1</em>", s)
    s = re.sub(r"\[([^\]]+)\]\((https?://[^)\s]+)\)", r'<a href="\2">\1</a>', s)
    if refs:
        s = re.sub(r"\[([^\]]+)\]\[([^\]]+)\]",
                   lambda m: f'<a href="{refs.get(m.group(2), "#")}">{m.group(1)}</a>', s)
    return s


def md_block(text, refs=None):
    out, para, lst, tab = [], [], [], []

    def flush():
        nonlocal para, lst, tab
        if para:
            out.append("<p>" + md_inline(" ".join(para), refs) + "</p>")
        if lst:
            out.append("<ul>" + "".join(f"<li>{md_inline(x, refs)}</li>" for x in lst) + "</ul>")
        if tab:
            rows = [[c.strip() for c in t.strip().strip("|").split("|")] for t in tab if not re.match(r"^\|\s*-", t)]
            h = "".join(f"<th>{md_inline(c, refs)}</th>" for c in rows[0])
            b = "".join("<tr>" + "".join(f"<td>{md_inline(c, refs)}</td>" for c in r) + "</tr>" for r in rows[1:])
            out.append(f'<table class="t"><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table>')
        para, lst, tab = [], [], []

    for line in text.splitlines():
        if not line.strip():
            flush()
        elif line.startswith("|"):
            if para or lst:
                flush()
            tab.append(line)
        elif re.match(r"^\s*- ", line):
            if para or tab:
                flush()
            lst.append(re.sub(r"^\s*- ", "", line))
        elif line.startswith("> "):
            flush()
            out.append("<blockquote>" + md_inline(line[2:], refs) + "</blockquote>")
        elif line.startswith("#"):
            flush()
        elif lst and line.startswith("  "):
            lst[-1] += " " + line.strip()
        else:
            if tab:
                flush()
            para.append(line.strip())
    flush()
    return "\n".join(out)


def section(text, start, stop):
    assert start in text, start
    body = text.split(start, 1)[1]
    return body.split(stop, 1)[0] if stop else body


# ----------------------------------------------------------------------------- SVG figures
W = 680
LEFT = 190
RIGHT = 40


def nice_ticks(lo, hi, n=5):
    if hi <= lo:
        hi = lo + 1
    raw = (hi - lo) / n
    mag = 10 ** math.floor(math.log10(raw))
    step = min((s * mag for s in (1, 2, 2.5, 5, 10) if s * mag >= raw), default=10 * mag)
    t0 = math.floor(lo / step) * step
    ticks = []
    t = t0
    while t <= hi + 1e-12:
        ticks.append(0.0 if abs(t) < 1e-12 else round(t, 10))
        t += step
    return ticks


def scale(lo, hi, log=False):
    if log:
        a, b = math.log10(lo), math.log10(hi)
        return lambda x: LEFT + (math.log10(min(max(x, lo), hi)) - a) / (b - a) * (W - LEFT - RIGHT)
    return lambda x: LEFT + (min(max(x, lo), hi) - lo) / (hi - lo) * (W - LEFT - RIGHT)


def forest(rows, thr, xlabel, log=False, note="", band_label="δ_noise", extra_ref=None, thr_label=None, zero=True):
    """rows: dicts label, est, lo, hi, ev (bool), basis, delta (float or 0), tip.
    Fired and quiet points share one ink; non-evaluable rows are labelled gaps."""
    vals = [v for r in rows if r["ev"] for v in (r["est"], r["lo"], r["hi"]) if v is not None and np.isfinite(v)]
    vals += [thr] + [r.get("delta", 0) for r in rows]
    if extra_ref:
        vals += [v for r in rows for v in extra_ref(r) if v is not None]
    if log:
        vals = [v for v in vals if v > 0]
        lo, hi = 10 ** math.floor(math.log10(min(vals) * 0.9)), 10 ** math.ceil(math.log10(max(vals) * 1.1))
        ticks = [t for t in (0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100) if lo <= t <= hi]
    else:
        if zero:
            vals += [0.0]
        lo, hi = min(vals), max(vals)
        pad = 0.06 * (hi - lo or 1)
        lo, hi = lo - pad, hi + pad
        ticks = nice_ticks(lo, hi)
        lo, hi = min(lo, ticks[0]), max(hi, ticks[-1])
    X = scale(lo, hi, log)
    rh, top = 22, 26
    H = top + rh * len(rows) + 46
    s = [f'<svg class="fig" viewBox="0 0 {W} {H}" role="img" aria-label="{esc(xlabel)}">']
    for t in ticks:
        x = X(t)
        s.append(f'<line class="grid" x1="{x:.1f}" x2="{x:.1f}" y1="{top - 6}" y2="{H - 40}"/>')
        s.append(f'<text class="tick" x="{x:.1f}" y="{H - 26}" text-anchor="middle">{t:g}</text>')
    if not log and lo < 0 < hi:
        s.append(f'<line class="zero" x1="{X(0):.1f}" x2="{X(0):.1f}" y1="{top - 6}" y2="{H - 40}"/>')
    xt = X(thr)
    s.append(f'<line class="thr" x1="{xt:.1f}" x2="{xt:.1f}" y1="{top - 10}" y2="{H - 40}"/>')
    anchor = ("end", xt - 4) if xt > W - 170 else ("start", xt + 4)
    s.append(f'<text class="tick" x="{anchor[1]:.1f}" y="{top - 12}" text-anchor="{anchor[0]}">{esc(thr_label or f"limit {thr:g}")}</text>')
    for i, r in enumerate(rows):
        y = top + i * rh + rh / 2
        s.append(f'<text class="lab" x="{LEFT - 10}" y="{y + 4:.1f}" text-anchor="end">{esc(r["label"])}</text>')
        if r.get("delta") and not log:
            x0, x1 = X(-r["delta"]), X(r["delta"])
            s.append(f'<rect class="band" x="{x0:.1f}" y="{y - 8:.1f}" width="{max(x1 - x0, 1):.1f}" height="16"><title>{band_label} ±{r["delta"]:.4f}</title></rect>')
        if extra_ref:
            a, b = extra_ref(r)
            if a is not None:
                s.append(f'<rect class="band" x="{X(a):.1f}" y="{y - 8:.1f}" width="{max(X(b) - X(a), 1):.1f}" height="16"><title>WES CCF interval [{a:.3f}, {b:.3f}]</title></rect>')
        if not r["ev"]:
            s.append(f'<text class="gap" x="{LEFT + 6}" y="{y + 4:.1f}">not enough data: {esc(r["basis"])}</text>')
            continue
        e, l, h = r["est"], r["lo"], r["hi"]
        tip = esc(r.get("tip", f'{r["label"]}: {ci(e, l, h)}'))
        if l is not None and h is not None and not (np.isnan(l) or np.isnan(h)):
            s.append(f'<line class="ci" x1="{X(l):.1f}" x2="{X(h):.1f}" y1="{y:.1f}" y2="{y:.1f}"/>')
            if np.isinf(h) or h > hi:
                s.append(f'<text class="tick" x="{W - RIGHT + 4}" y="{y + 4:.1f}">→</text>')
            if log and l < lo:
                s.append(f'<text class="tick" x="{LEFT - 4}" y="{y - 6:.1f}" text-anchor="end">←</text>')
        if e is not None and not np.isnan(e):
            s.append(f'<circle class="pt" cx="{X(e):.1f}" cy="{y:.1f}" r="4.5"><title>{tip}</title></circle>')
        s.append(f'<rect class="hit" x="{LEFT}" y="{y - rh / 2:.1f}" width="{W - LEFT - RIGHT}" height="{rh}"><title>{tip}</title></rect>')
    s.append(f'<text class="axl" x="{(LEFT + W - RIGHT) / 2:.0f}" y="{H - 8}" text-anchor="middle">{esc(xlabel)}</text>')
    s.append("</svg>")
    cap = f'<p class="cap">{note}</p>' if note else ""
    return "\n".join(s) + cap


def legend(items):
    return '<div class="legend">' + "".join(
        f'<span><i class="sw" style="background:var(--{c})"></i>{esc(n)}</span>' for n, c in items) + "</div>"


def stacked(panels, cats):
    """panels: [(title, [(label, {cat: n})])]; 100 % bars with a 2px surface gap between segments."""
    out = [legend([(n, c) for _, n, c in cats])]
    for title, rows in panels:
        rh, top = 24, 8
        H = top + rh * len(rows) + 28
        s = [f'<div class="sm"><div class="smt">{esc(title)}</div><svg class="fig" viewBox="0 0 {W} {H}" role="img" aria-label="{esc(title)}">']
        X = scale(0, 1)
        for t in (0, 0.25, 0.5, 0.75, 1):
            s.append(f'<line class="grid" x1="{X(t):.1f}" x2="{X(t):.1f}" y1="{top}" y2="{H - 24}"/>')
            s.append(f'<text class="tick" x="{X(t):.1f}" y="{H - 10}" text-anchor="middle">{t:g}</text>')
        for i, (lab, d) in enumerate(rows):
            y = top + i * rh + 3
            tot = sum(d.values())
            s.append(f'<text class="lab" x="{LEFT - 10}" y="{y + 13}" text-anchor="end">{esc(lab)}</text>')
            if tot == 0:
                s.append(f'<text class="gap" x="{LEFT + 6}" y="{y + 13}">no tumour MUT call at a clonal target</text>')
                continue
            x = 0.0
            for k, n, c in cats:
                v = d.get(k, 0) / tot
                if v <= 0:
                    continue
                x0, x1 = X(x), X(x + v)
                w = max(x1 - x0 - 2, 0.5)
                s.append(f'<rect fill="var(--{c})" x="{x0:.1f}" y="{y}" width="{w:.1f}" height="16" rx="2"><title>{esc(lab)} · {esc(n)}: {d.get(k, 0):.0f} of {tot:.0f} ({v:.3f})</title></rect>')
                x += v
            s.append(f'<text class="tick" x="{W - RIGHT + 4}" y="{y + 13}">{tot:.0f}</text>')
        s.append("</svg></div>")
        out.append("\n".join(s))
    return "\n".join(out)


def lines_sm(panels, series, ylab):
    """Small multiples, one per patient: WT-call rate against k, one line per version."""
    out = [legend([(n, c) for _, n, c in series])]
    pw, ph = 170, 140
    out.append('<div class="smrow">')
    for title, data in panels:
        s = [f'<svg class="sfig" viewBox="0 0 {pw} {ph}" role="img" aria-label="{esc(title)}"><text class="smt2" x="4" y="12">{esc(title)}</text>']
        X = lambda k: 28 + (k - 2) / 6 * (pw - 38)
        Y = lambda v: ph - 22 - v * (ph - 44)
        for t in (0, 0.5, 1):
            s.append(f'<line class="grid" x1="28" x2="{pw - 10}" y1="{Y(t):.1f}" y2="{Y(t):.1f}"/><text class="tick" x="24" y="{Y(t) + 3:.1f}" text-anchor="end">{t:g}</text>')
        for k in (2, 4, 6, 8):
            s.append(f'<text class="tick" x="{X(k):.1f}" y="{ph - 8}" text-anchor="middle">{"≥8" if k == 8 else k}</text>')
        for key, name, c in series:
            pts = data.get(key, [])
            if len(pts) > 1:
                d = " ".join(f"{X(k):.1f},{Y(v):.1f}" for k, v, _ in pts)
                s.append(f'<polyline fill="none" stroke="var(--{c})" stroke-width="2" points="{d}"/>')
            for k, v, n in pts:
                s.append(f'<circle fill="var(--{c})" stroke="var(--surface)" stroke-width="1.5" cx="{X(k):.1f}" cy="{Y(v):.1f}" r="3"><title>{esc(title)} · {esc(name)} · k={k}: {v:.3f} ({n:.0f} pairs)</title></circle>')
        s.append("</svg>")
        out.append("".join(s))
    out.append(f'</div><p class="cap">{esc(ylab)}</p>')
    return "\n".join(out)


def table(head, rows, cls="t"):
    h = "".join(f"<th>{x}</th>" for x in head)
    b = "".join("<tr>" + "".join(f"<td>{x}</td>" for x in r) + "</tr>" for r in rows)
    return f'<table class="{cls}"><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table>'


def tview(head, rows):
    return f"<details><summary>Table view</summary>{table(head, rows)}</details>"


def mdtable(head, rows):
    return "\n".join(["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] +
                     ["| " + " | ".join(str(x) for x in r) + " |" for r in rows])


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True)
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--build-sha", default="uncommitted")
    a = ap.parse_args()
    keys, sha = load_inputs(a.base, a.inputs)
    T = lambda k: tsv(a.base, keys, k)
    R = lambda k: open(f"{a.base}/{keys[k]}", encoding="utf-8").read()

    umi_md, call_md = R("frozen_umi_md"), R("frozen_call_md")
    vers_md, verdict_md = R("frozen_versions_md"), R("frozen_verdict_md")
    check("T-key SHA-256 = catalogue amendment 70a71bd", sha["tkey"] == TKEY_SHA256, sha["tkey"][:12])
    check(f"frozen umi-qc.md is the @ {UMI_MD_SHA} copy", "U6 cluster diameter > 4" in umi_md and "#112" in umi_md)
    check(f"frozen call-qc.md is the @ {CALL_MD_SHA} copy", "sealed" in call_md.lower() and "#113" in call_md)
    genes = sorted(set(T("tkey").gene) - {""})

    # ---- alarms and flags
    ua = num(T("umi_alarms"), ["est", "lo", "hi", "delta"])
    ca = num(T("call_alarms"), ["est", "lo", "hi", "nat", "delta"])
    udf, cdf = derive_flags(ua), derive_flags(ca)
    check_flags_tsv(udf, T("umi_flags"), "UMI")
    check_flags_tsv(cdf, T("call_flags"), "call")
    urows = md_rows(umi_md, "## Headline flags", "**No over-merge")
    crows = md_rows(call_md, "## Headline flags", "**Reading:**")
    urule = check_against_md(udf, urows, UMI_MAP, "UMI", UMI_MD_SHA)
    crule = check_against_md(cdf, crows, CALL_MAP, "call", CALL_MD_SHA)
    check("every UMI main check (check, version) is in the frozen table", set(udf) == set(urule), sorted(set(udf) ^ set(urule)))
    check("every call main check (check, version) is in the frozen table", set(cdf) == set(crule), sorted(set(cdf) ^ set(crule)))
    for k, n in [(("C1 tumour MUT->WT", "v1>v3"), "4/5"), (("C1 selectivity", "v1>v3"), "3/5")]:
        check(f"ticket-149 headline count {k[0]} {k[1]} = {n}", f'{len(cdf[k]["fi"])}/{len(cdf[k]["ev"])}' == n)
    for k, n in [(("U3 allele purity (v1)", "v1"), "2/4"), (("U6 cluster diameter > 4 (v2 excess over chance)", "v2"), "4/4")]:
        check(f"ticket-149 headline count {k[0]} = {n}", f'{len(udf[k]["fi"])}/{len(udf[k]["ev"])}' == n)

    # ---- noise floors
    un = num(T("umi_noise"), ["est", "lo", "hi", "delta_noise"])
    cn = num(T("call_noise"), ["est", "lo", "hi", "delta_noise"])
    dn_c1 = {vc: float(cn[(cn.metric == "C1") & (cn.arm == "mut_wt") & (cn.comp == "tum") & (cn.vc == vc)].delta_noise.iloc[0]) for vc in ("SNV", "indel")}
    check("δ_noise tumour SNV MUT→WT = 0.009 (call-qc.md)", f"{dn_c1['SNV']:.3f}" == "0.009", dn_c1["SNV"])

    # ---- C1 transitions (counts) and fixed-weight arms
    c1 = num(T("call_c1"), ["n"])
    cm = num(T("call_metrics"), ["est", "lo", "hi", "nat", "num", "den"])

    def fate(s, trans, vc="all"):
        g = c1[(c1["sample"] == s) & (c1.comp == "tum") & (c1.vc == vc) & (c1.cl == "clonal") & (c1.target == "ALL") & (c1.trans == trans) & (c1.frm == "MUT")]
        return {r.to: r.n for r in g.itertuples()}

    ub_wt = {s: fate(s, "v3>ub", "SNV").get("WT", 0) + fate(s, "v3>ub", "indel").get("WT", 0) for s in POOL}
    ub_wt_total = int(sum(ub_wt.values()))
    ub_wt_where = ", ".join(f"{disp(s)} {int(n)}" for s, n in ub_wt.items() if n > 0)

    def arm(s, a_, vc="all"):
        g = cm[(cm["sample"] == s) & (cm.metric == "C1") & (cm.arm == a_) & (cm.comp == "tum") & (cm.vc == vc) & (cm.cl == "clonal") & (cm.target == "ALL") & (cm.ver == "v3>ub")]
        return g.iloc[0] if len(g) else None

    na_fw = {s: arm(s, "mut_na") for s in POOL}
    na_fw = {s: r for s, r in na_fw.items() if r is not None and not pd.isna(r.est) and r.den > 0}
    na_rng = (min(r.est for r in na_fw.values()), max(r.est for r in na_fw.values()))
    rm_fw = [arm(s, "removal") for s in na_fw]
    c1_ub_al = ca[(ca.alarm == "C1 tumour MUT->WT") & (ca.ver == "v3>ub")]
    check("C1 v3→v3-ub MUT→WT within the limit everywhere (0 over)", not c1_ub_al.fired.map(tf).any())

    # ---- C2 OR range (quoted 0.76–0.91)
    c2 = ca[(ca.alarm == "C2 cross-target OR") & (ca.ver == "v1>v3") & (ca.tier == "headline") & ca.evaluable.map(tf)]
    or_rng = f"{c2.est.min():.2f}–{c2.est.max():.2f}"
    check("C2 v1→v3 MH OR range = 0.76–0.91 (call-qc.md)", or_rng == "0.76–0.91", or_rng)

    # ---- U3 per-target arm (ticket 157)
    u3p = {s: num(T(f"u3_per_target_{s}"), ["clusters_ref", "raw", "raw_lo", "raw_hi", "share_of_mixed", "loo_rw", "loo_rw_lo", "loo_rw_hi", "loo_excess", "loo_excess_lo", "loo_excess_hi", "loo_excess_both", "loo_excess_both_lo", "loo_excess_both_hi"]) for s in ("PALM07_E", "PALM21_E")}
    u3pool = {s: num(T(f"u3_pooled_{s}"), ["ref_rw", "ref_rw_lo", "ref_rw_hi", "excess", "excess_lo", "excess_hi"]) for s in ("PALM07_E", "PALM21_E")}
    u3read = {s: T(f"u3_reading_{s}") for s in ("PALM07_E", "PALM21_E")}
    for s in ("PALM07_E", "PALM21_E"):
        for _, r in u3pool[s][u3pool[s].rule == "strict"].iterrows():
            al = ua[(ua["sample"] == s) & (ua.metric == "U3") & (ua.ver == r.ver) & (ua.vc == r.vc)]
            if len(al):
                check(f"ticket-157 pooled excess = q112 U3 check estimate: {disp(s)} {r.vc} {r.ver}",
                      abs(al.est.iloc[0] - r.excess) < 1e-9, f"{r.excess} vs {al.est.iloc[0]}")
    readings = {(disp(s), r.vc, r.ver): r.reading for s in u3read for _, r in u3read[s][u3read[s].rule == "strict"].iterrows()}
    check("ticket-157 readings (v1 strict): PALM07E SNV spread, PALM21E SNV spread, PALM21E indel one target",
          (readings[("PALM07E", "SNV", "v1")], readings[("PALM21E", "SNV", "v1")], readings[("PALM21E", "indel", "v1")]) == ("spread", "spread", "one target"))
    t1 = u3p["PALM21_E"]
    t1 = t1[(t1.rule == "strict") & (t1.ver == "v1") & (t1.vc == "indel") & (t1.target == "T1")].iloc[0]
    check("PALM21E indel sensitivity (T1 out): both arms 0.054, reference only 0.225 (ticket 157)",
          (f"{t1.loo_excess_both:.3f}", f"{t1.loo_excess:.3f}") == ("0.054", "0.225"), (t1.loo_excess_both, t1.loo_excess))

    # ---- survivors (ticket 158)
    sv = num(T("survivors"), ["a_ref", "d5", "survivors", "fail_p", "fail_k", "fail_tail", "both_k_tail", "only_tail"])
    svA = sv[sv["sample"] == "ALL"]

    def sget(comp, vc, aref, ver):
        g = svA[(svA.comp == comp) & (svA.vc == vc) & (abs(svA.a_ref - aref) < 1e-9) & (svA.ver == ver)]
        return g.iloc[0]
    exp_d5 = {("SNV", 0.347, "v3"): 148, ("SNV", 0.347, "ub"): 171, ("indel", 0.102, "v3"): 1, ("indel", 0.102, "ub"): 7}
    for (vc, ar, ver), n in exp_d5.items():
        check(f"survivor denominator tumour {vc} {ver} = {n} (versions.md §17)", int(sget("tum", vc, ar, ver).d5) == n)
    for s, n in ub_wt.items():
        if n > 0:
            d5 = sv[(sv["sample"] == s) & (sv.comp == "tum") & (sv.ver == "ub") & (abs(sv.a_ref - 0.347) < 1e-9)].d5.sum()
            check(f"{disp(s)}: v3-ub MUT→WT ({int(n)}) ≤ its v3-ub clause WT calls ({int(d5)})", n <= d5)

    # ---- versions.md §17 and the verdict
    refs = dict(re.findall(r"^\[([^\]]+)\]:\s*(\S+)", vers_md, re.M))
    s17 = section(vers_md, "### The decision", "### The p ≥ 0.9 clause")
    check("§17 decision table carries k_min = 3 / 3", "| **k_min** | **3** | **3** |" in s17)
    plateau = [l for l in vers_md.splitlines() if l.startswith("- **Plateau caveat.**")]
    disclosure = [l for l in vers_md.splitlines() if l.startswith("**Disclosure.** The driving dev")]
    check("§17 plateau caveat and D3–D5 disclosure found", len(plateau) == 1 and len(disclosure) == 1)
    v1 = section(verdict_md, "## 1. Pre-registered verdict", "## 2. Labels").split("\n", 1)[1]  # drop the rest of the heading line
    check("verdict §1 quotes O/E 1.66 and 11.2 %", "O/E 1.66" in v1 and "11.2 %" in v1)

    # ---- D1
    d1 = num(T("call_D1"), ["est", "lo", "hi", "n", "pairs"])
    d1 = d1[(d1.comp == "tum") & (d1.cl == "clonal") & (d1.target == "ALL")]

    # ================================================================= HTML
    H = []
    add = H.append
    U = lambda k: f'{GH}/issues/{k}'
    link = lambda t, k: f'<a href="{U(k)}">{esc(t)}</a>'

    def flagrow(layer, key, rule, cmp_, anchor, reading):
        d = (udf if layer == "UMI" else cdf)[key]
        n_f, n_e = len(d["fi"]), len(d["ev"])
        state = "not enough data" if n_e == 0 else ("flag" if d["flag"] else ("over the limit, too few patients for a flag" if n_f else "within the limit"))
        pats = ", ".join(disp(s) for s in d["fi"]) or "–"
        return [layer, esc(rule), esc(cmp_), f"<b>{n_f}/{n_e}</b>", esc(pats), f'<span class="state">{state}</span>', esc(reading), f'<a href="#{anchor}">§</a>'], \
               [layer, rule, cmp_, f"{n_f}/{n_e}", pats, state, reading]

    U3k, U6k = ("U3 allele purity (v1)", "v1"), ("U6 cluster diameter > 4 (v2 excess over chance)", "v2")
    HEAD = [
        ("UMI", ("U1 over-split (v2 excess over cross-cell null)", "v2"), "v2 vs cross-cell null", "umi", "v2 does not split molecules (excess ≤ 0.012)."),
        ("UMI", ("U2 over-split (v2)", "v2"), "v2, short-read anchor", "umi", "v2 agrees with the short-read UMIs (PALM patients only)."),
        ("UMI", ("U2 over-merge ((v2 - v1) - allowance)", "v2-v1"), "v2 vs v1, short-read anchor", "umi", "Almost no wrong merges (≤ 0.016)."),
        ("UMI", U3k, "v1 vs negative-control reference", "u3", "Same under v1 and v2, so not caused by grouping. The reference is unreliable in PALM07E and PALM21E."),
        ("UMI", ("U3 allele purity (v2)", "v2"), "v2 vs negative-control reference", "u3", "Only PALM21E can be evaluated."),
        ("UMI", U6k, "v2 vs chance collisions", "u6", "Probably single molecules with many UMI errors. Unchecked in the AML patients."),
        ("UMI", ("C6 indel own-ALT minus strict-ALT (v1)", "v1"), "v1, indels", "umi", "No difference (0.000)."),
        ("UMI", ("C6 indel own-ALT minus strict-ALT (v2)", "v2"), "v2, indels", "nev", "Too few control-cell molecules to test."),
        ("call", ("C1 tumour MUT->WT", "v1>v3"), "v1→v3", "c1", "v1 over-calls; C2 finds no sign that the lost calls were real."),
        ("call", ("C1 tumour MUT->WT", "v3>ub"), "v3→v3-ub", "c1", f"Below threshold. {ub_wt_total} calls move to WT ({ub_wt_where})."),
        ("call", ("C1 selectivity", "v1>v3"), "v1→v3", "c1", "v3 removes calls from tumour and control cells at similar rates."),
        ("call", ("C1 selectivity", "v3>ub"), "v3→v3-ub", "nev", "Too few control-cell MUT calls to test."),
        ("call", ("C2 cross-target OR", "v1>v3"), "v1→v3", "c2", f"OR {or_rng}: the lost calls look like noise, not tumour."),
        ("call", ("C2 cross-target OR", "v3>ub"), "v3→v3-ub", "c2", "PALM14E 1.61; 0.93 without the phased locus T3–T5."),
        ("call", ("C10a class ratio", "v1"), "v1", "c10", "PALM11E only."),
        ("call", ("C10a class ratio", "v3"), "v3", "c10", "Within the limit."),
        ("call", ("C10b removal LP-MR", "v3>ub"), "v3→v3-ub", "c10", "Within the limit."),
        ("call", ("C7 pi vs CCF", "v1"), "v1 counts", "c7", "Within the limit, but the test has little power."),
        ("call", ("C7 pi vs CCF", "v3"), "v3 counts", "c7", "Within the limit, but the test has little power."),
    ]
    check("summary covers every main check, including those within the limit",
          {k for _, k, *_ in HEAD} == set(udf) | set(cdf), sorted((set(udf) | set(cdf)) ^ {k for _, k, *_ in HEAD}))
    head_html, head_md = [], []
    for layer, key, cmp_, anc, rd in HEAD:
        h_, m_ = flagrow(layer, key, (urule if layer == "UMI" else crule)[key], cmp_, anc, rd)
        head_html.append(h_)
        head_md.append(m_)

    sv_rows = []
    for comp, vc, ar in [("tum", "SNV", 0.347), ("tum", "indel", 0.102), ("tum", "indel", 0.347), ("neg", "SNV", 0.347)]:
        for ver in ("v3", "ub"):
            r = sget(comp, vc, ar, ver)
            sv_rows.append(["tumour" if comp == "tum" else "negative-control (supporting)", vc, f"{ar:.3f}", "v3" if ver == "v3" else "v3-ub",
                            int(r.d5), f"<b>{int(r.survivors)}</b>", int(r.fail_k), int(r.fail_tail), int(r.only_tail), int(r.both_k_tail)])
    sv_head = ["compartment", "class", "a_ref", "version", "D5 calls", "survivors", "fail k &lt; 3", "fail tail", "tail only", "k and tail"]

    add(f"<header><h1>Report (A): QC of UMI collapse and genotyping, v1 → v2 → v3 → v3-ub</h1>"
        f'<p class="sub">Map {link("Wayfinder: UMI-collapse and genotyping QC report, and version changelog", 106)} · '
        f'ticket {link("Build and place report (A)", 159)} · design fixed in {link("Report (A): format, section order and how the flags are shown", 149)}</p>'
        '<p class="sub">8 confirmation-pool patients, canonical BAMs. Aggregate numbers; targets as T1…Tn. '
        'Detail is per patient and target, with no gene names, coordinates, barcodes, UMIs or paths, so any excerpt can be forwarded.</p></header>'
        '<div class="howto"><div class="phl">How to read this report</div><ul>'
        '<li>Each check is run per patient. “Over limit / with data” counts patients: 4/5 means the result was over the limit in 4 of the 5 patients that had enough data.</li>'
        '<li>In the figures each row is a patient and variant class. The dot is the estimate, the line its 95 % CI, and the dashed line the limit. '
        'Rows over and within the limit look the same on purpose; the table view under each figure says which is which. Grey italic rows had too little data and say why.</li>'
        '<li>Boxes headed “Post-hoc reading” are interpretation added after the results were seen. Everything else follows rules fixed before the runs.</li>'
        '<li>Quoted boxes copy earlier decisions word for word. This report does not revisit them.</li></ul></div>')
    toc = [("intro", "Introduction"), ("scope", "0. Scope"), ("summary", "1. Summary"), ("compared", "2. What was compared"), ("umi", "3. UMI layer"),
           ("call", "4. Call layer"), ("kmin", "5. k_min and the het-exclusion survivors"), ("p14", "6. PALM14E deep dive"),
           ("nev", "7. Not enough data, and why"), ("caveats", "8. Caveats and disclosures"), ("methods", "9. Methods and provenance")]
    add('<nav><ol>' + "".join(f'<li><a href="#{a_}">{esc(t)}</a></li>' for a_, t in toc) + "</ol></nav>")

    # introduction
    add(INTRO_HTML.replace("{GH}", GH).replace("{CAT}", CATALOGUE[0]))

    # 0. scope
    add('<section id="scope"><h2>0. Scope</h2>'
        '<p>This report describes; it does not judge. It sets no pass bar, gives no verdict and does not choose between v3 and v3-ub. That choice belongs to the '
        f'{link("Spec: relaxed/strict genotyping mode switch (v3 / v3-ub)", 138)}.</p>'
        '<p>Each check gives a number per patient, which is either over or within a limit set in advance. A check gets a <em>flag</em> when it is over the limit in at least 2 patients, or in PALM14E. '
        'Flags are not added up or ranked.</p>'
        f'<div class="quote"><div class="qlab">Quoted, not re-adjudicated: the confirmation verdict, §1 of <a href="{GH}/blob/{VERDICT_SHA}/docs/research/confirmation-verdict.md">confirmation-verdict.md @ {VERDICT_SHA}</a></div>'
        + md_block(v1) + "</div></section>")

    # 1. summary
    add('<section id="summary"><h2>1. Summary</h2>'
        '<h3>In short</h3><ul>'
        '<li><strong>The new UMI grouping does what it should.</strong> v2 (shared by v3 and v3-ub) does not split molecules (U1, U2), and the short-read check finds almost no wrong merges (U2).</li>'
        '<li><strong>Two UMI-layer flags.</strong> U3: some clusters hold both alleles, but equally under v1 and v2, so grouping is not the cause. '
        'U6: v2 has more wide clusters than chance predicts, most likely single molecules with many UMI errors. Without short-read data, the three AML patients stay unchecked.</li>'
        '<li><strong>Two call-layer flags, both v1→v3.</strong> v3 turns many of v1\'s tumour MUT calls into WT (4 of 5 patients), and removes calls from tumour and control cells at similar rates (3 of 5). '
        'v1 calls 1.7–4.2 times as many MUT cells as v3, and C2 finds no sign that the lost calls were real.</li>'
        f'<li><strong>v3→v3-ub is within every limit.</strong> v3-ub mostly turns calls into NA, not WT. {ub_wt_total} calls go to WT, all through the old p ≥ 0.9 rule.</li>'
        '<li><strong>k_min = 3.</strong> No SNV WT call from the old p ≥ 0.9 rule passes the test that replaces it.</li></ul>'
        '<h3>Every main check, including those within the limit</h3>'
        '<p>Counts are patients. The second number is how many patients had enough data for the check, not 8 (§7 says why). The reading column is post hoc.</p>'
        + table(["layer", "check (limit)", "comparison", "over limit / with data", "over limit in", "result", "post-hoc reading", ""], head_html)
        + f'<div class="named"><strong>Does v3-ub over-correct?</strong> v3-ub moves <strong>{ub_wt_total}</strong> tumour MUT calls at clonal targets to WT ({ub_wt_where}). '
          f'That is within the limit in every patient (0/{len(cdf[("C1 tumour MUT->WT", "v3>ub")]["ev"])}). '
          'Read counts are the same in v3 and v3-ub, so these calls can only come from the p ≥ 0.9 WT rule, and none of them passes the het-exclusion test that replaces it (§5). '
          f'Every other call v3-ub removes becomes NA: {na_rng[0]:.3f}–{na_rng[1]:.3f} of v3 tumour MUT calls at clonal targets, depending on the patient. '
          f'<em>call-qc.md @ {CALL_MD_SHA} says no call moves to WT. That is wrong; see §8.</em></div>'
        + '<h3>The handoff</h3>'
          '<p><strong>k_min = 3</strong> for SNVs and indels (§5). The old rule “call WT if p ≥ 0.9” is replaced by a het-exclusion test. '
          f'None of the old rule\'s SNV WT calls in tumour cells passes it: <strong>0/{int(sget("tum", "SNV", 0.347, "v3").d5)}</strong> in v3, <strong>0/{int(sget("tum", "SNV", 0.347, "ub").d5)}</strong> in v3-ub. '
          f'For indels it depends on a_ref: 0/1 and 0/7 at 0.102, but 0/1 and <strong>{int(sget("tum", "indel", 0.347, "ub").survivors)}/7</strong> at 0.347. The spec still has to choose the indel a_ref.</p>'
          '<p class="muted">There is no overall score and no pick between v3 and v3-ub.</p></section>')

    # 2. compared
    add('<section id="compared"><h2>2. What was compared</h2>'
        f'<p>Versions are defined in <a href="{GH}/blob/main/docs/versions.md"><code>docs/versions.md</code></a> and not repeated here. '
        'The UMI layer compares v1 grouping (ladder S0 emulation) with v2 grouping, which v2, v3 and v3-ub share. The call layer compares v1 (real <code>main</code> runs), v3 and v3-ub.</p>'
        + table(["", ""], [
            ["patients", "PALM07E (library 2), PALM08E, PALM11E, PALM14E, PALM21E, AML4, AML5, sAML1"],
            ["BAMs", "the same final canonical BAM per patient for every version"],
            ["compartments", "<em>tumour compartment</em> (Leukemic), <em>negative-control cells</em> (T/B/NK list), ambiguous; other cells excluded"],
            ["targets", "<em>clonal targets</em> and the target-class key (lymphoid-plausible / myeloid-restricted), SHA-256 asserted"],
            ["v1 run shown", "q109 run 1 for every patient; PALM14E's second run (rep2) is used only for δ_noise"],
            ["CIs", "paired cell bootstrap, B = 1000, cells resampled within patient × compartment"]]) + "</section>")

    # 3. UMI layer
    def frows(al, alarm, ver, vc_order=("SNV", "indel"), tier="headline", delta=0.0):
        g = al[(al.alarm == alarm) & (al.ver == ver) & (al.tier == tier)]
        rows = []
        for s in POOL:
            for vc in vc_order:
                r = g[(g["sample"] == s) & (g.vc == vc)]
                if not len(r):
                    continue
                r = r.iloc[0]
                d = delta(vc) if callable(delta) else delta
                rows.append(dict(label=f"{disp(s)} · {vc}", est=r.est, lo=r.lo, hi=r.hi, ev=tf(r.evaluable),
                                 basis=r.eval_basis, delta=d, fired=tf(r.fired),
                                 tip=f"{disp(s)} · {vc}: {ci(r.est, r.lo, r.hi, 4)} · {r.eval_basis} · {'over the limit' if tf(r.fired) else 'within the limit'}"))
        return rows

    def fig_block(title, rows, thr, xlabel, note="", log=False, extra=None, extra_ref=None, thr_label=None, zero=True):
        tv = tview(["stratum", "estimate [95 % CI]", "enough data", "result", "basis"] + (["CCF interval"] if extra else []),
                   [[esc(r["label"]), ci(r["est"], r["lo"], r["hi"], 4), "yes" if r["ev"] else "no",
                     ("over the limit" if r["fired"] else "within the limit") if r["ev"] else "not enough data", esc(r["basis"])] + ([extra(r)] if extra else []) for r in rows])
        return f'<figure><figcaption>{esc(title)}</figcaption>{forest(rows, thr, xlabel, log=log, note=note, extra_ref=extra_ref, thr_label=thr_label, zero=zero)}{tv}</figure>'

    def missing_note(rows):
        have = {r["label"].split(" · ")[0] for r in rows}
        miss = [disp(s) for s in POOL if disp(s) not in have]
        return f"No data for {', '.join(miss)}." if miss else ""

    add('<section id="umi"><h2>3. UMI layer</h2>'
        '<p>Does v2 group reads into molecules correctly? v2, v3 and v3-ub share the same grouping, so they are one column here. v2 grouping is deterministic, so it has no run-to-run noise.</p>'
        f'<p class="muted">Definitions: <a href="{GH}/blob/{CATALOGUE[0]}/docs/research/qc-catalogue.md">qc-catalogue.md @ {CATALOGUE[0]}</a> §1–§2, amended at {CATALOGUE[1]}. '
        f'Computed in {link("UMI-layer QC: compute the frozen catalogue", 112)}; summary <a href="{GH}/blob/{UMI_MD_SHA}/docs/research/umi-qc.md">umi-qc.md @ {UMI_MD_SHA}</a>. '
        '</p>')
    r = frows(ua, "U1 over-split (v2 excess over cross-cell null)", "v2")
    add('<h3>U1: does v2 split one molecule into several?</h3>' + EXPLAIN['U1'] + '' + fig_block("U1: v2 excess over the cross-cell null (limit 0.02)", r, 0.02, "v2 excess over cross-cell null", missing_note(r)))
    r = frows(ua, "U2 over-split (v2)", "v2")
    add('<h3>U2: does v2 agree with the short-read UMIs?</h3><p>The same cell and gene were also sequenced with 10x short reads. Over-split: one short-read UMI spread over several v2 clusters. '
        'Over-merge: several short-read UMIs in one v2 cluster. Only the PALM patients have short-read data.</p>' + EXPLAIN['U2'] + '' + fig_block("U2 over-split: share of short-read UMIs split by v2 (limit 0.10)", r, 0.10, "v2 over-split fraction", missing_note(r)))
    r = frows(ua, "U2 over-merge ((v2 - v1) - allowance)", "v2-v1")
    add(fig_block("U2 over-merge: v2 minus v1, minus allowance (limit 0.02)", r, 0.02, "(v2 − v1) − allowance",
                  missing_note(r) + " v1 run-to-run noise is under 0.0001. AML5 indel has no over-merge check at all."))
    r = frows(ua, U6k[0], "v2")
    rs = frows(ua, U6k[0], "v2", tier="supporting")
    add('<h3 id="u6">U6: are v2 clusters wider than chance allows?</h3>' + EXPLAIN['U6'] + ''
        + fig_block("U6 headline rows: patients without a U2 over-merge check (limit: excess 0.01)", r, 0.01, "v2 clusters with diameter > 4, excess over chance")
        + fig_block("U6 supporting rows: patients U2 already covers (not counted)", rs, 0.01, "v2 clusters with diameter > 4, excess over chance")
        + '<div class="posthoc"><div class="phl">Post-hoc reading (not pre-registered)</div><p>The observed count includes single molecules whose UMI errors add up past 4 edits. The chance count only covers collisions between different molecules. '
          'So some excess is expected even with no wrong merges. Where the short-read check can see wrong merges (the 5 PALM patients) it finds very few (≤ 0.016). '
          'AML4, AML5 and sAML1 have no short-read data, so for them the question stays open.</p></div>')

    # U3
    u3rows = []
    pts = []
    for s in POOL:
        for ver, c in (("v1", "series-1"), ("v2", "series-2")):
            g = ua[(ua["sample"] == s) & (ua.metric == "U3") & (ua.ver == ver) & (ua.vc == "SNV")]
            if len(g):
                g = g.iloc[0]
                pts.append((s, ver, c, g))
    PW, rh, top = W, 26, 26
    vals = [v for *_, g in pts for v in (g.lo, g.hi) if not pd.isna(v)] + [0.02, 0]
    lo_, hi_ = min(vals) - 0.02, max(vals) + 0.02
    X = scale(lo_, hi_)
    Hh = top + rh * len(POOL) + 46
    s_ = [f'<svg class="fig" viewBox="0 0 {PW} {Hh}" role="img" aria-label="U3 v1 and v2">']
    for t in nice_ticks(lo_, hi_):
        if lo_ <= t <= hi_:
            s_.append(f'<line class="grid" x1="{X(t):.1f}" x2="{X(t):.1f}" y1="{top - 6}" y2="{Hh - 40}"/><text class="tick" x="{X(t):.1f}" y="{Hh - 26}" text-anchor="middle">{t:g}</text>')
    s_.append(f'<line class="zero" x1="{X(0):.1f}" x2="{X(0):.1f}" y1="{top - 6}" y2="{Hh - 40}"/>')
    s_.append(f'<line class="thr" x1="{X(0.02):.1f}" x2="{X(0.02):.1f}" y1="{top - 10}" y2="{Hh - 40}"/><text class="tick" x="{X(0.02) - 4:.1f}" y="{top - 12}" text-anchor="end">limit 0.02</text>')
    for i, s in enumerate(POOL):
        y = top + i * rh + rh / 2
        s_.append(f'<text class="lab" x="{LEFT - 10}" y="{y + 4:.1f}" text-anchor="end">{disp(s)} · SNV</text>')
        for s2, ver, c, g in pts:
            if s2 != s:
                continue
            dy = -4 if ver == "v1" else 4
            if pd.isna(g.est):
                if ver == "v1":
                    s_.append(f'<text class="gap" x="{LEFT + 6}" y="{y + 4:.1f}">not enough data: {esc(g.eval_basis)}</text>')
                continue
            ev = tf(g.evaluable)
            tip = f"{disp(s)} · {ver}: {ci(g.est, g.lo, g.hi)} · {'enough data' if ev else 'not enough data (shown for the v1–v2 comparison)'}"
            s_.append(f'<line stroke="var(--{c})" stroke-width="2" x1="{X(g.lo):.1f}" x2="{X(g.hi):.1f}" y1="{y + dy:.1f}" y2="{y + dy:.1f}"/>')
            fill = f"var(--{c})" if ev else "var(--surface)"
            s_.append(f'<circle cx="{X(g.est):.1f}" cy="{y + dy:.1f}" r="4" fill="{fill}" stroke="var(--{c})" stroke-width="2"><title>{esc(tip)}</title></circle>')
    s_.append(f'<text class="axl" x="{(LEFT + W - RIGHT) / 2:.0f}" y="{Hh - 8}" text-anchor="middle">U3 excess mixing over the negative-control reference (SNV)</text></svg>')
    u3tv = tview(["patient", "v1 excess [95 % CI]", "v1 enough data", "v2 excess [95 % CI]", "v2 enough data"],
                 [[disp(s)] + sum(([ci(g.est, g.lo, g.hi), "yes" if tf(g.evaluable) else "no"] for s2, v, c, g in pts if s2 == s), []) for s in POOL])
    pt_rows, pt_tv = [], []
    for s, vc in (("PALM07_E", "SNV"), ("PALM21_E", "SNV"), ("PALM21_E", "indel")):
        p = u3p[s]
        p = p[(p.rule == "strict") & (p.ver == "v1") & (p.vc == vc)].sort_values("target", key=lambda x: x.str[1:].astype(int))
        pool = u3pool[s]
        pool = pool[(pool.rule == "strict") & (pool.ver == "v1") & (pool.vc == vc)].iloc[0]
        for _, q in p.iterrows():
            ev = q.clusters_ref > 0
            pt_rows.append(dict(label=f"{disp(s)} {vc} · {q.target}", est=q.raw, lo=q.raw_lo, hi=q.raw_hi, ev=ev, basis="no reference cluster", delta=0, fired=False,
                                tip=f"{disp(s)} {vc} {q.target}: raw mixing {ci(q.raw, q.raw_lo, q.raw_hi)}, {q.clusters_ref:.0f} clusters, share {q.share_of_mixed:.2f}, leave-out {f(q.loo_rw)}"))
            pt_tv.append([f"{disp(s)} {vc}", q.target, f"{q.clusters_ref:.0f}", ci(q.raw, q.raw_lo, q.raw_hi, 2), f(q.share_of_mixed, 2), ci(q.loo_rw, q.loo_rw_lo, q.loo_rw_hi), f"pooled {f(pool.ref_rw)}"])
    rd = lambda s, vc: readings[(disp(s), vc, "v1")]
    add('<h3 id="u3">U3: does each cluster carry one allele?</h3>'
        '<p>A single molecule should carry one allele. U3 counts clusters at SNV sites that carry both, and compares that with control cells at myeloid-restricted targets, where no mutation is expected.</p>'
        '<p>U3 stays a main check at 2/4. It was over the limit, and dropping it now would change the rules after seeing the result, so its caveats are given here instead.</p>' + EXPLAIN['U3'] + ''
        f'<figure><figcaption>U3 at SNVs, v1 and v2 side by side. Hollow dots could not be evaluated for that version and are shown only for comparison</figcaption>'
        + legend([("v1", "series-1"), ("v2", "series-2")]) + "\n".join(s_) + u3tv + "</figure>"
        + EXPLAIN['U3t'] + f'<figure><figcaption>Post hoc (ticket 157): how often control-cell clusters mix alleles at each myeloid-restricted target (v1, strict rule)</figcaption>'
        + forest(pt_rows, 0.13, "raw mixed share of negative-control clusters at the target", thr_label="leave-one-out rule bar 0.13", note="The dashed line is at 0.13, the bar the ticket-157 rule used. It is not a limit.")
        + tview(["patient · class", "target", "clusters", "raw mixing [95 % CI]", "share of mixed", "pooled reference with target left out [95 % CI]", ""], pt_tv) + "</figure>"
        + table(["patient · class", "reading (fixed before the run)", "caveat"], [
            ["PALM07E · SNV", rd("PALM07_E", "SNV"), "Both reference targets mix alleles (0.57, 0.58), so the reference measures more than error. U3's assumption fails here, so a U3 within the limit tells us nothing here."],
            ["PALM21E · SNV", rd("PALM21_E", "SNV"), "Five of the seven reference targets with clusters mix alleles at 0.35–0.59. The assumption fails here too. No target is left out."],
            ["PALM21E · indel (supporting)", rd("PALM21_E", "indel") + ": T1", f'Most mixing comes from T1. Without T1 in either arm the excess is <strong>{t1.loo_excess_both:.3f}</strong> (headline {f(ua[(ua["sample"] == "PALM21_E") & (ua.metric == "U3") & (ua.ver == "v1") & (ua.vc == "indel")].est.iloc[0])}). '
             f'<sup>a</sup>'],
        ]) + f'<p class="cap"><sup>a</sup> Removing T1 from the reference only gives {t1.loo_excess:.3f} [{t1.loo_excess_lo:.3f}, {t1.loo_excess_hi:.3f}], because T1 is still in the test arm. Removing it from both is the fair comparison. '
          f'Without T1 the reference is {t1.loo_rw:.3f}, upper CI {t1.loo_rw_hi:.3f}: the estimate is under the 0.13 bar, the CI is not. This is a sensitivity check, not a new check.</p>'
        + '<div class="posthoc"><div class="phl">Post-hoc reading (not pre-registered)</div><p>U3 is about the same under v1 and v2 (PALM08E 0.131 / 0.132, PALM11E 0.128 / 0.110, PALM21E 0.238 / 0.247). '
          'v1 cannot join UMIs more than one edit apart, so the mixing arises before grouping, for example from chimeric reads or barcode swaps. It does not tell the versions apart.</p>'
          '<p>At the worst reference targets, mixing stays level or rises in bigger clusters. Read errors would fall with cluster size, so these look like real two-allele molecules in control cells (ticket 157).</p></div>')
    sup = [("U8 v2 reads per molecule >= v1", "v2-v1"), ("U9 v1 double-count / emulation check", "v2")]
    srow = []
    for alarm, ver in sup:
        g = ua[(ua.alarm == alarm) & (ua.ver == ver)]
        e = g.evaluable.map(tf)
        srow.append([esc(alarm), f"{int((g.fired.map(tf) & e).sum())}/{int(e.sum())} strata", "supporting"])
    g = ua[(ua.metric == "C6") & ua.evaluable.map(tf)]
    add('<h3>Supporting and exploratory checks, and C6</h3>' + table(["check", "over limit / with data", "tier"], srow)
        + '<p>Exploratory, from umi-qc.md. U4: read ends spread more within v2 clusters than v1 units everywhere, but the comparison is biased. '
          'U7: 1–6 % of raw UMIs at a target appear in 2 or more cells. U5 is in §6.</p>'
          '<p>C6 moved here from the call layer because it needs the read-level data. v1 shows no difference (0.000) in the two patients where it can be computed (PALM08E, PALM21E). v2 cannot be evaluated.</p></section>')

    # 4. call layer
    add('<section id="call"><h2>4. Call layer</h2>'
        '<p>How do the MUT, WT and NA calls change from one version to the next?</p>'
        f'<p class="muted">Computed in {link("Call-layer QC: compute the frozen catalogue and the k_min inputs", 113)}; summary <a href="{GH}/blob/{CALL_MD_SHA}/docs/research/call-qc.md">call-qc.md @ {CALL_MD_SHA}</a>. '
        f'v1 numbers carry their run-to-run noise (δ_noise) from the two PALM14E runs, drawn as a grey band around 0 (tumour MUT→WT: SNV {dn_c1["SNV"]:.4f}, indel {dn_c1["indel"]:.4f}).</p>')
    r1 = frows(ca, "C1 tumour MUT->WT", "v1>v3", delta=lambda vc: dn_c1[vc])
    r2 = frows(ca, "C1 tumour MUT->WT", "v3>ub")
    add('<h3 id="c1">C1: how many tumour MUT calls become WT?</h3><p>At clonal targets, nearly every tumour cell should be mutant. A high MUT→WT rate means the newer version may be missing real mutations.</p>' + EXPLAIN['C1'] + ''
        + fig_block("C1 v1→v3, fixed-weight (limit: max(0.02, δ_noise))", r1, 0.02, "share of earlier tumour MUT calls moved to WT", missing_note(r1) + " They have no clonal target.")
        + fig_block("C1 v3→v3-ub, fixed-weight (limit 0.02)", r2, 0.02, "share of v3 tumour MUT calls moved to WT", missing_note(r2)))
    c2r = [frows(ca, "C2 cross-target OR", v, vc_order=("all",)) for v in ("v1>v3", "v3>ub")]
    add('<h3 id="c2">C2: were the lost calls real?</h3><p>If a lost call\'s cell is mutant at another clonal target more often than a kept call\'s cell, the lost calls were probably real (limit: OR 1.5).</p>' + EXPLAIN['C2'] + ''
        + fig_block("C2 v1→v3, Mantel–Haenszel OR (over the limit if the whole CI is above 1.5)", c2r[0], 1.5, "Mantel–Haenszel OR (log scale)", log=True)
        + fig_block("C2 v3→v3-ub", c2r[1], 1.5, "Mantel–Haenszel OR (log scale)", log=True,
                    note="PALM14E v3→v3-ub is 0.93 when pairs inside the phased locus T3–T5 are left out."))
    c1tab = []
    for s in POOL:
        for vc in ("SNV", "indel"):
            g = ca[(ca["sample"] == s) & (ca.alarm == "C1 tumour MUT->WT") & (ca.ver == "v1>v3") & (ca.vc == vc)]
            if len(g):
                g = g.iloc[0]
                c1tab.append([f"{disp(s)} · {vc}", ci(g.est, g.lo, g.hi), f(g.nat), f(dn_c1[vc], 4), "over the limit" if tf(g.fired) else ("within the limit" if tf(g.evaluable) else "not enough data"), esc(g.eval_basis)])
    add('<div class="posthoc"><div class="phl">Post-hoc reading (not pre-registered)</div>'
        '<p>v1 is not ground truth. On these BAMs v1 calls 1.7–4.2 times as many MUT cells as v3 (ticket 109). '
        f'C2 finds no sign that the lost calls were real: a lost call\'s cell is less often mutant elsewhere than a kept call\'s cell (OR {or_rng}, every CI reaching below 1.5).</p>'
        '<p>PALM11E\'s 0.60 comes from T1, its clonal indel. v1 is unstable there between BAMs (44 → 2,453 MUT cells), and v3 calls it NA everywhere. The v1 numbers come from q109 run 1.</p></div>'
        + table(["stratum", "v1→v3 fixed-weight [95 % CI]", "natural", "δ_noise", "result", "basis"], c1tab))
    rs1 = frows(ca, "C1 selectivity", "v1>v3")
    rs2 = frows(ca, "C1 selectivity", "v3>ub")
    add('<h3>C1 selectivity: are removals aimed at false calls?</h3><p>Calls in control cells are false, calls in tumour cells mostly real. A good filter removes far more from control cells: the ratio should be at least 2.</p>' + EXPLAIN['SEL'] + ''
        + fig_block("C1 selectivity v1→v3 (over the limit if the whole CI is below 2)", rs1, 2.0, "control-cell removal ÷ tumour removal (log scale)", log=True)
        + fig_block("C1 selectivity v3→v3-ub (needs at least 30 control-cell MUT calls under v3)", rs2, 2.0, "ratio (log scale)", log=True))
    panels = []
    cats = [("MUT", "kept MUT", "series-1"), ("WT", "MUT→WT", "series-2"), ("NA", "MUT→NA", "series-3")]
    tvr = []
    for trans, tl in (("v1>v3", "v1→v3"), ("v3>ub", "v3→v3-ub")):
        rows = []
        for s in POOL:
            d = fate(s, trans)
            rows.append((disp(s), d))
            tvr.append([tl, disp(s)] + [f"{d.get(k, 0):.0f}" for k, *_ in cats])
        panels.append((f"Tumour MUT calls at clonal targets: {tl} (count at right)", rows))
    add('<h3>Where each tumour MUT call ends up</h3>' + EXPLAIN['BAR'] + '<figure><figcaption>Tumour cells, clonal targets, SNVs and indels together</figcaption>'
        + stacked(panels, cats) + tview(["transition", "patient", "kept MUT", "MUT→WT", "MUT→NA"], tvr) + "</figure>")
    natab = [[disp(s), ci(r_.est, r_.lo, r_.hi), f"{int(r_.num)}/{int(r_.den)}", f"{int(ub_wt[s])}"] for s, r_ in na_fw.items()]
    add('<p>v3→v3-ub per patient: the share of v3 tumour MUT calls at clonal targets that become NA (fixed-weight), and how many become WT.</p>'
        + table(["patient", "MUT→NA fixed-weight [95 % CI]", "MUT→NA count", "MUT→WT count"], natab))
    # C10
    ra = frows(ca, "C10a class ratio", "v1", vc_order=("all",))
    rb = frows(ca, "C10a class ratio", "v3", vc_order=("all",))
    rc = frows(ca, "C10b removal LP-MR", "v3>ub", vc_order=("all",))
    add('<h3 id="c10">C10: do the two target classes behave differently?</h3><p>Lymphoid-plausible (LP) targets can be mutated in control cells too; myeloid-restricted (MR) ones should not be.</p>' + EXPLAIN['C10'] + ''
        + fig_block("C10a v1: LP ÷ MR ratio (over the limit if the whole CI is above 2)", ra, 2.0, "ratio (log scale)", log=True)
        + fig_block("C10a v3", rb, 2.0, "ratio (log scale)", log=True)
        + fig_block("C10b v3→v3-ub: tumour removal, LP minus MR (limit 0.05)", rc, 0.05, "LP − MR removal"))
    # C7
    c7 = ca[(ca.metric == "C7")]
    c7rows = []
    for ver in ("v1", "v3"):
        g = c7[c7.ver == ver]
        for s in POOL:
            for _, q in g[g["sample"] == s].sort_values("target", key=lambda x: x.str[1:].astype(int)).iterrows():
                if not tf(q.evaluable):
                    continue
                m = re.findall(r"[-\d.]+", q.reference)
                c7rows.append(dict(label=f"{disp(s)} {q.target} · {ver}", est=q.est, lo=q.lo, hi=q.hi, ev=True, basis=q.eval_basis, delta=0, fired=tf(q.fired),
                                   ccf=(float(m[0]), float(m[1])), tip=f"{disp(s)} {q.target} {ver}: π {ci(q.est, q.lo, q.hi)}, CCF [{m[0]}, {m[1]}]"))
    nev7 = int((~c7.evaluable.map(tf)).sum())
    add('<h3 id="c7">C7: does the fitted mutant share match WES?</h3><p>π is the share of tumour cells the model calls mutant; WES gives the clonal fraction (CCF). They should agree.</p>' + EXPLAIN['C7'] + ''
        + fig_block("C7: fitted π (dot and CI) against the WES clonal fraction (grey band), targets with enough data only", c7rows, 1.0, "π",
                    note=f"{nev7} target rows cannot be evaluated and are not drawn (§7). The dashed line marks π = 1.",
                    extra=lambda r: f"[{r['ccf'][0]:.3f}, {r['ccf'][1]:.3f}]", extra_ref=lambda r: r.get("ccf", (None, None)), thr_label="π = 1 (not a limitd)", zero=False)
        + '<div class="posthoc"><div class="phl">Caveat (call-qc.md)</div><p>For most targets the fit puts π near 1 with strong overdispersion (ρ 0.6–0.98). Then π and ρ can trade off, so the fit cannot tell a lower π from more overdispersion. '
          'A C7 within the limit says π fits a clonal fraction near 1; it says little about missed calls.</p><p>C4 (allele fraction outside 0.25–0.75) was over the limit at 4 targets under both count sets: AML5 T1 and PALM08E T4 (SNV), PALM11E T1 and sAML1 T11 (indel).</p></div>')
    # supporting call alarms
    srow = []
    for alarm in ["C1u all-target tumour MUT->WT", "C3 v3 >= v3-ub sensitivity", "C5 v3-ub NA >= v3 NA", "C8 v3 UMIs/cell <= v1", "C11 FDR order", "C12 false-MUT order (allT)", "C12 false-MUT order (MR)", "C7s call-based clone fraction vs CCF", "C4 allele fraction"]:
        g = ca[ca.alarm == alarm]
        for ver in sorted(g.ver.unique()):
            gg = g[g.ver == ver]
            e = gg.evaluable.map(tf)
            fi = gg[gg.fired.map(tf) & e]
            srow.append([esc(alarm), esc(ver.replace(">", "→").replace("ub", "v3-ub")), f"{len(fi)}/{int(e.sum())}",
                         esc(", ".join(sorted({f"{disp(x.sample)} {x.vc} {x.target}" if x.target != "ALL" else f"{disp(x.sample)} {x.vc}" for x in fi.itertuples()})) or "–")])
    add('<h3>Supporting checks (shown, not counted toward flags)</h3>' + table(["check", "comparison", "rows over limit / rows with data", "where over limit"], srow)
        + '<p class="cap">Counted over every row (patient × compartment × class × target subset). call-qc.md counts C8 over 24 coarser strata. No row is over the limit either way.</p>'
        + '<p><strong>PALM11E T1 changes a lot between BAMs under v1:</strong> 44 MUT cells on the old BAM, 2,453 on the canonical one. v3 calls this clonal indel NA in every cell on both (ticket 109).</p></section>')

    # 5. k_min
    surv_tab = table(sv_head, sv_rows)
    add('<section id="kmin"><h2>5. k_min and the het-exclusion survivors</h2>'
        f'<div class="quote"><div class="qlab">Quoted from <a href="{GH}/blob/{VERSIONS_SHA}/docs/versions.md#17-the-wt-depth-threshold-k_min-decided-split-out-to-v4"><code>docs/versions.md</code> §17 @ {VERSIONS_SHA}</a>, “The decision”</div>'
        + md_block(s17, refs) + md_block(plateau[0], refs) + md_block(disclosure[0], refs) + "</div>"
        + '<h3>Would the old WT calls survive the new test?</h3><p class="muted">A count only: no threshold, and it does not reopen k_min.</p>'
          f'<p>The decision replaces the rule “call WT if p ≥ 0.9” with a het-exclusion test. This table counts how many of the old rule\'s WT calls at clonal targets would stay WT '
          f'({link("Het-exclusion survivor count of the replaced WT clause", 158)}). A call stays WT if p ≥ 0.9, k ≥ 3, and P(X ≤ m) ≤ 0.10 with X ~ Bin(m + k, a_ref). '
          'v1 never had the old rule. Indels are shown at both a_ref values: their own value (0.102) rests on only 3 targets, and §17 leaves the choice open.</p>' + surv_tab)
    D1html = []
    for vc in ("SNV", "indel"):
        pans = []
        for s in POOL:
            g = d1[(d1["sample"] == s) & (d1.vc == vc)]
            if not len(g):
                continue
            data = {}
            for ver in ("v1", "v3", "ub"):
                gg = g[g.ver == ver].sort_values("n")
                data[ver] = [(int(x.n), float(x.est), float(x.pairs)) for x in gg.itertuples() if not pd.isna(x.est) and x.pairs >= D1_MIN_PAIRS]
            pans.append((disp(s), data))
        D1html.append(f"<figure><figcaption>D1, {vc}: how often tumour cells at clonal targets are called WT, by WT depth k</figcaption>"
                      + lines_sm(pans, [("v1", "v1", "series-1"), ("v3", "v3", "series-2"), ("ub", "v3-ub", "series-3")], f"y: WT-call rate (WT ÷ called) among cell × target pairs with n = k; x: k (8 = ≥ 8). Points with fewer than {D1_MIN_PAIRS} pairs are not drawn (table view has all). v3 and v3-ub share counts, so their lines often overlap.")
                      + tview(["patient", "version", "k", "WT-call rate [95 % CI]", "pairs"],
                              [[disp(x.sample), x.ver.replace("ub", "v3-ub"), int(x.n), ci(x.est, x.lo, x.hi), f"{x.pairs:.0f}"] for x in d1[(d1.vc == vc) & d1.ver.isin(["v1", "v3", "ub"])].itertuples()])
                      + "</figure>")
    add('<h3>D1: how often are tumour cells called WT at each depth?</h3>' + EXPLAIN['D1'] + '' + "".join(D1html) + "</section>")

    # 6. PALM14E
    p14 = []
    for lay, al in (("UMI", ua), ("call", ca)):
        g = al[(al["sample"] == "PALM14_E") & (al.tier == "headline")]
        for x in g.itertuples():
            p14.append([lay, esc(x.alarm), x.vc, esc(x.ver.replace(">", "→").replace("ub", "v3-ub")) if lay == "call" else x.ver, esc(getattr(x, "target", "ALL")),
                        ci(x.est, x.lo, x.hi), "over the limit" if tf(x.fired) else ("within the limit" if tf(x.evaluable) else "not enough data"), esc(x.eval_basis)])
    rp = num(T("runpair"), ["rows", "MUT_run1", "MUT_run2", "WT_run1", "WT_run2", "count_diff", "call_diff"])
    rp = rp[rp.target.str.match(r"^T\d+$")]
    called = rp.MUT_run1.sum() + rp.WT_run1.sum()
    check("PALM14E v1 run pair: 39 call differences (ticket 109)", int(rp.call_diff.sum()) == 39, int(rp.call_diff.sum()))
    u5 = num(T("u5"), ["frac", "v2_bundles", "v2_mol_per_bundle", "v1_units_ge1", "v1_units_ge2"])
    nf = []
    for m_, arm_, vc_, ver_, lab in [("U8", "reads_per_molecule", "SNV", "v1", "U8 reads per molecule, SNV"), ("U8", "reads_per_molecule", "indel", "v1", "U8 reads per molecule, indel"),
                                     ("U2", "over_merge", "all", "v1", "U2 v1 over-merge"), ("C6", "own_minus_strict_neg_allT", "indel", "v1", "C6, negative-control cells, all targets")]:
        g = un[(un.metric == m_) & (un.arm == arm_) & (un.vc == vc_) & (un.ver == ver_)]
        nf.append([lab, f"{g.delta_noise.iloc[0]:.4f}"])
    for vc in ("SNV", "indel"):
        nf.append([f"C1 tumour MUT→WT, {vc}", f"{dn_c1[vc]:.4f}"])
    p14t = c1[(c1["sample"] == "PALM14_E") & (c1.comp == "tum") & (c1.cl == "clonal") & (c1.target != "ALL") & (c1.frm == "MUT") & c1.trans.isin(["v1>v3", "v3>ub"])]
    p14rows = []
    for (tgt, vc), g in sorted(p14t.groupby(["target", "vc"]), key=lambda x: int(x[0][0][1:])):
        row = [tgt, vc]
        for tr in ("v1>v3", "v3>ub"):
            d = {x.to: x.n for x in g[g.trans == tr].itertuples()}
            row.append(f"{d.get('MUT', 0):.0f} / {d.get('WT', 0):.0f} / {d.get('NA', 0):.0f}")
        p14rows.append(row)
    add('<section id="p14"><h2>6. PALM14E deep dive</h2>'
        '<p>PALM14E is the map\'s deep-dive patient. All 7 of its targets are lymphoid-plausible (CCF ≥ 0.9), so it has <strong>no myeloid-restricted target</strong>. '
        'That rules out U3\'s reference, C6, C10 and the MR parts of C11 and C12.</p>'
        '<h3>Run-to-run noise in v1</h3>'
        f'<p>We ran <code>main</code> twice on PALM14E with the same code, image and inputs. {int(rp.call_diff.sum())} of {called:.0f} calls differ ({rp.call_diff.sum() / called * 100:.2f} %), '
        f'and {int(rp.count_diff.sum())} rows have different counts. The cause is umi_tools\' hash seed: changing only the seed changes 925 covered rows (ticket 110). v2 gives the same result with either seed.</p>'
        + table(["target", "rows", "MUT run 1 / 2", "WT run 1 / 2", "rows with count differences", "call differences"],
                [[x.target, f"{x.rows:.0f}", f"{x.MUT_run1:.0f} / {x.MUT_run2:.0f}", f"{x.WT_run1:.0f} / {x.WT_run2:.0f}", f"{x.count_diff:.0f}", f"{x.call_diff:.0f}"] for x in rp.itertuples()])
        + table(["δ_noise (largest absolute end of the 95 % CI)", "value"], nf)
        + '<h3>Is sequencing saturated? (U5)</h3>' + table(["fraction of reads", "v2 bundles", "v2 molecules per bundle", "v1 units (≥ 1 read)", "v1 units (≥ 2 reads)"],
                                          [[f"{x.frac:g}", f"{x.v2_bundles:.0f}", f"{x.v2_mol_per_bundle:.2f}", f"{x.v1_units_ge1:.0f}", f"{x.v1_units_ge2:.0f}"] for x in u5.itertuples()])
        + '<p>v2 molecules per bundle keep rising up to 100 % of reads, so the library is not sequenced to saturation.</p>'
        + '<h3>What happens to each tumour MUT call, per target (kept / →WT / →NA)</h3>'
        + table(["target", "class", "v1→v3", "v3→v3-ub"], p14rows)
        + '<h3>All main-check rows for PALM14E</h3>'
        + table(["layer", "check", "class", "version", "target", "estimate [95 % CI]", "result", "basis"], p14) + "</section>")

    # 7. not evaluable
    nev = []
    for lay, al, df in (("UMI", ua, udf), ("call", ca, cdf)):
        for (alarm, ver) in sorted(df):
            g = al[(al.alarm == alarm) & (al.ver == ver) & (al.tier == "headline")]
            ev = set(df[(alarm, ver)]["ev"])
            for s in POOL:
                gs = g[g["sample"] == s]
                if s in ev:
                    continue
                why = "no stratum (no target of this kind)" if not len(gs) else "; ".join(sorted({f"{x.vc}: {x.eval_basis}" if alarm != "C7 pi vs CCF" else x.eval_basis.split(",")[0] for x in gs.itertuples()}))[:220]
                nev.append([lay, esc(alarm), esc(ver), disp(s), esc(why)])
    add('<section id="nev"><h2>7. Not enough data, and why</h2>'
        '<p>A patient counts for a check if at least one of its groups has enough data. The main reasons a patient drops out:</p><ul>'
        '<li>PALM14E has no myeloid-restricted target, so it has no U3 reference and no C6.</li>'
        '<li>U2 needs short-read data, which only the 5 PALM patients have.</li>'
        '<li>C6 needs at least 1,000 control-cell molecules at myeloid-restricted indels. Only PALM08E and PALM21E have that, and only under v1.</li>'
        '<li>C1 needs clonal targets; PALM07E and PALM21E have none. C1 selectivity for v3→v3-ub needs at least 30 control-cell MUT calls under v3, and no patient has that many.</li>'
        '<li>U1 has no v1 result: its v1 bootstrap CIs sit below the estimates, so they cannot be trusted.</li></ul>'
        '<p>The table lists every patient left out of each main check, with the count its minimum was checked on.</p>'
        + table(["layer", "check", "version", "patient", "data available (what the minimum is checked on)"], nev) + "</section>")

    # 8. caveats
    add('<section id="caveats"><h2>8. Caveats and disclosures</h2><ul>'
        '<li><strong>C7 has little power.</strong> C7 within the limit says little about missed calls (§4).</li>'
        '<li><strong>The flag rule has no known false-flag rate.</strong> Each check has at most 5 patients and there are many checks, so some flags will appear by chance. A flag says where to look, not that something is wrong.</li>'
        '<li><strong>v1 is not reproducible run to run,</strong> because umi_tools hashes UMIs with a random seed (§6). Every v1 number is shown with its run-to-run noise.</li>'
        '<li><strong>Decision inputs seen early (ticket 113).</strong> The first version of call-qc.md (ff3b1d0) showed D2–D5 values before the k_min ticket had fixed α.</li>'
        '<li><strong>Decision inputs seen early (ticket 114).</strong> The dev saw D3–D5 before the k_min rule was fixed. The rule was then applied mechanically (quoted in §5).</li>'
        f'<li><strong>call-qc.md @ {CALL_MD_SHA} is wrong on one point.</strong> It says v3→v3-ub moves no tumour MUT call to WT. The counts show {ub_wt_total} ({ub_wt_where}). '
        'No result or flag changes: the highest rate is 0.010, under the 0.02 limit, so C1 v3→v3-ub stays 0/5. The map and the ticket-149 design repeated the sentence.</li>'
        '<li><strong>Labelled as post hoc:</strong> the readings under each flag, and the U3 per-target panel with its sensitivity check.</li></ul></section>')

    # 9. methods
    inp = [[esc(k), f"<code>{sha[k][:16]}…</code>"] for k in sorted(keys)]
    n_ok = sum(ok for _, ok, _ in ASSERTS)
    add('<section id="methods"><h2>9. Methods and provenance</h2>'
        '<p><strong>Reference arm</strong>: in U3, negative-control cells × myeloid-restricted targets, reweighted by cluster size to the test arm. '
        '<strong>δ_noise</strong>: the largest absolute end of the 95 % CI of a metric between two runs that should be identical (v1: PALM14E run pair / hash-seed pair); limits use max(stated limit, δ_noise). '
        '<strong>Fixed weights</strong>: each target\'s v1-covered pairs in the compartment. '
        'Headline counts are re-derived here from the per-patient tables (a patient has enough data if any of its groups does, and is over the limit if any such group is) and asserted equal to the frozen summaries.</p>'
        + table(["step", "code", "version"], [[esc(a_), esc(b), f"<code>{esc(c)}</code>"] for a_, b, c in CODE + [("this report", "research/149-report-a, build149.py", a.build_sha)]])
        + f'<p>Catalogue <code>{CATALOGUE[0]}</code> + amendment <code>{CATALOGUE[1]}</code>; target-class key SHA-256 <code>{TKEY_SHA256[:16]}…</code> (asserted); k_min decision <code>{KMIN_SHA}</code>.</p>'
        + '<h3>Inputs</h3><p>Logical input names with SHA-256; their locations are in <code>inputs.sha256</code> beside this file (HPC <code>q149_report/out/</code>).</p>' + table(["input", "SHA-256"], inp)
        + f'<h3>Build assertions: {n_ok}/{len(ASSERTS)} hold</h3>'
        + '<p>The privacy checks (no gene symbol, coordinate, barcode-like string or absolute path) run on the finished text and are counted in the totals and listed in <code>assertions.tsv</code>.</p>'
        + f'<details><summary>All assertions</summary>{table(["assertion", "result", "detail"], [[esc(n), "holds" if ok else "<b>DOES NOT HOLD</b>", esc(d)] for n, ok, d in ASSERTS])}</details>'
        + "</section>")

    css = """
body{color-scheme:light;--surface:#ffffff;--text-primary:#191919;--text-secondary:#666666;--grid:#e6e6e6;--band:#ececec;--series-1:#257de0;--series-2:#f47230;--series-3:#00b894;--rule:#d0d0d0;--qbg:#f6f6f4}
@media (prefers-color-scheme:dark){body:where(:not([data-theme="light"])){color-scheme:dark;--surface:#191919;--text-primary:#efefef;--text-secondary:#9c9c9c;--grid:#333;--band:#2c2c2c;--series-1:#338ced;--series-2:#e76624;--series-3:#00a888;--rule:#444;--qbg:#222}}
body{margin:0;background:var(--surface);color:var(--text-primary);font:15px/1.5 system-ui,-apple-system,Segoe UI,sans-serif}
.viz-root{max-width:980px;margin:0 auto;padding:24px 28px 60px}
h1{font-size:1.55em;margin:.2em 0}h2{margin-top:2.2em;border-bottom:1px solid var(--rule);padding-bottom:.2em}h3{margin-top:1.6em}
a{color:var(--series-1)}code{font-size:.9em}.sub,.muted,.cap{color:var(--text-secondary)}.cap{font-size:.85em}
table.t{border-collapse:collapse;margin:.8em 0;font-size:.86em;width:100%}table.t th,table.t td{border-bottom:1px solid var(--rule);padding:4px 6px;text-align:left;vertical-align:top}
.state{color:var(--text-secondary)}.quote{background:var(--qbg);border-left:3px solid var(--text-secondary);padding:8px 14px;margin:1em 0}.qlab{font-size:.8em;color:var(--text-secondary);text-transform:uppercase;letter-spacing:.04em}
.posthoc{border:1px dashed var(--text-secondary);padding:6px 14px;margin:1em 0}.phl{font-size:.8em;color:var(--text-secondary);text-transform:uppercase;letter-spacing:.04em}
.named{border-left:3px solid var(--text-primary);padding:6px 14px;margin:1em 0}.howto{background:var(--qbg);padding:6px 16px;margin:1.2em 0}.explain{border-left:3px solid var(--series-1);background:var(--qbg);padding:4px 14px;margin:.8em 0 1em;font-size:.93em}
figure{margin:1.2em 0}figcaption{font-weight:600;font-size:.92em;margin-bottom:4px}
svg.fig{width:100%;height:auto;display:block}svg.sfig{width:170px;height:140px}
.grid{stroke:var(--grid);stroke-width:1}.zero{stroke:var(--text-secondary);stroke-width:1}.thr{stroke:var(--text-primary);stroke-width:1.2;stroke-dasharray:5 4}
.band{fill:var(--band)}.ci{stroke:var(--text-primary);stroke-width:2}.pt{fill:var(--text-primary);stroke:var(--surface);stroke-width:2}
.hit{fill:transparent}.hit:hover{fill:var(--band);fill-opacity:.5}
text{fill:var(--text-primary);font-size:11px}.tick{fill:var(--text-secondary);font-size:10px}.lab{font-size:11px}.gap{fill:var(--text-secondary);font-style:italic;font-size:10.5px;paint-order:stroke;stroke:var(--surface);stroke-width:4px;stroke-linejoin:round}.axl{fill:var(--text-secondary);font-size:11px}.smt2{font-weight:600}
.legend{display:flex;gap:16px;font-size:.85em;margin:4px 0}.sw{display:inline-block;width:12px;height:12px;border-radius:2px;margin-right:5px;vertical-align:-1px}
.smrow{display:flex;flex-wrap:wrap;gap:6px}.smt{font-size:.85em;color:var(--text-secondary);margin-top:6px}
details{margin:.4em 0;font-size:.9em}summary{cursor:pointer;color:var(--text-secondary)}
nav ol{columns:2;font-size:.92em}blockquote{margin:.5em 0;padding-left:1em;border-left:2px solid var(--rule)}
footer{margin-top:3em;font-size:.8em;color:var(--text-secondary);border-top:1px solid var(--rule);padding-top:.6em}
"""
    footer = (f'<footer>Provenance: build <code>{esc(a.build_sha)}</code> (build149.py); inputs SHA-256 in inputs.sha256 and §9; '
              f'frozen summaries umi-qc.md @ {UMI_MD_SHA}, call-qc.md @ {CALL_MD_SHA}; catalogue {CATALOGUE[0]} + {CATALOGUE[1]}; k_min {KMIN_SHA}; '
              f'versions.md @ {VERSIONS_SHA}; confirmation verdict @ {VERDICT_SHA}; T-key SHA-256 {TKEY_SHA256[:16]}…; {n_ok}/{len(ASSERTS)} build assertions hold. '
              'Deterministic: two builds from the same inputs are byte-identical.</footer>')
    doc = ('<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
           f'<title>Report (A): UMI-collapse and genotyping QC</title><style>{css}</style></head><body><div class="viz-root">'
           + "\n".join(H) + footer + "</div></body></html>\n")

    # ================================================================= markdown summary
    M = [f"# Report (A): QC of UMI collapse and genotyping, aggregate summary ({link_md('#159', 159)}, map #106)", "",
         "Aggregate numbers only; targets as T1…Tn. Built by `docs/research/report-a/build149.py` from the same inputs as the HTML report "
         f"(HPC `q149_report/out/report_A.html`, build `{a.build_sha}`). Design: #149. Descriptive: no pass bar, no verdict, no pick between v3 and v3-ub.", "",
         f"Quoted, not re-adjudicated: [confirmation verdict @ {VERDICT_SHA}]({GH}/blob/{VERDICT_SHA}/docs/research/confirmation-verdict.md) §1, rule 4: "
         "neither contender is confirmed; v3 stays provisional (pooled O/E 1.66); v3-ub passes calibration (O/E 0.63) but loses 11.2 % of gated tumour calls.", "",
         "## In short", "",
         "- The new UMI grouping (v2, shared by v3 and v3-ub) does not split molecules, and the short-read check finds almost no wrong merges.",
         "- Two UMI-layer flags. U3: some clusters hold both alleles, equally under v1 and v2, so grouping is not the cause. U6: more wide v2 clusters than chance, most likely single molecules with many UMI errors; unchecked in the three AML patients.",
         "- Two call-layer flags, both v1→v3: v3 turns many of v1's tumour MUT calls into WT (4/5), and removes calls from tumour and control cells at similar rates (3/5). v1 calls 1.7–4.2 times as many MUT cells as v3, and C2 finds no sign that the lost calls were real.",
         f"- v3→v3-ub is within every limit. It mostly turns calls into NA; {ub_wt_total} go to WT, all through the old p ≥ 0.9 rule.",
         "- k_min = 3. No SNV WT call from the old p ≥ 0.9 rule passes the test that replaces it.", "",
         "## Every main check (patients over the limit / patients with enough data)", "",
         f"Re-derived from the per-patient tables and asserted equal to [umi-qc.md @ {UMI_MD_SHA}]({GH}/blob/{UMI_MD_SHA}/docs/research/umi-qc.md) and "
         f"[call-qc.md @ {CALL_MD_SHA}]({GH}/blob/{CALL_MD_SHA}/docs/research/call-qc.md). Flag rule: over the limit in at least 2 patients, or in PALM14E. Readings are post hoc.", "",
         mdtable(["layer", "check (limit)", "comparison", "over limit / with data", "over limit in", "result", "post-hoc reading"], head_md), "",
         f"**Does v3-ub over-correct?** v3-ub moves {ub_wt_total} tumour MUT calls at clonal targets to WT ({ub_wt_where}), within the limit everywhere (0/5). "
         "Read counts are the same in v3 and v3-ub, so these come from the old p ≥ 0.9 WT rule, and none passes the het-exclusion test that replaces it. "
         f"Every other call v3-ub removes becomes NA: {na_rng[0]:.3f}–{na_rng[1]:.3f} of v3 tumour MUT calls at clonal targets, depending on the patient. "
         f"call-qc.md @ {CALL_MD_SHA} says no call moves to WT; that is wrong.", "",
         "## U3 reference arm (ticket 157, post hoc, v1 strict)", "",
         mdtable(["patient · class", "reading", "caveat"], [
             ["PALM07E · SNV", rd("PALM07_E", "SNV"), "reference not error-only across targets; U3 within the limit tells us nothing"],
             ["PALM21E · SNV", rd("PALM21_E", "SNV"), "reference not error-only across targets; no exclusion column"],
             ["PALM21E · indel", rd("PALM21_E", "indel") + " (T1)", f"sensitivity, T1 out of both arms: excess {t1.loo_excess_both:.3f} (reference only {t1.loo_excess:.3f})"]]), "",
         "## k_min and the het-exclusion survivors", "",
         f"k_min = 3 for SNVs and indels, quoted from [`docs/versions.md` §17 @ {VERSIONS_SHA}]({GH}/blob/{VERSIONS_SHA}/docs/versions.md) (α = 0.10 not met; reached through the floor; "
         "indel WT-call plateau at k = 5; D3–D5 disclosed). Survivors of the replaced p ≥ 0.9 clause, reported only:", "",
         mdtable([re.sub("&lt;", "<", h) for h in sv_head], [[re.sub(r"</?b>", "", str(x)) for x in r_] for r_ in sv_rows]), "",
         "## PALM14E deep dive", "",
         f"- v1 run pair: {int(rp.call_diff.sum())} call differences ({rp.call_diff.sum() / called * 100:.2f} % of called rows); cause = umi_tools hash seed. v2 identical across seeds.",
         f"- δ_noise, tumour MUT→WT: SNV {dn_c1['SNV']:.4f}, indel {dn_c1['indel']:.4f}.",
         f"- U5: v2 molecules per bundle {', '.join(f'{x:.2f}' for x in u5.v2_mol_per_bundle)} at {', '.join(f'{x:g}' for x in u5.frac)} of reads (not saturated).",
         "- No myeloid-restricted target, so no U3 reference, C6, C10 or MR-only C11/C12 strata.", "",
         "## Not enough data", "",
         f"{len(nev)} patient × main-check cells have too little data; the HTML §7 lists each with the count its minimum was checked on. "
         "Main reasons: PALM14E has no myeloid-restricted target; U2 is PALM-only; C6 needs ≥ 1,000 negative-control molecules at MR indels; "
         "PALM07E and PALM21E have no clonal target; no patient has ≥ 30 negative-control v3 MUT calls at clonal targets.", "",
         "## Provenance", "",
         f"- Build assertions: {n_ok}/{len(ASSERTS)} hold (list in the HTML §9 and `assertions.tsv`).",
         f"- Catalogue {CATALOGUE[0]} + {CATALOGUE[1]}; T-key SHA-256 `{TKEY_SHA256[:16]}…`; k_min {KMIN_SHA}.",
         "- Code: " + "; ".join(f"{a_} `{c}`" for a_, b, c in CODE) + ".",
         "- Inputs (HPC `q149_report/`, `inputs.sha256`): " + ", ".join(f"{k} `{sha[k][:12]}`" for k in sorted(keys)) + ".", ""]
    md = "\n".join(M)

    # ================================================================= privacy
    for name, text in (("HTML", doc), ("markdown", md)):
        bad = [g for g in genes if re.search(rf"(?<![A-Za-z0-9]){re.escape(g)}(?![A-Za-z0-9])", text)]
        check(f"{name}: no gene symbol from the T-key", not bad, f"{len(bad)} hits")
        check(f"{name}: no coordinate (chr…)", not re.search(r"chr[0-9XYM]", text, re.I))
        check(f"{name}: no barcode/UMI-like string", not re.search(r"[ACGT]{10,}", text))
        check(f"{name}: no absolute path", not re.search(r"/(beegfs|hpcnfs|home|scratch|Users)/", text))

    # ================================================================= write
    with open(f"{a.out}/inputs.sha256", "w") as fh:
        fh.write("".join(f"{sha[k]}  {keys[k]}  ({k})\n" for k in sorted(keys)))
    with open(f"{a.out}/assertions.tsv", "w") as fh:
        fh.write("assertion\tholds\tdetail\n" + "".join(f"{n}\t{ok}\t{d}\n" for n, ok, d in ASSERTS))
    n_bad = sum(not ok for _, ok, _ in ASSERTS)
    # Re-render the counts now that the privacy checks are in.
    n_ok = len(ASSERTS) - n_bad
    doc = re.sub(r"\d+/\d+ build assertions hold", f"{n_ok}/{len(ASSERTS)} build assertions hold", doc)
    doc = re.sub(r"Build assertions: \d+/\d+ hold", f"Build assertions: {n_ok}/{len(ASSERTS)} hold", doc)
    md = re.sub(r"Build assertions: \d+/\d+ hold", f"Build assertions: {n_ok}/{len(ASSERTS)} hold", md)
    # Plain words for the input tables' basis labels (quoted documents never contain this phrase).
    for k, v in (("U2 over-merge evaluable: True", "U2 over-merge check possible: yes"),
                 ("U2 over-merge evaluable: False", "U2 over-merge check possible: no")):
        doc, md = doc.replace(k, v), md.replace(k, v)
    with open(f"{a.out}/report_A.html", "w", encoding="utf-8") as fh:
        fh.write(doc)
    with open(f"{a.out}/report-a.md", "w", encoding="utf-8") as fh:
        fh.write(md)
    for n, ok, d in ASSERTS:
        if not ok:
            print(f"ASSERTION DOES NOT HOLD: {n} :: {d}", file=sys.stderr)
    print(f"assertions: {n_ok}/{len(ASSERTS)} hold; html {len(doc)} bytes; md {len(md)} bytes")
    sys.exit(1 if n_bad else 0)


def link_md(t, k):
    return f"[{t}]({GH}/issues/{k})"


if __name__ == "__main__":
    main()
