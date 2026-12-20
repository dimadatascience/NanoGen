#!/usr/bin/env python3
"""Ticket 79 mocks (copy of q65 summarize.py, sample regex generalised): aggregate trace.txt of each probe run.
Usage: python summarize.py <probe dir>. Prints aggregates only (no barcodes)."""
import csv, glob, os, re, sys

UNITS = {"B": 1 / 2**20, "KB": 1 / 1024, "MB": 1, "GB": 1024, "TB": 2**20}


def mb(s):
    m = re.match(r"([\d.]+)\s*([KMGT]?B)", s or "")
    return float(m.group(1)) * UNITS[m.group(2)] if m else float("nan")


def sec(s):
    if not s or s == "-":
        return float("nan")
    t = 0.0
    for v, u in re.findall(r"([\d.]+)\s*(ms|d|h|m|s)", s):
        t += float(v) * {"ms": 1e-3, "s": 1, "m": 60, "h": 3600, "d": 86400}[u]
    return t


def cell_of(run, h):
    d = glob.glob(os.path.join(run, "work", h[:2], h[3:] + "*"))
    if not d:
        return None
    txt = open(os.path.join(d[0], ".command.sh")).read()
    m = re.search(r"--cell_barcode\s+(\S+)", txt)
    return m.group(1) if m else None


probe = sys.argv[1]
print("run\tprocess\tn\tfailed_or_retried\tmax_rss_MB\tmax_wall_s\tsum_wall_h\tmean_cpu_pct\tmax_reads_cell\twall_s_deepest\trss_MB_deepest")
for run in sorted(glob.glob(os.path.join(probe, "runs", "*"))):
    name = os.path.basename(run)
    sample = re.sub(r"^(v3|proto)_|_mock$", "", name)
    counts = {}
    for line in open(os.path.join(probe, "mock", sample, "cb_counts.tsv")):
        c, n = line.split("\t")
        counts[c] = int(n)
    tr = os.path.join(run, "trace.txt")
    if not os.path.exists(tr):
        print(f"{name}\tNO TRACE")
        continue
    rows = list(csv.DictReader(open(tr), delimiter="\t"))
    by = {}
    for r in rows:
        p = r["process"].split(":")[-1]
        by.setdefault(p, []).append(r)
    for p in ["SPLIT_BAM", "CONSENSUS", "COLLAPSE", "GENOTYPING"]:
        rs = by.get(p, [])
        ok = [r for r in rs if r["status"] == "COMPLETED"]
        bad = sum(1 for r in rs if r["status"] != "COMPLETED" or int(r.get("attempt") or 1) > 1)
        if not ok:
            print(f"{name}\t{p}\t0\t{bad}")
            continue
        rss = [mb(r["peak_rss"]) for r in ok]
        wall = [sec(r["realtime"]) for r in ok]
        cpu = [float(r["%cpu"].rstrip("%")) for r in ok if r["%cpu"] not in ("", "-")]
        extra = "\t\t\t"
        if p == "CONSENSUS":
            pts = []
            for r, w, m in zip(ok, wall, rss):
                c = cell_of(run, r["hash"])
                if c is not None:
                    pts.append((counts.get(c, 0), w, m))
            if pts:
                deep = max(pts)
                extra = f"\t{deep[0]}\t{deep[1]:.0f}\t{deep[2]:.0f}"
                with open(os.path.join(run, "consensus_reads_vs_cost.tsv"), "w") as f:
                    f.write("reads\twall_s\trss_MB\n")
                    for t in sorted(pts):
                        f.write("%d\t%.1f\t%.1f\n" % t)
        print(f"{name}\t{p}\t{len(ok)}\t{bad}\t{max(rss):.0f}\t{max(wall):.0f}\t{sum(wall)/3600:.2f}\t{sum(cpu)/max(len(cpu),1):.0f}{extra}")
