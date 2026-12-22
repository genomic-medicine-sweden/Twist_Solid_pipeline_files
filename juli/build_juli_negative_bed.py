#!/usr/bin/env python3
"""
Build a JuLI TargetBed that covers all genes, minus the on-target regions of genes that are not fusion drivers.

JuLI only calls breaks with enough soft-clipped reads, and both breaks of a call must lie in the TargetBed.
Run time grows with the number of candidate breaks, most of them in on-target regions of non-driver genes.
JuLI only reports breaks inside genes, so intergenic regions are left out as well.

Kept: refGene transcript spans (+ gene_pad) and driver genes (+ driver_pad).
Removed: design intervals that do not overlap a driver gene.
Core genes (+ driver_pad) are always kept whole.
Drivers: genes in the JuLI COSMIC fusion export (incl. Mitelman pairs) plus the core genes.
Output: BED (chr-prefixed, 0-based, merged) and a short summary.
"""
import argparse
import bisect
import collections
import csv
import re
import sys

CORE = """ABL1 AGK ALK ATIC BCR BICC1 BRAF CARS CCDC6 CD74 CLTC DNAJB1 EGFR EML4 ERG ETV4 ETV5 ETV6 EZR FGFR1
FGFR2 FGFR3 GOPC HIP1 KIAA1549 KIF5B LMNA MET MSH2 MYB NCOA4 NOTCH2 NPM1 NTRK1 NTRK2 NTRK3 NUTM1 PAX8 PRKAR1A
RAF1 RANBP2 RELA RET ROS1 RSPO2 SDC4 SLC34A2 SND1 STRN TACC3 TFE3 TFG TMPRSS2 TPM3 TPM4 TPR YAP1""".split()
# Current symbols of core genes whose name in CORE is an older one
CORE_ALIASES = {"CARS": "CARS1"}
MAIN = [f"chr{x}" for x in list(range(1, 23)) + ["X", "Y"]]


def norm(c):
    return c[3:] if c.startswith("chr") else c


def merge(iv):
    """dict chr -> list of [start, end) -> dict chr -> sorted, merged list"""
    out = {}
    for c, lst in iv.items():
        m = []
        for s, e in sorted(lst):
            if e <= s:
                continue
            if m and s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        out[c] = m
    return out


def union(*ivs):
    acc = collections.defaultdict(list)
    for iv in ivs:
        for c, lst in iv.items():
            acc[c].extend(lst)
    return merge(acc)


def subtract(base, rem):
    out = {}
    for c, lst in base.items():
        r = rem.get(c, [])
        res, j = [], 0
        for s, e in lst:
            cur = s
            while j < len(r) and r[j][1] <= cur:
                j += 1
            k = j
            while k < len(r) and r[k][0] < e:
                if r[k][0] > cur:
                    res.append([cur, r[k][0]])
                cur = max(cur, r[k][1])
                k += 1
            if cur < e:
                res.append([cur, e])
        out[c] = res
    return out


def size(iv):
    return sum(e - s for lst in iv.values() for s, e in lst)


def overlaps(iv, starts, c, s, e):
    k = bisect.bisect_right(starts.get(c, []), e - 1) - 1
    return k >= 0 and iv[c][k][1] > s


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--refgene", required=True, help="UCSC refGene table (as used by JuLI)")
    p.add_argument("--design", required=True, help="design BED; on-target regions of non-driver genes are removed")
    p.add_argument("--cosmic", required=True, help="JuLI COSMIC fusion export (Translocation Name column)")
    p.add_argument("--fai", required=True, help="reference .fai, for chromosome lengths")
    p.add_argument("--gene-pad", type=int, default=1000)
    p.add_argument("--driver-pad", type=int, default=10000)
    p.add_argument("--out", required=True, help="output BED")
    a = p.parse_args()

    chrom_len = {}
    with open(a.fai) as fh:
        for line in fh:
            f = line.split("\t")
            if f[0] in MAIN or "chr" + f[0] in MAIN:
                chrom_len[norm(f[0])] = int(f[1])

    tx = collections.defaultdict(list)  # gene -> [(chr, start, end)]
    with open(a.refgene) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 13 or not f[4].isdigit():
                continue
            c = norm(f[2])
            if c in chrom_len:
                tx[f[12]].append((c, int(f[4]), int(f[5])))

    cosmic = set()
    with open(a.cosmic) as fh:
        r = csv.DictReader(fh, delimiter="\t")
        col = [x for x in r.fieldnames if "Translocation" in x][0]
        for row in r:
            cosmic.update(re.findall(r"([A-Za-z0-9.-]+)\{", row[col] or ""))
    core = {CORE_ALIASES.get(g, g) if g not in tx else g for g in CORE}
    missing = sorted(core - set(tx))
    if missing:
        sys.exit(f"core genes not in refGene: {', '.join(missing)}")
    drivers = (cosmic | core) & set(tx)

    def gene_iv(genes, pad):
        iv = collections.defaultdict(list)
        for g in genes:
            for c, s, e in tx[g]:
                iv[c].append([max(0, s - pad), min(chrom_len[c], e + pad)])
        return merge(iv)

    all_genes = gene_iv(tx, a.gene_pad)
    driver_iv = gene_iv(drivers, 0)
    driver_starts = {c: [x[0] for x in lst] for c, lst in driver_iv.items()}
    driver_pad = gene_iv(drivers, a.driver_pad)
    core_pad = gene_iv(core, a.driver_pad)

    design = collections.defaultdict(list)
    with open(a.design) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) >= 3 and f[1].isdigit() and norm(f[0]) in chrom_len:
                design[norm(f[0])].append([int(f[1]), int(f[2])])
    # merged design intervals that do not overlap a driver gene
    removed = {c: [[s, e] for s, e in lst if not overlaps(driver_iv, driver_starts, c, s, e)]
               for c, lst in merge(design).items()}

    keep = union(all_genes, driver_pad)
    final = union(subtract(keep, removed), core_pad)

    with open(a.out, "w") as out:
        for c in sorted(final, key=lambda x: MAIN.index("chr" + x)):
            for s, e in final[c]:
                out.write(f"chr{c}\t{s}\t{e}\n")

    genome = sum(chrom_len.values())
    print(f"bed: {a.out}")
    print(f"kept: {size(final) / 1e6:.0f} Mb ({100 * size(final) / genome:.1f}% of genome), "
          f"{sum(len(v) for v in final.values())} intervals")
    print(f"genes + drivers before removal: {size(keep) / 1e6:.0f} Mb")
    print(f"drivers: {len(drivers)} genes ({len(core)} core)")
    print(f"removed on-target non-driver: {size(removed) / 1e6:.2f} Mb")


if __name__ == "__main__":
    main()
