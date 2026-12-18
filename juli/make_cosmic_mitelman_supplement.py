#!/usr/bin/env python3
"""
Add current gene symbols and Mitelman fusion pairs of clinically relevant genes to the COSMIC
fusion export used by JuLI.

juli_annotate fills the Cosmic column only when both genes of a call are part of the same
"Translocation Name" in the COSMIC file, and juli_filter only keeps calls with a Cosmic
annotation. COSMIC V76 lacks fusions of several clinically relevant genes (e.g. EGFR, FGFR2,
MET, NUTM1, RELA, DNAJB1), so JuLI can not report them.

JuLI takes the gene names of a call from the refGene file, so a COSMIC fusion is only found when
its gene symbols are the ones in refGene. COSMIC V76 uses some old symbols (e.g. MLLT4, now AFDN),
and hg38 refGene has renamed genes (e.g. SEPT9 is SEPTIN9).

This script keeps all COSMIC rows and adds:

1. A copy of each COSMIC row whose genes have other spellings in the refGene files, with the
   symbols in "Translocation Name" replaced and all other columns kept (one copy per combination).
2. One row per Mitelman pair where at least one gene is in the gene list, the pair is not already
   part of a COSMIC fusion (including the copies) and not excluded. Pairs that Mitelman lists in
   both orientations are added in one orientation (see one_orientation):

  Translocation Name  GENE5{Mitelman}:r.?_GENE3{Mitelman}:r.?
  Primary site        Mitelman  (shown as Mitelman(1) in the Cosmic column of JuLI)

Gene symbols are written as they are in the refGene files used by JuLI (case-insensitive
lookup, e.g. C11ORF95 -> C11orf95). When a symbol differs between refGene files (e.g. SEPT14 in
hg19 and SEPTIN14 in hg38, matched through the RefSeq accession), a row is written for each
spelling. Old symbols that are in none of the refGene files are translated with the alias file
(e.g. MLLT4 -> AFDN, WHSC1L1 -> NSD3). Mitelman pairs with a gene still missing are skipped and
listed on stderr.

The Mitelman pairs come from Mitelman_fusiondb.RData of FuSeq_WES (also used by fuseq_wes):
  Rscript -e "load('Mitelman_fusiondb.RData');
      write.table(unique(Mitelman_fusiondb[,c('ucsc5','ucsc3')]), 'mitelman_fusion_pairs.tsv',
                  sep='\\t', quote=FALSE, row.names=FALSE, col.names=FALSE)"

Usage:
  python3 make_cosmic_mitelman_supplement.py \\
      --cosmic CosmicFusionExport_V76.tsv \\
      --mitelman mitelman_fusion_pairs.tsv \\
      --genes mitelman_supplement_genes.txt \\
      --exclude mitelman_supplement_exclude.tsv \\
      --aliases gene_aliases.tsv \\
      --ref-genes refGene_hg19.txt refGene_hg38.txt \\
      --out CosmicFusionExport_V76.GMS560_Mitelman.tsv
"""

import argparse
import csv
import itertools
import re
import sys
from collections import Counter

GENE_TOKEN = re.compile(r"(?:^|_)([^_{}]+)\{")


def read_ref_gene_symbols(ref_genes_files, aliases):
    """
    Upper-case symbol -> set of spellings in the refGene files (gene name in column 13).
    The spellings of a symbol also include the symbols that its RefSeq accessions (column 2) have in
    the other refGene files, e.g. SEPT14 in hg19 and SEPTIN14 in hg38. An alias (old -> new symbol)
    gets the spellings of the new symbol.
    """
    accessions = {}
    for ref_genes_file in ref_genes_files:
        with open(ref_genes_file) as f:
            for line in f:
                columns = line.rstrip("\n").split("\t")
                if len(columns) < 13 or not columns[4].isdigit():
                    continue
                accessions.setdefault(columns[1].split(".")[0], set()).add(columns[12])
    symbols = {}
    for genes in accessions.values():
        for gene in genes:
            symbols.setdefault(gene.upper(), set()).update(genes)
    for old, new in aliases:
        if new.upper() in symbols:
            symbols.setdefault(old.upper(), set()).update(symbols[new.upper()])
    return symbols


def read_list(file_name):
    with open(file_name) as f:
        return [line.rstrip("\n").split("\t") for line in f if line.strip() and not line.startswith("#")]


def split_token(token):
    """
    Prefix and gene symbol of a gene token in a translocation name. A few tokens carry a prefix:
    "o" for inserted sequence (oACTB) or the end of an unseparated position (2229+2522ALK).
    """
    match = re.match(r"^([0-9+\-?*]*(?:o(?=[A-Z0-9]))?)(.*)$", token)
    return match.group(1), match.group(2)


def renamed_translocation_names(name, symbols):
    """Translocation names with the gene symbols replaced by their other spellings in the refGene files."""
    tokens = list(GENE_TOKEN.finditer(name))
    options = []
    for token in tokens:
        prefix, gene = split_token(token.group(1))
        spellings = symbols.get(gene.upper(), set()) or {gene}
        options.append(sorted(prefix + spelling for spelling in spellings))
    names = set()
    for combination in itertools.product(*options):
        new_name = name
        for token, replacement in reversed(list(zip(tokens, combination))):
            new_name = new_name[: token.start(1)] + replacement + new_name[token.end(1):]
        if new_name != name:
            names.add(new_name)
    return sorted(names)


def cosmic_alias_lines(cosmic_lines, name_column, symbols):
    """Copies of COSMIC lines with renamed gene symbols in the translocation name column."""
    lines = []
    for line in cosmic_lines:
        columns = line.rstrip("\n").split("\t")
        if len(columns) <= name_column or columns[name_column] == "":
            continue
        for new_name in renamed_translocation_names(columns[name_column], symbols):
            lines.append("\t".join(columns[:name_column] + [new_name] + columns[name_column + 1:]) + "\n")
    return lines


def in_cosmic(gene5, gene3, translocation_names):
    """Same test as JuLI annofusion: both genes occur (as substrings) in one translocation name."""
    return any(gene5 in name and gene3 in name for name in translocation_names)


def one_orientation(mitelman_pairs):
    """
    Keep one orientation of pairs that Mitelman lists in both. annofusion takes the most common 5' gene
    of the matching COSMIC rows, so with both orientations present it falls back to the alphabetically
    first gene. The orientation kept is the one where the 5' gene is most often 5' and the 3' gene most
    often 3' across all Mitelman pairs, e.g. FGFR2-BICC1 rather than BICC1-FGFR2. Ties keep both.
    """
    five_prime = Counter(gene5.upper() for gene5, gene3 in mitelman_pairs)
    three_prime = Counter(gene3.upper() for gene5, gene3 in mitelman_pairs)
    pairs = {(gene5.upper(), gene3.upper()) for gene5, gene3 in mitelman_pairs}
    kept = []
    for gene5, gene3 in mitelman_pairs:
        u5, u3 = gene5.upper(), gene3.upper()
        if (u3, u5) in pairs:
            score = five_prime[u5] + three_prime[u3]
            reverse_score = five_prime[u3] + three_prime[u5]
            if score < reverse_score:
                continue
        kept.append((gene5, gene3))
    return kept


def supplement_rows(cosmic_header, translocation_names, mitelman_pairs, genes, excluded, symbols):
    genes = {gene.upper() for gene in genes}
    excluded = {frozenset((a.upper(), b.upper())) for a, b in excluded}
    rows = []
    missing = set()
    for gene5, gene3 in one_orientation(mitelman_pairs):
        u5, u3 = gene5.upper(), gene3.upper()
        if u5 == u3 or not (u5 in genes or u3 in genes) or frozenset((u5, u3)) in excluded:
            continue
        if u5 not in symbols or u3 not in symbols:
            missing.update(g for g in (gene5, gene3) if g.upper() not in symbols)
            continue
        for symbol5, symbol3 in itertools.product(sorted(symbols[u5]), sorted(symbols[u3])):
            if in_cosmic(symbol5, symbol3, translocation_names):
                continue
            row = {column: "" for column in cosmic_header}
            row["id_sample"] = "Mitelman"
            row["Sample name"] = "Mitelman"
            row["Primary site"] = "Mitelman"
            row["Translocation Name"] = f"{symbol5}{{Mitelman}}:r.?_{symbol3}{{Mitelman}}:r.?"
            rows.append(row)
    unique_rows = list({row["Translocation Name"]: row for row in rows}.values())
    return unique_rows, sorted(missing)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cosmic", required=True)
    parser.add_argument("--mitelman", required=True)
    parser.add_argument("--genes", required=True)
    parser.add_argument("--exclude", required=True)
    parser.add_argument("--aliases", required=True)
    parser.add_argument("--ref-genes", required=True, nargs="+")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    with open(args.cosmic, newline="") as f:
        cosmic_text = f.read()
    cosmic_lines = cosmic_text.splitlines(keepends=True)
    cosmic_header = cosmic_lines[0].rstrip("\n").split("\t")
    name_column = cosmic_header.index("Translocation Name")
    symbols = read_ref_gene_symbols(args.ref_genes, [pair[:2] for pair in read_list(args.aliases)])

    alias_lines = cosmic_alias_lines(cosmic_lines[1:], name_column, symbols)
    translocation_names = {
        line.rstrip("\n").split("\t")[name_column] for line in cosmic_lines[1:] + alias_lines
    } - {""}

    rows, missing = supplement_rows(
        cosmic_header,
        translocation_names,
        [pair[:2] for pair in read_list(args.mitelman)],
        [gene[0] for gene in read_list(args.genes)],
        [pair[:2] for pair in read_list(args.exclude)],
        symbols,
    )

    # The COSMIC rows are copied byte for byte, the renamed copies and Mitelman rows are appended
    with open(args.out, "w", newline="") as f:
        f.write(cosmic_text if cosmic_text.endswith("\n") else cosmic_text + "\n")
        f.writelines(alias_lines)
        writer = csv.DictWriter(f, fieldnames=cosmic_header, delimiter="\t", lineterminator="\n")
        writer.writerows(rows)

    print(f"{len(cosmic_lines) - 1} COSMIC rows, {len(alias_lines)} copies with renamed genes, "
          f"{len(rows)} Mitelman rows", file=sys.stderr)
    if missing:
        print(f"Skipped Mitelman pairs with genes missing from the refGene files: {' '.join(missing)}", file=sys.stderr)


if __name__ == "__main__":
    main()
