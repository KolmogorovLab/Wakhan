#!/usr/bin/env python3

"""
Builds the default Wakhan cancer genes BED files (src/annotations/cancer_genes_<ref>.bed)
from a curated gene list and a reference gene annotation.

Genes are matched by Ensembl gene ID (taken from the GRCh38 GENCODE annotation), with
a fallback to gene symbol, so that renamed genes are found in older annotations.
Immunoglobulin / T-cell receptor loci and UGT1A are represented by a single interval
spanning the locus gene cluster.

Annotations used for the shipped files:
  GRCh38: https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.basic.annotation.gtf.gz
  GRCh37: https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/GRCh37_mapping/gencode.v46lift37.basic.annotation.gtf.gz
  CHM13:  https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/annotation/chm13v2.0_GENCODEv35_CAT_Liftoff.vep.gff3.gz

Usage:
  build_cancer_genes.py <cancer_genes.tsv> <grch38.gtf.gz> <target annotation gtf/gff3(.gz)> <out.bed>

The gene list TSV needs columns 'original_symbol' and 'Gene_symbol' (header line).
Output: chr, start (1-based), end, gene name; chr1-22, X, Y only.
"""

import sys
import csv
import gzip
import re

PRIMARY_CHROMS = ['chr' + str(i) for i in range(1, 23)] + ['chrX', 'chrY']
CHROM_ORDER = {c: i for i, c in enumerate(PRIMARY_CHROMS)}

#locus name -> (member name prefix, member biotype prefix, anchor genes in order of preference)
LOCI = {'IGH': ('IGH', 'IG_', ('IGHM',)),
        'IGK': ('IGK', 'IG_', ('IGKC',)),
        'IGL': ('IGL', 'IG_', ('IGLC1', 'IGLC2')),
        'TRA': ('TRA', 'TR_', ('TRAC',)),
        'TRB': ('TRB', 'TR_', ('TRBC1', 'TRBC2', 'TRBV1')),
        'TRD': ('TRD', 'TR_', ('TRDC',)),
        'TRG': ('TRG', 'TR_', ('TRGC1', 'TRGC2')),
        'UGT1A': ('UGT1A', 'protein_coding', ('UGT1A1',))}
LOCUS_MAX_GAP = 300000


def _open(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def parse_genes(path):
    """
    Returns list of dicts (chr, start, end, name, ens, biotype) for primary
    chromosomes; Liftoff extra paralog copies are skipped.
    """
    genes = []
    for line in _open(path):
        if line.startswith('#'):
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'gene' or f[0] not in CHROM_ORDER:
            continue
        attrs = f[8]
        if '=' in attrs.split(';')[0]: #GFF3
            a = dict(kv.split('=', 1) for kv in attrs.split(';') if '=' in kv)
            if a.get('extra_paralog') == 'True':
                continue
            ens = a.get('source_gene', a.get('gene_id', ''))
            name = a.get('gene_name', a.get('Name', ''))
            biotype = a.get('biotype', a.get('gene_type', a.get('gene_biotype', '')))
        else: #GTF
            a = dict(re.findall(r'(\S+) "([^"]*)"', attrs))
            ens = a.get('gene_id', '')
            name = a.get('gene_name', '')
            biotype = a.get('gene_type', '')
        if '_PAR_Y' in ens:
            continue
        genes.append({'chr': f[0], 'start': int(f[3]), 'end': int(f[4]), 'name': name,
                      'ens': ens.split('.')[0], 'biotype': biotype})
    return genes


def locus_interval(genes, by_name, prefix, biotype, anchors):
    """
    Interval spanning genes of the locus, grown from the anchor gene while gaps are < LOCUS_MAX_GAP
    """
    anchors = [x for x in anchors if x in by_name]
    if not anchors:
        return None
    a = by_name[anchors[0]][0]
    members = [g for g in genes if g['chr'] == a['chr'] and g['name'].startswith(prefix)
               and g['biotype'].startswith(biotype)]
    lo, hi = a['start'], a['end']
    changed = True
    while changed:
        changed = False
        for g in members:
            if g['start'] < hi + LOCUS_MAX_GAP and g['end'] > lo - LOCUS_MAX_GAP and (g['start'] < lo or g['end'] > hi):
                lo, hi = min(lo, g['start']), max(hi, g['end'])
                changed = True
    return a['chr'], lo, hi


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    list_path, ref38_path, target_path, out_path = sys.argv[1:]

    ref38_ids = {}
    for g in parse_genes(ref38_path):
        ref38_ids.setdefault(g['name'], g['ens'])

    genes = parse_genes(target_path)
    by_name, by_ens = {}, {}
    for g in genes:
        by_name.setdefault(g['name'], []).append(g)
        by_ens.setdefault(g['ens'], []).append(g)

    out, missing = [], []
    with open(list_path) as f:
        for row in csv.DictReader(f, delimiter='\t'):
            symbol = row['Gene_symbol'] or row['original_symbol']
            if symbol in LOCI:
                interval = locus_interval(genes, by_name, *LOCI[symbol])
                if interval is None:
                    missing.append(symbol)
                else:
                    out.append((*interval, symbol))
                continue

            hits = []
            for name in (symbol, row['original_symbol']):
                if name in ref38_ids:
                    hits = by_ens.get(ref38_ids[name], [])
                if not hits:
                    hits = by_name.get(name, [])
                if hits:
                    break
            if not hits:
                missing.append(symbol)
                continue
            #PAR genes: keep chrX copy
            hits = sorted(hits, key=lambda g: (g['chr'] == 'chrY', CHROM_ORDER[g['chr']], g['start']))
            out.append((hits[0]['chr'], hits[0]['start'], hits[0]['end'], symbol))

    out.sort(key=lambda x: (CHROM_ORDER[x[0]], x[1], x[3]))
    with open(out_path, 'w') as f:
        for o in out:
            f.write('\t'.join(map(str, o)) + '\n')

    print(f'{out_path}: {len(out)} genes written, {len(missing)} not found: {", ".join(missing)}', file=sys.stderr)


if __name__ == '__main__':
    main()
