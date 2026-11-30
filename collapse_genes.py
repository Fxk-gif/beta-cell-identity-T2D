# -*- coding: utf-8 -*-
"""
Collapse microarray probes to gene symbols (highest mean-expression probe wins).

Note on genes absent from the collapsed matrix (GPL570 / HGU133 Plus 2.0):
a few curated identity/factor genes do not survive collapsing for legitimate
platform reasons and are therefore not testable at the bulk level:

  - MAFA: no probe is annotated to "MAFA" in the GPL570 symbol table; its
    historical probe 218224_at is annotated as PNMA1 (sequence-homology
    ambiguity), so the MAFA signal collapses to PNMA1 rather than MAFA.
  - KCNJ11 (probe 231740_at) and UCN3 (probe 1552676_at): these probes exist
    in the annotation table but are absent from the RMA-normalized probe
    matrix (filtered during preprocessing), so the genes are not detected.

This is a platform/annotation limitation, not an analysis bug; these genes are
reported as "not examined at the bulk level" in the manuscript. It explains why
the alias-deduplicated, probe-filtered gene-set sizes are 7 / 11 / 13 / 17
rather than the full curated set sizes.
"""
import csv, os, sys
import paths
from collections import defaultdict

BASE = paths.geo_processed()
ANN = os.path.join(BASE, 'gpl570_probe2symbol.csv')

# read annotations: probe_id -> gene_symbol (keep non-empty SYMBOL)
probe2sym = {}
with open(ANN, encoding='utf-8') as f:
    r = csv.DictReader(f)
    cols = r.fieldnames
    # hgu133plus2SYMBOL toTable: probe_id, symbol
    pcol = 'probe_id' if 'probe_id' in cols else cols[0]
    scol = 'symbol' if 'symbol' in cols else cols[-1]
    for row in r:
        pid = (row.get(pcol) or '').strip()
        sym = (row.get(scol) or '').strip()
        if pid and sym and sym not in ('', 'NA', '---'):
            probe2sym[pid] = sym
print('annotated probes:', len(probe2sym))

def collapse(gse):
    src = os.path.join(BASE, f'{gse}_expr_probe.csv')
    out_expr = os.path.join(BASE, f'{gse}_expr_gene.csv')
    if not os.path.exists(src):
        print(gse, 'missing', src); return
    with open(src, encoding='utf-8') as f:
        rd = csv.reader(f)
        header = next(rd)
        samples = header[1:]
        best = {}  # gene -> (row, mean_expr)
        n_total = n_mapped = 0
        for row in rd:
            n_total += 1
            pid = row[0]
            sym = probe2sym.get(pid)
            if not sym:
                continue
            n_mapped += 1
            vals = [float(x) for x in row[1:]]
            mean_v = sum(vals) / len(vals)
            if sym not in best or mean_v > best[sym][1]:
                best[sym] = (row, mean_v)
    genes = sorted(best.keys())
    with open(out_expr, 'w', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        w.writerow(['Gene.Symbol'] + samples)
        for g in genes:
            w.writerow([g] + best[g][0][1:])
    print(f'{gse}: {n_total} probes -> {n_mapped} mapped -> {len(genes)} unique genes -> {out_expr}')

for gse in ['GSE76894', 'GSE76895']:
    collapse(gse)
print('DONE')
