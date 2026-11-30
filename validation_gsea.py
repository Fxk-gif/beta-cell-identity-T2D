# -*- coding: utf-8 -*-
"""
Validation-cohort GSEA (GSE76894).

Companion to gsea.py (discovery cohort, GSE76895). The manuscript reports the
original (unadjusted) GSEA "run separately by cohort"; this script produces the
validation-cohort enrichment scores and permutation p-values for the same four
gene sets, so the cross-cohort comparison in Supplementary Table S1 is fully
reproducible.

Method (identical to gsea.py):
  - Per-gene log2 fold change = mean(T2D) - mean(ND) on the log2 expression
    matrix. This matches the discovery-cohort volcano_input.csv convention
    (verified: SLC2A2 discovery logFC = -1.418, validation = -2.002).
  - Genes ranked by log2FC descending.
  - Weighted running-sum enrichment score (|logFC| weighting), with the
    observed-set normalization weight held fixed across permutations.
  - Two-sided permutation p-value, 2000 permutations, seed = 42.

Inputs (via T2D_REPO_DATA or the repo data/ directory):
  - r3_inputs/GSE76894_expr.csv   : validation expression matrix (log2)
  - r3_inputs/GSE76894_groups.csv : sample -> T2D/ND labels
  - r3_inputs/tf_target_sets.csv  : curated TF target gene sets

Output:
  - r3_inputs/validation_gsea_results.csv
"""

import csv
import os
import numpy as np

import paths

base = paths.r3_inputs()


def load_expr(path):
    with open(path, encoding='utf-8-sig') as f:
        r = csv.reader(f)
        header = next(r)
        rows = {row[0]: np.array([float(x) for x in row[1:]]) for row in r}
    return header, rows


def load_groups(path):
    with open(path, encoding='utf-8-sig') as f:
        return {row['sample']: row['group'] for row in csv.DictReader(f)}


# ---- validation cohort: GSE76894 -----------------------------------------
header, expr = load_expr(os.path.join(base, 'GSE76894_expr.csv'))
groups = load_groups(os.path.join(base, 'GSE76894_groups.csv'))
samples = header[1:]
grp = np.array([1.0 if groups[s] == 'T2D' else 0.0 for s in samples])
t2d_mask = grp == 1
nd_mask = grp == 0

# per-gene log2FC = mean(T2D) - mean(ND)
fc = {}
for g, vals in expr.items():
    fc[g] = float(vals[t2d_mask].mean() - vals[nd_mask].mean())

# gene sets
sets = {}
with open(os.path.join(base, 'tf_target_sets.csv'), encoding='utf-8-sig') as f:
    for row in csv.DictReader(f):
        sets.setdefault(row['set'], []).append(row['gene'])

ranked = sorted(fc.items(), key=lambda x: -x[1])
N = len(ranked)


def compute_es(gene_set, ranked, fc, n_miss, nr):
    es = 0.0
    es_max = 0.0
    for g, lfc in ranked:
        if g in gene_set:
            es += abs(lfc) / nr
        else:
            es -= 1.0 / n_miss
        if abs(es) > abs(es_max):
            es_max = es
    return es_max


def gsea(geneset, n_perm=2000, seed=42):
    geneset = set(g for g in geneset if g in fc)
    if len(geneset) < 3:
        return None, None, None
    n_hits = len(geneset)
    n_miss = N - n_hits
    nr = sum(abs(fc[g]) for g in geneset)
    es_max = compute_es(geneset, ranked, fc, n_miss, nr)
    all_genes = list(fc.keys())
    rng = np.random.default_rng(seed)
    perm_es = np.empty(n_perm)
    for i in range(n_perm):
        sample = set(rng.choice(all_genes, size=n_hits, replace=False))
        perm_es[i] = compute_es(sample, ranked, fc, n_miss, nr)
    p = float(np.mean(np.abs(perm_es) >= abs(es_max)))
    return es_max, p, n_hits


print('=== Validation-cohort GSEA (GSE76894, original/unadjusted) ===')
print(f'samples: {len(samples)} (T2D={int(t2d_mask.sum())}, ND={int(nd_mask.sum())}); '
      f'ranked genes: {N}')
print(f'{"gene set":24s} {"ES":>9s} {"p":>8s} {"n_hits":>6s}')
results = []
for sname, genes in sets.items():
    es, p, n = gsea(genes)
    if es is None:
        print(f'{sname:24s}  <3 genes detected, skipped')
        continue
    present = [g for g in genes if g in fc]
    results.append((sname, es, p, n))
    print(f'{sname:24s} {es:+9.4f} {p:8.4f} {n:6d}   genes={", ".join(present)}')

with open(os.path.join(base, 'validation_gsea_results.csv'), 'w',
          newline='', encoding='utf-8') as f:
    w = csv.writer(f)
    w.writerow(['set', 'ES', 'p', 'n_hits'])
    w.writerows(results)
print('\nValidation GSEA results saved: validation_gsea_results.csv')
