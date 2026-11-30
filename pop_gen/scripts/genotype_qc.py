#!/usr/bin/env python3
"""Filter dosage genotypes, write QC metrics, mean-impute and compute PCA."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--genotypes', required=True); p.add_argument('--variants', required=True)
p.add_argument('--outdir', required=True); p.add_argument('--sample-missingness', type=float, default=.10)
p.add_argument('--variant-missingness', type=float, default=.05); p.add_argument('--maf', type=float, default=.01)
p.add_argument('--pcs', type=int, default=10)
a = p.parse_args(); out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
df = pd.read_csv(a.genotypes, sep='\t', na_values=['', 'NA', 'NaN', 'nan'])
if 'sample_id' not in df or df.sample_id.duplicated().any(): raise ValueError('Require unique sample_id column.')
G = df.drop(columns='sample_id').apply(pd.to_numeric, errors='coerce')
if G.empty: raise ValueError('No genotype columns.')
if (G.notna() & ~G.isin([0,1,2])).any().any(): raise ValueError('Dosage values must be 0, 1, 2 or missing.')
sm = G.isna().mean(axis=1); keep_s = sm <= a.sample_missingness
G = G.loc[keep_s].copy(); ids = df.loc[keep_s, 'sample_id'].reset_index(drop=True)
vm = G.isna().mean(axis=0); mean = G.mean(axis=0); af = mean / 2; maf = np.minimum(af, 1-af)
keep_v = (vm <= a.variant_missingness) & mean.notna() & (maf >= a.maf)
metrics = pd.DataFrame({'variant_id':vm.index, 'missingness':vm.values, 'alt_allele_frequency':af.values, 'maf':maf.values, 'kept':keep_v.values})
metrics.to_csv(out/'genotype_qc_metrics.tsv', sep='\t', index=False)
G = G.loc[:, keep_v].fillna(G.loc[:, keep_v].mean(axis=0))
G.insert(0, 'sample_id', ids.values); G.to_csv(out/'genotypes_filtered.tsv', sep='\t', index=False)
v = pd.read_csv(a.variants, sep='\t'); req={'variant_id','chrom','pos','ref','alt'}
if not req.issubset(v.columns): raise ValueError(f'variants table must contain {sorted(req)}')
v[v.variant_id.isin(G.columns.drop('sample_id'))].to_csv(out/'variants_filtered.tsv', sep='\t', index=False)
X = StandardScaler().fit_transform(G.drop(columns='sample_id').to_numpy(float)); X = np.nan_to_num(X)
n = min(a.pcs, X.shape[0]-1, X.shape[1])
if n > 0:
    pc = PCA(n_components=n, random_state=42).fit_transform(X)
    pcdf = pd.DataFrame(pc, columns=[f'PC{i+1}' for i in range(n)]); pcdf.insert(0,'sample_id',G.sample_id)
    pcdf.to_csv(out/'genotype_pcs.tsv', sep='\t', index=False)
print(f'Retained {len(G)} samples and {G.shape[1]-1} variants; output: {out}')
