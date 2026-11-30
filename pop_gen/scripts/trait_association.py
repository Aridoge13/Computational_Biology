#!/usr/bin/env python3
"""Exploratory quantitative trait association: OLS genotype effect + covariates/PCs."""
import argparse
from pathlib import Path
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
p=argparse.ArgumentParser(description=__doc__)
for x in ['genotypes','variants','phenotypes','trait','out']: p.add_argument('--'+x, required=True)
p.add_argument('--covariates', nargs='*', default=[]); p.add_argument('--pcs', default=None)
a=p.parse_args(); g=pd.read_csv(a.genotypes,sep='\t'); ph=pd.read_csv(a.phenotypes,sep='\t'); var=pd.read_csv(a.variants,sep='\t')
if 'sample_id' not in g or 'sample_id' not in ph: raise ValueError('Both tables need sample_id.')
if a.trait not in ph: raise ValueError(f'Trait {a.trait} not found.')
if not set(a.covariates).issubset(ph.columns): raise ValueError('One or more covariates missing from phenotype table.')
d=ph[['sample_id',a.trait]+a.covariates].copy(); pc_cols=[]
if a.pcs:
    pcs=pd.read_csv(a.pcs,sep='\t'); pc_cols=[c for c in pcs if c.startswith('PC')]; d=d.merge(pcs,on='sample_id',how='inner',validate='one_to_one')
d=d.merge(g,on='sample_id',how='inner',validate='one_to_one'); d[a.trait]=pd.to_numeric(d[a.trait],errors='coerce'); d=d.dropna(subset=[a.trait])
if len(d)<10: raise ValueError('Fewer than 10 overlapping phenotype samples.')
cov=a.covariates+pc_cols; C=pd.get_dummies(d[cov],drop_first=True,dtype=float) if cov else pd.DataFrame(index=d.index)
C=sm.add_constant(C.apply(pd.to_numeric,errors='coerce').fillna(0),has_constant='add')
rows=[]
for vid in [c for c in g.columns if c!='sample_id']:
    x=pd.to_numeric(d[vid],errors='coerce'); valid=x.notna()
    if valid.sum()<10 or x[valid].nunique()<2: continue
    design=C.loc[valid].copy(); design['genotype']=x[valid].astype(float)
    try:
        fit=sm.OLS(d.loc[valid,a.trait].astype(float),design.astype(float)).fit()
        rows.append([vid,int(valid.sum()),fit.params['genotype'],fit.bse['genotype'],fit.tvalues['genotype'],fit.pvalues['genotype']])
    except (ValueError,ArithmeticError): continue
if not rows: raise ValueError('No variants could be tested.')
r=pd.DataFrame(rows,columns=['variant_id','n_samples','beta','standard_error','t_statistic','p_value'])
r['p_adjusted_BH']=multipletests(r.p_value,method='fdr_bh')[1]
r=r.merge(var,on='variant_id',how='left').sort_values('p_value'); out=Path(a.out); out.parent.mkdir(parents=True,exist_ok=True); r.to_csv(out,sep='\t',index=False)
print(f'Tested {len(r)} variants across {len(d)} samples. OLS scan; genomic relatedness is not modelled.')
