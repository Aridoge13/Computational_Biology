#!/usr/bin/env python3
"""Compare observed-phenotype top-fraction selection with random subsets."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

def metrics(G):
    p=np.nanmean(G,axis=0)/2; het=2*p*(1-p); total=0.; pairs=0
    for col in G.T:
        x=col[np.isfinite(col)]
        if len(x)>1: total+=np.abs(x[:,None]-x[None,:]).sum()/2; pairs+=len(x)*(len(x)-1)/2
    return {'mean_expected_heterozygosity':float(np.nanmean(het)), 'mean_pairwise_dosage_distance':float(total/pairs) if pairs else np.nan}
p=argparse.ArgumentParser(description=__doc__); p.add_argument('--genotypes',required=True); p.add_argument('--phenotypes',required=True); p.add_argument('--trait',required=True); p.add_argument('--selection-fraction',type=float,default=.1); p.add_argument('--repeats',type=int,default=500); p.add_argument('--seed',type=int,default=42); p.add_argument('--outdir',required=True); a=p.parse_args()
if not 0<a.selection_fraction<1: raise ValueError('selection-fraction must be between 0 and 1')
g=pd.read_csv(a.genotypes,sep='\t'); ph=pd.read_csv(a.phenotypes,sep='\t');
if a.trait not in ph: raise ValueError('Trait not found in phenotype table')
d=ph[['sample_id',a.trait]].merge(g,on='sample_id',how='inner',validate='one_to_one'); d[a.trait]=pd.to_numeric(d[a.trait],errors='coerce'); d=d.dropna(subset=[a.trait])
if len(d)<10: raise ValueError('Need at least 10 samples with phenotype values')
cols=[c for c in g if c!='sample_id']; G=d[cols].apply(pd.to_numeric,errors='coerce').to_numpy(float); G=np.where(np.isnan(G),np.nanmean(G,axis=0),G); y=d[a.trait].to_numpy(float)
n=max(2,int(np.floor(len(y)*a.selection_fraction))); n=min(n,len(y)-1); chosen=np.argsort(y)[-n:]; rng=np.random.default_rng(a.seed)
base=metrics(G); tm=metrics(G[chosen]); response=float(y[chosen].mean()-y.mean()); rr=[]
for i in range(a.repeats):
    idx=rng.choice(len(y),size=n,replace=False); rr.append({'repeat':i+1,'mean_trait_selected':y[idx].mean(),'trait_response':y[idx].mean()-y.mean(),**metrics(G[idx])})
rd=pd.DataFrame(rr); summary=pd.DataFrame([{'strategy':'baseline','n_selected':len(y),'mean_trait':y.mean(),**base},{'strategy':'trait_top_fraction','n_selected':n,'mean_trait':y[chosen].mean(),'trait_response':response,**tm},{'strategy':'random_selection_mean','n_selected':n,'mean_trait':rd.mean_trait_selected.mean(),'trait_response':rd.trait_response.mean(),'mean_expected_heterozygosity':rd.mean_expected_heterozygosity.mean(),'mean_pairwise_dosage_distance':rd.mean_pairwise_dosage_distance.mean()}])
out=Path(a.outdir); out.mkdir(parents=True,exist_ok=True); summary.to_csv(out/'selection_diversity_summary.tsv',sep='\t',index=False); rd.to_csv(out/'random_selection_repeats.tsv',sep='\t',index=False); pd.DataFrame({'sample_id':d.sample_id.iloc[chosen],'trait_value':y[chosen]}).to_csv(out/'trait_selected_samples.tsv',sep='\t',index=False)
print(f'Outputs written to {out}. This uses observed phenotype, not breeding values; family structure is not modelled.')
