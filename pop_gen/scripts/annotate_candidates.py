#!/usr/bin/env python3
"""Annotate adjusted-p-value hits by overlap with provided gene intervals."""
import argparse
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser(description=__doc__); p.add_argument('--association',required=True); p.add_argument('--genes',required=True); p.add_argument('--p-threshold',type=float,default=.05); p.add_argument('--out',required=True); a=p.parse_args()
r=pd.read_csv(a.association,sep='\t'); g=pd.read_csv(a.genes,sep='\t')
if not {'variant_id','chrom','pos','p_adjusted_BH'}.issubset(r): raise ValueError('Association columns missing.')
if not {'chrom','start','end','gene_id'}.issubset(g): raise ValueError('Gene interval columns missing.')
out=[]
for _,v in r[r.p_adjusted_BH<=a.p_threshold].iterrows():
    hits=g[(g.chrom.astype(str)==str(v.chrom))&(g.start<=v.pos)&(g.end>=v.pos)]
    if hits.empty: out.append({**v.to_dict(),'gene_id':'','gene_name':'','annotation':'no supplied gene interval overlap'})
    else:
        for _,gene in hits.iterrows(): out.append({**v.to_dict(),'gene_id':gene.gene_id,'gene_name':gene.get('gene_name',''),'annotation':'overlaps supplied gene interval'})
pth=Path(a.out); pth.parent.mkdir(parents=True,exist_ok=True); pd.DataFrame(out).to_csv(pth,sep='\t',index=False)
print(f'Annotated {len(out)} hit-interval rows: {pth}')
