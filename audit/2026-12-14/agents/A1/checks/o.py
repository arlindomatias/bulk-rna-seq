import pandas as pd, gzip
r='meta_analysis/'
gm=pd.read_csv(r+'results/gene_map.csv')
rat=gm[gm.species.str.startswith('Rattus')&gm.key.notna()]
want=set(zip(rat.gene_id,rat.key))
low={}
for f in ['Compara.104.protein_default.homologies.tsv.gz','Compara.104.ncrna_default.homologies.tsv.gz']:
    for ch in pd.read_csv(r+'cache/compara/mus_musculus/'+f,sep='\t',chunksize=300000,usecols=['gene_stable_id','species','homology_type','homology_gene_stable_id','homology_species','is_high_confidence']):
        c=ch[(ch.homology_species=='rattus_norvegicus')&(ch.homology_type=='ortholog_one2one')]
        for g,k,h in zip(c.homology_gene_stable_id,c.gene_stable_id,c.is_high_confidence):
            if (g,k) in want: low[(g,k)]=h
s=pd.Series(low)
print(s.value_counts(dropna=False))
m=pd.read_csv(r+'results/meta_random_effects.csv')
md=m[m.meta_deg]
lk={k for (g,k),h in low.items() if h==0}
print('meta DEGs with low-confidence rat ortholog:',md[md.key.isin(lk)].key_symbol.tolist(), 'NA symbol in meta DEGs', int(md.key_symbol.isna().sum()))
