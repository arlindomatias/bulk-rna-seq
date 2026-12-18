import pandas as pd,numpy as np
R='meta_analysis/results/'
a=pd.read_csv(R+'all_degs.csv');g=pd.read_csv(R+'gene_map.csv');m=pd.read_csv(R+'meta_random_effects.csv');o=pd.read_csv(R+'pairwise_overlap.csv')
print(a.columns.tolist());print(g.columns.tolist());print(m.columns.tolist())
print('rows',len(a),'genes',a.SYMBOL.str.upper().nunique(),'keys+nokey',a.key.nunique()+a.key.isna().sum(),'nokey',a.key.isna().sum(),'noentrez',a.ENTREZID.isna().sum(),'noens',a.ENSEMBL.isna().sum())
print(a.dataset.value_counts())
k=a.dropna(subset=['key']).drop_duplicates(['key','dataset'])
c=k.groupby('key').dataset.nunique();print('>1',(c>1).sum(),c.value_counts().to_dict())
s=k[k.key.isin(c[c>1].index)].groupby('key').direction.nunique();print('same',(s==1).sum(),'opp',(s>1).sum())
g2=g.dropna(subset=['key']);n=g2.groupby('key').dataset.nunique();print('keys in all5',(n==5).sum())
print(g.groupby('dataset').apply(lambda d:(len(d),d.key.notna().sum())))
kc=[c for c in m.columns if c in('k','n_datasets')][0]
print('meta',len(m),m[kc].value_counts().sort_index().to_dict())
padj=[c for c in m.columns if c=='padj'][0];ef=[c for c in m.columns if c in('log2FC','log2FoldChange','pooled_log2FC','estimate','beta')]
print(ef)
ef=ef[0]
d=m[(m.padj<.05)&(m[ef].abs()>.5)];print('metaDEG',len(d),(d[ef]>0).sum(),(d[ef]<0).sum(),'padj05',(m.padj<.05).sum())
print('degin0',d.deg_in.isna().sum(),'samesign',(d.n_same_sign==d[kc]).sum(),'I2>50',(d.I2>50).sum())
rob=(d.loo_max_pvalue<.05)&(~d.loo_sign_flip.astype(bool));print('loo',rob.sum(),'of k>=3',(rob&(d[kc]>=3)).sum(),(d[kc]>=3).sum(),'knha',(d.pvalue_knha<.05).sum())
for ds in a.dataset.unique():
    col=[c for c in m.columns if ds in c and c.startswith('log2')]
    if col: print(ds,d[col[0]].notna().sum())
print('mouse only',None)
print(o.to_string())
