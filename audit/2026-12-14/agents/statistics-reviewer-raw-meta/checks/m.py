import pandas as pd, numpy as np
m=pd.read_csv('results/meta_random_effects.csv'); g=m[m.meta_deg]
print(len(m), len(g), (m.padj<.05).sum())
print(g.k.value_counts(), "\ntau2=0 frac all", (m.tau2==0).mean(), "meta deg", (g.tau2==0).mean())
for k,s in m.groupby('k'): print(k,len(s),'tau0 %.3f'%(s.tau2==0).mean(),'z p<.05 %.3f'%(s.pvalue<.05).mean(),'knha p<.05 %.3f'%(s.pvalue_knha<.05).mean(), 'metadeg',s.meta_deg.sum(), 'padj',(s.padj<.05).sum(), 'medI2', s.I2.median())
ds=['GSE295281','GSE178812','GSE236404','GSE267844','GSE325554']
# inverse-variance weights under fitted tau2
w=pd.DataFrame({d:1/(m['lfcSE_'+d]**2+m.tau2) for d in ds}); w=w.div(w.sum(1),axis=0)
m['maxw']=w.max(1); m['domin']=w.idxmax(axis=1)
g=m[m.meta_deg]
print("max weight quantiles", g.maxw.quantile([0,.25,.5,.75,1]).round(2).tolist())
print(">=0.5 weight:", (g.maxw>=.5).sum(), ">=0.7:", (g.maxw>=.7).sum()); print(g.domin.value_counts())
print("loo not robust", ((g.loo_max_pvalue>=.05)|g.loo_sign_flip.astype(bool)).sum())
# single study carries: single-study |lfc|
print(g[['key_symbol','k','estimate','se','pvalue','padj','pvalue_knha','I2','maxw','domin','loo_max_pvalue','deg_in']].to_string())
# GSE295281 influence
print("meta DEG incl 295281", g.datasets.str.contains('GSE295281').sum())
print("DE-null-only datasets share", [ (d, int(g.datasets.str.contains(d).sum())) for d in ds])
med={d: m['lfcSE_'+d].median() for d in ds}; print(med)
print({d: m['log2FC_'+d].abs().median() for d in ds})
print({d: (w[d][m.k==5]).median() for d in ds})
# pairwise corr of lfc
L=m[['log2FC_'+d for d in ds]]; print(L.corr('spearman').round(3))
