import pandas as pd,numpy as np,gzip,os
D=os.environ['DATA']+'/GSE216146/'
c=pd.read_csv(D+'GSE216146_cell_metadata.tsv.gz',sep='\t',index_col=0)
print([x for x in c.columns])
with gzip.open(D+'GSE216146_expression_matrix.mtx.gz','rt') as f:
    n=0
    l=f.readline();print(l.strip()); n=1
    while l.startswith('%'): l=f.readline(); n+=1
    print('dims',l.strip())
t=pd.read_csv(D+'GSE216146_expression_matrix.mtx.gz',sep=' ',skiprows=n,header=None,names=['i','j','x'],dtype={'i':'int32','j':'int32','x':'float32'})
print('integer',bool((t.x==t.x.round()).all()),'max',t.x.max())
s=np.bincount(t.i-1,weights=t.x,minlength=len(c)); g=np.bincount(t.i-1,minlength=len(c))
c['sum']=s;c['ng']=g
print(c[['sum','total_counts','initial_size','ng','n_genes_by_counts','pct_mt']].head(10).to_string())
print('ratio sum/total_counts',(c['sum']/c.total_counts).describe().round(3).to_dict()); print('sum/initial',(c['sum']/c.initial_size).describe().round(3).to_dict())
print('genes equal frac',(c.ng==c.n_genes_by_counts).mean())
G=pd.read_csv(D+'GSE216146_genes.tsv.gz',sep='\t').iloc[:,0]
print('genes',len(G),'-1 suffix',G.str.endswith('-1').sum(), list(G[G.str.endswith('-1')])[:8], 'dates', G.str.fullmatch(r'\d{5}|\d+-[A-Z][a-z]{2}').sum(), 'mt', G.str.startswith('mt-').sum(), 'Septin',G.str.match('(Sept|Septin|March)').sum())
