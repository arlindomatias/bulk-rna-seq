import pandas as pd, numpy as np, glob, os
P={'GSE295281':'bulk_rna_seq_tximport'}
for a in ['GSE178812','GSE236404','GSE267844','GSE325554','GSE216146']: P[a]='analysis_from_geo_data/'+a
for a,p in P.items():
    t=pd.read_csv(p+'/results/top_table.csv'); s=pd.read_csv(p+'/results/de_summary.tsv',sep='\t').iloc[0]
    import glob as g; nf=[x for x in g.glob(p+'/results/*.csv') if 'normalized' in x or 'expression' in x or 'log' in x]; n=pd.read_csv(nf[0]) if nf else t; print(' matrix file',nf)
    col,cut=s.deg_criterion,s.deg_cutoff
    d=t[(t[col]<cut)&(t.log2FoldChange.abs()>s.lfc_cutoff)]
    srt=t.sort_values(['padj','pvalue'],na_position='last',kind='stable')
    print('==',a,'n',len(t),s.genes_tested,'up/down',(d.log2FoldChange>0).sum(),(d.log2FoldChange<0).sum(),'vs',s.deg_up,s.deg_down,'padj_only',(t.padj<0.05).sum(),s.padj_only)
    print(' cols',list(t.columns))
    print(' NA:',{c:int(t[c].isna().sum()) for c in t.columns if t[c].isna().any()},' dup gene_id',t.gene_id.duplicated().sum(),'dup SYMBOL',t.SYMBOL.dropna().duplicated().sum(),'dup label',t.label.duplicated().sum())
    print(' sorted padj,p:', np.array_equal(srt.gene_id.values,t.gene_id.values), 'norm rows',len(n),'same ids',set(n.gene_id)==set(t.gene_id), 'norm cols',len(n.columns)-2)
    for f in glob.glob(p+'/results/*.csv'):
        if 'GSEA' in f or 'PPI' in f or 'STRING' in f:
            x=pd.read_csv(f); idc=[c for c in ('ID','term','SYMBOL') if c in x.columns]
            print('  ',os.path.basename(f),x.shape,'dup',x.duplicated(([idc[0]] if 'edges' not in f else ['from','to'])+(['ONTOLOGY'] if 'ONTOLOGY' in x else [])).sum() if idc else x.duplicated().sum(), 'padj>0.05:', int((x['p.adjust']>0.05).sum()) if 'p.adjust' in x else '-')
