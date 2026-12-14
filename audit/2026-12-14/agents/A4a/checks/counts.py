import pandas as pd,glob,sys
for p in ['bulk_rna_seq_tximport']+sorted(glob.glob('analysis_from_geo_data/GSE*')):
    t=pd.read_csv(p+'/results/top_table.csv'); s=pd.read_csv(p+'/results/de_summary.tsv',sep='\t').iloc[0]
    col,cut=s.deg_criterion,s.deg_cutoff
    sig=t[col]<cut; lf='log2FoldChange_shrunk' if 'log2FoldChange_shrunk' in t else 'log2FoldChange'
    x=t[sig]
    print(p,'MA coloured up/down:',(x.log2FoldChange>0).sum(),(x.log2FoldChange<=0).sum(),'| DEG up/down:',s.deg_up,s.deg_down,
      '| coloured with plotted |lfc|<=0.5:',(x[lf].abs()<=0.5).sum(),'| plotted |lfc|>3 (dropped from view by ylim):',(t[lf].abs()>3).sum(),'| padj NA:',t.padj.isna().sum())
    for k,f in [('GO','GSEA_GO_all_full.csv'),('KEGG','GSEA_KEGG_full.csv')]:
        g=pd.read_csv(p+'/results/'+f)
        if k=='GO':
            for o,h in g.groupby('ONTOLOGY'):
                top=h.sort_values('p.adjust').head(10)
                print('   ridge',o,'top10 NES>0:',(top.NES>0).sum(),'/ NES<0:',(top.NES<0).sum(),'| ontology total +/-:',(h.NES>0).sum(),(h.NES<0).sum())
        else:
            top=g.sort_values('p.adjust').head(10); print('   KEGG top10 +/-:',(top.NES>0).sum(),(top.NES<0).sum(),'total',(g.NES>0).sum(),(g.NES<0).sum())
