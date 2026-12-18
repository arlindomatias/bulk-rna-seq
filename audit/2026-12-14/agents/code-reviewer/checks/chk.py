import pandas as pd, numpy as np, os, glob, re, datetime as dt
P=['bulk_rna_seq_tximport']+sorted(glob.glob('analysis_from_geo_data/*'))
for d in P:
    tt=pd.read_csv(d+'/results/top_table.csv')
    na=tt.pvalue.isna()
    r=tt.stat.abs().rank(ascending=False)
    print('==',d,'n',len(tt),'pNA',int(na.sum()),'pNA with stat',int((na&tt.stat.notna()).sum()),'of which top500 |stat|',int((na&(r<=500)).sum()),
          'padjNA',int(tt.padj.isna().sum()),'dup gene_id',int(tt.gene_id.duplicated().sum()),'stat ties',int(tt.stat.dropna().duplicated().sum()))
    sym=tt.SYMBOL.dropna().astype(str)
    bad=sym[sym.str.match(r'^(\d{1,2}-(Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)|(Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)-\d{1,2}|\d{5}|\d{4}-\d\d-\d\d.*|\d\.\d+E\+\d+)$')]
    print(' excel-mangled symbols',len(bad),list(bad[:8]), ' -1 suffix', int(sym.str.match(r'.*-1$').sum()))
    if 'log2FoldChange' in tt:
        s=tt.log2FoldChange.abs()
        print(' |lfc|>3',int((s>3).sum()))
    ed=pd.read_csv(d+'/results/edges_PPI.csv') if os.path.getsize(d+'/results/edges_PPI.csv')>3 else pd.DataFrame()
    if len(ed):
        key=ed[['from','to']].astype(str).apply(lambda x:'|'.join(sorted(x)),axis=1)
        print(' edges rows',len(ed),'unique pairs',key.nunique())
    s=pd.read_csv(d+'/results/enrichment_STRING_full.csv') if os.path.getsize(d+'/results/enrichment_STRING_full.csv')>3 else pd.DataFrame()
    if len(s): print(' STRING cats',s.category.value_counts().to_dict(), 'cols',list(s.columns))
    g=os.path.getmtime(d+'/results/enrichment_STRING_full.csv'); g0=os.path.getmtime(d+'/results/GSEA_GO_all_full.csv')
    stale=[os.path.basename(f) for f in glob.glob(d+'/plots/**/*.png',recursive=True) if os.path.getmtime(f)<os.path.getmtime(d+'/results/top_table.csv')-5]
    print(' plots older than top_table:',stale)
