import pandas as pd,re,glob,os,yaml
R='.'
def rd(f,**k):
    try: return pd.read_csv(f,**k)
    except Exception as e: return pd.DataFrame()
P={'bulk_rna_seq_tximport':'ACT','analysis_from_geo_data/GSE178812':'CHEM','analysis_from_geo_data/GSE236404':'DOX','analysis_from_geo_data/GSE267844':'DTX','analysis_from_geo_data/GSE325554':'PTX','analysis_from_geo_data/GSE216146':'CIS'}
for p in P:
    d=f'{R}/{p}/results/'
    cfg=yaml.safe_load(open(f'{R}/{p}/config.yaml'))
    tt=rd(d+'top_table.csv')
    fb=not (tt.padj<0.05).any(); col='pvalue' if fb else 'padj'; cut=0.01 if fb else 0.05
    deg=tt[(tt[col]<cut)&(tt.log2FoldChange.abs()>0.5)]
    go=rd(d+'GSEA_GO_all_full.csv'); kg=rd(d+'GSEA_KEGG_full.csv'); n=rd(d+'nodes_PPI.csv'); e=rd(d+'edges_PPI.csv'); s=rd(d+'enrichment_STRING_full.csv')
    print('=====',p)
    print(dict(tested=len(tt),deg=len(deg),up=int((deg.log2FoldChange>0).sum()),down=int((deg.log2FoldChange<0).sum()),padj05=int((tt.padj<.05).sum()),minpadj=float(tt.padj.min()),p01=int((tt.pvalue<.01).sum()),p01_exp=round(.01*len(tt)),pNA=int(tt.pvalue.isna().sum())))
    for nm,g in (('GO',go),('KEGG',kg)):
        g=g[g['p.adjust']<.05]
        print(nm,len(g),int((g.NES>0).sum()),int((g.NES<0).sum()))
    print('STRING nodes',len(n),'edges',len(e),'linked',len(set(e['from'])|set(e['to'])) if len(e) else 0,'enr_terms_sig', int((s.fdr<.05).sum()) if len(s) else 0, 'enr rows',len(s))
    if len(go):
        for o,g in go[go['p.adjust']<.05].groupby('ONTOLOGY'): pass
    print(open(d+'de_summary.tsv').read().strip())
    pv=sorted(glob.glob(f'{R}/{p}/plots/pathview/*.pathview.png')+glob.glob(f'{R}/{p}/plots/*.pathview.png'))
    top3=list(kg.sort_values('p.adjust').ID.head(3)) if len(kg) else []
    print('pathview',[os.path.basename(x).split('.')[0] for x in pv],'top3 KEGG by padj',top3, 'padj', list(kg.sort_values('p.adjust')['p.adjust'].head(5)))
