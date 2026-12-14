import pandas as pd,numpy as np
from scipy import stats
S={'thalamus':['Tcf7l2','Shox2','Gbx2','Prkcd','Lef1','Slc17a6','Synpo2','Zic1'],
'habenula':['Pou4f1','Gpr151','Chrna3'],
'hypothalamus':['Hcrt','Pmch','Otp','Avp','Oxt','Nr5a1'],
'striatum':['Adora2a','Drd1','Six3','Foxp2','Rxrg','Gpr88'],
'meninges':['Col1a1','Col1a2','Fmod','Slc22a6','Slc6a13','Ogn','Aldh1a2','Dcn'],
'choroid':['Ttr','Folr1','Enpp2','Kl','Aqp1'],
'blood':['Hbb-bs','Hba-a1','Hba-a2','Hbb-bt','Alas2','Hbb','Hba1'],
'hippocampus':['Prox1','C1ql2','Dsp','Spink8','Fibcd1'],
'cortex':['Tbr1','Cux2','Rorb','Satb2']}
for p,f in [('analysis_from_geo_data/GSE325554','data'),('analysis_from_geo_data/GSE216146','data')]:
    cd=pd.read_csv(p+'/data/colData.csv')
    idc=[c for c in cd.columns if c in('sample_id','run','GEO_ID','sample')]
    t=pd.read_csv(p+'/results/top_table.csv')
    if f=='data':
        n=pd.read_csv(p+'/data/pseudobulk_counts.csv',index_col=0).select_dtypes('number')
        lib=n.sum(); n=np.log2(n/lib*1e6+1)
        if n.index[0].startswith('ENS'): n=n.join(t.set_index('gene_id').SYMBOL,how='inner').set_index('SYMBOL')
    else:
        n=pd.read_csv(p+'/results/'+f)
        gid=n.columns[0]
        if 'SYMBOL' not in n: n=n.merge(t[['gene_id','SYMBOL']],left_on=gid,right_on='gene_id',how='left')
        n=n.set_index('SYMBOL').select_dtypes('number')
        if 'log2' not in f: n=np.log2(n+1)
    n.index=n.index.astype(str)
    n=n[~n.index.duplicated()]
    up={i.upper():i for i in n.index}
    ids=None
    for c in idc:
        if set(cd[c].astype(str))>=set(n.columns): ids=c
    g=cd.set_index(ids).group.reindex(n.columns)
    ref=[x for x in ['Saline','VEH','PBS','NC','Ctrl'] if x in set(g)][0]
    z=n.sub(n.mean(axis=1),axis=0).div(n.std(axis=1).replace(0,np.nan),axis=0)
    print('####',p.split('/')[-1],'ref=',ref)
    for k,v in S.items():
        gs=[up[x.upper()] for x in v if x.upper() in up]
        if len(gs)<2: continue
        sc=z.loc[gs].mean()
        a=sc[g==ref];b=sc[g!=ref]
        sep = a.min()>b.max() or b.min()>a.max()
        d=n.loc[gs].loc[:,g!=ref].mean(axis=1)-n.loc[gs].loc[:,g==ref].mean(axis=1)
        print(f"{k:12s} n={len(gs)} score ref {a.mean():+.2f} trt {b.mean():+.2f} welch p={stats.ttest_ind(a,b,equal_var=False).pvalue:.3g} MWU p={stats.mannwhitneyu(a,b).pvalue:.3g} separated={sep} median log2FC={d.median():+.2f}")
