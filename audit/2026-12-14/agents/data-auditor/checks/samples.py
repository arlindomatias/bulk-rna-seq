import pandas as pd,numpy as np,re
S='audit/2026-12-14/agents/data-auditor'
def geo(acc):
    out=[];cur=None
    for l in open(f'{S}/geo/{acc}_soft.txt',errors='replace'):
        l=l.rstrip('\n')
        if l.startswith('^SAMPLE'): cur={'gsm':l.split(' = ')[1],'ch':[]};out.append(cur)
        elif l.startswith('!Sample_title'):cur['title']=l.split(' = ',1)[1]
        elif l.startswith('!Sample_characteristics'):cur['ch'].append(l.split(' = ',1)[1])
    return pd.DataFrame([{'gsm':d['gsm'],'geo_title':d['title'],'geo_characteristics':'; '.join(d['ch'])} for d in out])
def stats(path,key=0):
    x=pd.read_csv(path); num=x.select_dtypes('number')
    return num
def lib(p,cols_drop=()):
    x=pd.read_csv(p,sep='\t' if p.endswith('tsv') else ',')
    num=x.select_dtypes('number').drop(columns=list(cols_drop),errors='ignore')
    return pd.DataFrame({'library_sum':num.sum().round(),'detected_gt0':(num>0).sum()})
def write(name,df,libs,key,used):
    df=df.copy(); df['used_in_model']=df[key].isin(used)
    df=df.merge(libs,left_on=key,right_index=True,how='left')
    df.to_csv(f'{S}/samples_{name}.tsv',sep='\t',index=False)
    print(name,len(df),int(df.used_in_model.sum()))
# GSE295281
s=pd.read_csv('raw_reads_processing/data/samples.tsv',sep='\t'); g=geo('GSE295281')
g['mouse_id']=g.geo_title.str.extract(r'(\d+)$').astype(int)
d=s[['run','condition','mouse_id','experiment']].merge(g,on='mouse_id')
l=lib('raw_reads_processing/results/counts_gene.tsv'); write('GSE295281',d,l,'run',set(d.run))
d[['run','condition','mouse_id','experiment','gsm','geo_title','geo_characteristics']].assign(used_in_model=True).merge(l,left_on='run',right_index=True).to_csv(f'{S}/samples_raw_reads_processing.tsv',sep='\t',index=False)
P='analysis_from_geo_data/'
g=geo('GSE178812'); cd=pd.read_csv(P+'GSE178812/data/colData.csv'); d=g.merge(cd[['GEO_ID','group','condition']],left_on='gsm',right_on='GEO_ID',how='left')
write('GSE178812',d,lib(P+'GSE178812/data/counts.csv'),'gsm',set(cd.GEO_ID))
g=geo('GSE236404'); cd=pd.read_csv(P+'GSE236404/data/colData.csv'); g['sample']=g.geo_title.str.replace('Vehicle','V')
d=g.merge(cd[['sample_id','group']],left_on='sample',right_on='sample_id',how='left')
x=pd.read_csv(P+'GSE236404/data/GSE236404_DOX_Normalized_Count-6-23-23.csv.gz').iloc[:,2:]
write('GSE236404',d,pd.DataFrame({'library_sum':x.sum().round(),'detected_gt0':(x>0).sum()}),'sample',set(cd.sample_id))
g=geo('GSE267844'); cd=pd.read_csv(P+'GSE267844/data/colData.csv'); g['sample']=g.geo_title.str.split(', ').str[1].str.replace('DTX-EDtreat','DTXtreat')
d=g.merge(cd[['sample_id','group']],left_on='sample',right_on='sample_id',how='left')
x=pd.read_excel(P+'GSE267844/data/GSE267844_2024-5-17_genes_fpkm_expression.xlsx'); x=x[[c for c in x if c.startswith('FPKM.')]].rename(columns=lambda c:c[5:])
write('GSE267844',d,pd.DataFrame({'library_sum':x.sum().round(),'detected_gt0':(x>0).sum()}),'sample',set(cd.sample_id))
g=geo('GSE325554'); names={f'GSM96083{98+i}' if i<2 else f'GSM96084{i-2:02d}':n for i,n in enumerate(['Ctrl1','Ctrl2','PTX1','PTX2','ABT1','ABT2','GCV1','GCV2'])}
g['sample']=g.gsm.map(names); cd=pd.read_csv(P+'GSE325554/data/colData.csv'); d=g.merge(cd[['sample_id','group']],left_on='sample',right_on='sample_id',how='left')
ps=pd.read_csv(P+'GSE325554/results/pseudobulk_summary.csv')
d=d.merge(ps[['sample','spots_selected','umi_selected','median_umi_per_spot']],on='sample',how='left')
n=pd.read_csv(P+'GSE325554/results/normalized_counts.csv').iloc[:,2:]
write('GSE325554',d,pd.DataFrame({'detected_gt0':(n>0).sum()}),'sample',set(cd.sample_id))
g=geo('GSE216146'); ps=pd.read_csv(P+'GSE216146/results/pseudobulk_summary.csv')
d=g.merge(ps[['GEO_ID','sample','batch','condition','cells_used','cells_excluded','umi_used']],left_on='gsm',right_on='GEO_ID',how='left')
x=pd.read_csv(P+'GSE216146/data/pseudobulk_counts.csv').iloc[:,2:]
write('GSE216146',d,pd.DataFrame({'library_sum':x.sum(),'detected_gt0':(x>0).sum()}),'sample',set(ps['sample']))
