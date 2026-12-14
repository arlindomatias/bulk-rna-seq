import pandas as pd, numpy as np
from scipy import stats
m=pd.read_csv('meta_analysis/results/meta_random_effects.csv')
ds=['GSE295281','GSE178812','GSE236404','GSE267844','GSE325554']
Y=m[['log2FC_'+d for d in ds]].values; S=m[['lfcSE_'+d for d in ds]].values
def meta(Y,S,method='REML'):
    ok=~np.isnan(Y); k=ok.sum(1); v=np.where(ok,S**2,np.inf); y=np.where(ok,Y,0)
    w=1/v; mu=(w*y).sum(1)/w.sum(1); Q=(w*(y-mu[:,None])**2).sum(1)
    t=np.maximum(0,(Q-(k-1))/(w.sum(1)-(w**2).sum(1)/w.sum(1)))
    if method=='FE': t=t*0
    if method=='REML':
        for it in range(200):
            W=1/(v+t[:,None]); sw=W.sum(1); mu=(W*y).sum(1)/sw; r=y-mu[:,None]
            sw2=(W**2).sum(1); sw3=(W**3).sum(1)
            score=-0.5*(sw-sw2/sw)+0.5*((W*r)**2).sum(1)
            info=0.5*(sw2-2*sw3/sw+(sw2/sw)**2)
            step=score/info; t=np.maximum(0,t+0.5*step)
    W=1/(v+t[:,None]); sw=W.sum(1); mu=(W*y).sum(1)/sw; se=np.sqrt(1/sw)
    q=(W*(y-mu[:,None])**2).sum(1)/(k-1)
    return dict(mu=mu,se=se,t=t,p=2*stats.norm.sf(abs(mu/se)),
                p_hk=2*stats.t.sf(abs(mu)/(se*np.sqrt(q)),k-1), p_mhk=2*stats.t.sf(abs(mu)/(se*np.sqrt(np.maximum(1,q))),k-1),k=k,W=W/sw[:,None])
def bh(p):
    n=len(p); o=np.argsort(p); q=p[o]*n/np.arange(1,n+1); q=np.minimum.accumulate(q[::-1])[::-1]; out=np.empty(n); out[o]=np.minimum(q,1); return out
def summ(r,key='p'):
    q=bh(r[key]); deg=(q<.05)&(abs(r['mu'])>.5); return (q<.05).sum(), deg.sum(), deg
r=meta(Y,S)
print("check vs metafor: max|mu diff|",np.abs(r['mu']-m.estimate).max(),"p logdiff q99",np.quantile(np.abs(np.log10(r['p'])-np.log10(m.pvalue)),.99))
for meth in ['REML','DL','FE']:
    x=meta(Y,S,meth)
    for key in ['p','p_hk','p_mhk']:
        a,b,_=summ(x,key); print(meth,key,"padj<.05",a,"metaDEG",b)
# null: permute (y,se) pairs across genes within each dataset (keeps missingness, breaks cross-study matching)
rng=np.random.default_rng(1); res=[]
for it in range(20):
    Yp,Sp=Y.copy(),S.copy()
    for j in range(5):
        i=np.where(~np.isnan(Y[:,j]))[0]; p=rng.permutation(i); Yp[i,j]=Y[p,j]; Sp[i,j]=S[p,j]
    x=meta(Yp,Sp); a,b,_=summ(x); res.append((a,b,(x['p']<.05).mean()))
res=np.array(res); print("PERMUTED genes: padj<.05 mean",res[:,0].mean(),"metaDEG mean",res[:,1].mean(),"range",res[:,1].min(),res[:,1].max(),"frac p<.05",res[:,2].mean(),"observed frac p<.05",(r['p']<.05).mean())
# sign-consistency among genes with k=5
k5=r['k']==5; sg=np.sign(np.nan_to_num(Y[k5]))
allsame=(abs(sg.sum(1))==5).mean(); frac=[(np.sign(Y[k5,j])>0).mean() for j in range(5)]
exp=np.prod(frac)+np.prod([1-f for f in frac]); print("k=5 all same sign obs",allsame,"expected indep",exp)
# calibration under a true null with observed SEs
for tau in [0,0.1]:
    Yn=np.where(np.isnan(Y),np.nan,rng.normal(0,np.sqrt(S**2+tau**2)))
    x=meta(Yn,S)
    for k in [2,3,5]:
        s=x['k']==k; print("sim tau",tau,"k",k,"type I z",(x['p'][s]<.05).mean().round(3),"HK",(x['p_hk'][s]<.05).mean().round(3),"z at 0.001",(x['p'][s]<.001).mean().round(4))
# meta DEG driven by one study
_,_,deg=summ(r); W=r['W']; print("metaDEG",deg.sum(),"weight>=.5",(W.max(1)[deg]>=.5).sum(),"295281 dominant",(W.argmax(1)[deg]==0).sum())
# without GSE295281
Y2=Y[:,1:];S2=S[:,1:];s=(~np.isnan(Y2)).sum(1)>=2; x=meta(Y2[s],S2[s]); a,b,_=summ(x); print("without 295281: genes",s.sum(),"padj",a,"metaDEG",b)
x=meta(Y[:,:2],S[:,:2]) if False else None
L=m[['log2FC_'+d for d in ds]]; print(L.corr('spearman').round(3).to_string()); print(L.corr().round(3).to_string())
Z=pd.DataFrame(Y/S,columns=ds); print("sd of z per dataset",Z.std().round(2).to_dict()); print("frac |z|>1.96",{d:round(float((abs(Z[d].dropna())>1.96).mean()),3) for d in ds})

res=[]
for it in range(50):
    Yp,Sp=Y.copy(),S.copy()
    for j in range(5):
        i=np.where(~np.isnan(Y[:,j]))[0]
        o=i[np.argsort(S[i,j])]
        for b in np.array_split(o,50):
            p=rng.permutation(b); Yp[b,j]=Y[p,j]; Sp[b,j]=S[p,j]
    x=meta(Yp,Sp); a,b,_=summ(x); res.append((a,b))
res=np.array(res); print("SE-STRATIFIED permutation: padj<.05 mean",res[:,0].mean(),"metaDEG mean",res[:,1].mean(),"range",res[:,1].min(),res[:,1].max())
import re
sym=m.key_symbol.fillna('')
tech=sym.str.match(r'^(Rp[sl]\d|Mrp[sl]|mt-|Nduf|Cox\d|Uqcr|Atp5|Sdh)')
print("tech genes",tech.sum())
print("spearman 178-236 all",round(L.iloc[:,[1,2]].corr('spearman').iloc[0,1],3),"without RP/OXPHOS",round(L[~tech].iloc[:,[1,2]].corr('spearman').iloc[0,1],3),"tech only",round(L[tech].iloc[:,[1,2]].corr('spearman').iloc[0,1],3))

print("=== per k, stratified perm (100)")
_,_,od=summ(r); obs_p=bh(r['p'])<.05
acc=[]; accp=[]
for it in range(100):
    Yp,Sp=Y.copy(),S.copy()
    for j in range(5):
        i=np.where(~np.isnan(Y[:,j]))[0]; o=i[np.argsort(S[i,j])]
        for b in np.array_split(o,50):
            p=rng.permutation(b); Yp[b,j]=Y[p,j]; Sp[b,j]=S[p,j]
    x=meta(Yp,Sp); a,b,d=summ(x); acc.append([d[x['k']==k].sum() for k in [2,3,4,5]]); accp.append([(bh(x['p'])<.05)[x['k']==k].sum() for k in [2,3,4,5]])
acc=np.array(acc); accp=np.array(accp)
print("obs metaDEG by k",[int(od[r['k']==k].sum()) for k in [2,3,4,5]],"null mean",acc.mean(0).round(1),"null total",acc.sum(1).mean(),"P(null>=obs)",(acc.sum(1)>=od.sum()).mean())
print("obs padj by k",[int(obs_p[r['k']==k].sum()) for k in [2,3,4,5]],"null mean",accp.mean(0).round(1),"total",accp.sum(1).mean(),accp.sum(1).max())
for tr in ['GSE236404','GSE267844']:
    pass
# per-dataset: normal p from lfc/SE vs reported p
from scipy import stats
P={'GSE295281':'bulk_rna_seq_tximport','GSE178812':'analysis_from_geo_data/GSE178812','GSE236404':'analysis_from_geo_data/GSE236404','GSE267844':'analysis_from_geo_data/GSE267844','GSE325554':'analysis_from_geo_data/GSE325554'}
for d,p in P.items():
    t=pd.read_csv(p+'/results/top_table.csv'); t=t.dropna(subset=['pvalue','lfcSE']); pz=2*stats.norm.sf(abs(t.log2FoldChange/t.lfcSE))
    print(d,"n p<.001 reported",(t.pvalue<.001).sum(),"normal z",(pz<.001).sum(),"median baseMean",round(t.baseMean.median(),1))
    if d=='GSE267844': print("  FPKM mean<5 fraction",(t.baseMean<5).mean().round(3),"<10",(t.baseMean<10).mean().round(3))

print("=== add 216146 / dox only / 236404+267844 t-adjusted")
from scipy import stats
t=pd.read_csv('analysis_from_geo_data/GSE216146/results/top_table.csv').dropna(subset=['pvalue','lfcSE'])
gm=pd.read_csv('meta_analysis/results/gene_map.csv')
sym=gm[(gm.species=='Mus musculus')&gm.key.notna()].drop_duplicates('SYMBOL').set_index('SYMBOL').key
t['key']=t.gene_id.map(sym); t=t.dropna(subset=['key']).drop_duplicates('key').set_index('key')
Y6=np.column_stack([Y,t.log2FoldChange.reindex(m.key).values]); S6=np.column_stack([S,t.lfcSE.reindex(m.key).values])
x=meta(Y6,S6); a,b,d=summ(x); print("with 216146 (keys already in meta): padj",a,"metaDEG",b,"kept of 29",(d&od).sum())
# limma SE inflated so that normal z reproduces the moderated-t p-value
S2=S.copy()
for j,p in [(2,'GSE236404'),(3,'GSE267844')]:
    tt=pd.read_csv(f'analysis_from_geo_data/{p}/results/top_table.csv')
    g=gm[(gm.dataset==p)&gm.key.notna()].set_index('key').gene_id
    tt=tt.set_index('gene_id'); z=stats.norm.isf(tt.pvalue/2); adj=(tt.log2FoldChange.abs()/z)
    new=adj.reindex(g.reindex(m.key).values).values
    S2[:,j]=np.where(~np.isnan(S[:,j]),new,np.nan)
    print(p,"median SE inflation",np.nanmedian(S2[:,j]/S[:,j]))
x=meta(Y,S2); a,b,d=summ(x); print("t-adjusted limma SE: padj",a,"metaDEG",b,"kept of 29",(d&od).sum())
