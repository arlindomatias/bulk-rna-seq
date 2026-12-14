import re,html,os
R='.'
P=['raw_reads_processing','bulk_rna_seq_tximport']+['analysis_from_geo_data/'+g for g in ['GSE178812','GSE236404','GSE267844','GSE325554','GSE216146']]+['meta_analysis']
for p in P:
    s=open(f'{R}/{p}/reports/report.html').read()
    s=re.sub(r'data:image/[^"\']+','IMG',s)
    n=os.path.basename(p)
    open(f'{n}.nobase64.html','w').write(s)
    t=re.sub(r'<(script|style|pre)\b.*?</\1>','',s,flags=re.S)
    t=re.sub(r'<table.*?</table>','[TABLE]\n',t,flags=re.S)
    t=re.sub(r'<img[^>]*>','[FIG]\n',t)
    t=re.sub(r'</(p|h\d|li|div)>','\n',t)
    t=html.unescape(re.sub(r'<[^>]+>','',t))
    t=re.sub(r'\n\s*\n+','\n',t)
    open(f'{n}.txt','w').write(t)
    print(n,len(t))
