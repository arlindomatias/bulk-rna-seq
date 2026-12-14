import base64,re,hashlib,glob,os
R='.'
for p in ['bulk_rna_seq_tximport']+['analysis_from_geo_data/'+g for g in ['GSE178812','GSE236404','GSE267844','GSE325554','GSE216146']]+['meta_analysis','raw_reads_processing']:
    s=open(f'{R}/{p}/reports/report.html').read()
    emb={hashlib.md5(base64.b64decode(m)).hexdigest() for m in re.findall(r'data:image/png;base64,([A-Za-z0-9+/=]+)',s)}
    disk={hashlib.md5(open(f,'rb').read()).hexdigest():os.path.relpath(f,f'{R}/{p}/plots') for f in glob.glob(f'{R}/{p}/plots/**/*.png',recursive=True)}
    print(p,'embedded',len(emb),'not matching disk',len(emb-set(disk)),'disk not embedded',[v for k,v in disk.items() if k not in emb])
