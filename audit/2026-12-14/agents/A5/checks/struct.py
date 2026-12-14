import re,glob,os,html
R='.'
P=['raw_reads_processing','bulk_rna_seq_tximport']+['analysis_from_geo_data/'+g for g in ['GSE178812','GSE236404','GSE267844','GSE325554','GSE216146']]+['meta_analysis']
for p in P:
    s=open(os.path.basename(p)+'.nobase64.html').read()
    figs=len(re.findall(r'<img ',s)); codes=len(re.findall(r'<summary[^>]*>\s*Show code',s))
    fromc=len(re.findall(r'From ',s))
    hrefs=sorted(set(re.findall(r'href="([^"#][^"]*)"',s)))
    bad=[]
    for h in hrefs:
        if h.startswith('http'): continue
        if not os.path.exists(os.path.normpath(os.path.join(R,p,'reports',h))): bad.append(h)
    print('==',p,'img',figs,'show-code',len(re.findall('Show code',s)),'fromlabels',len(re.findall(r'From <',s)),'broken',bad)
    print('   links',[h for h in hrefs if not h.startswith('data')])
    print('   appendix', [x for x in ['Appendix','Outputs','Software','Configuration','Session info'] if re.search(r'<h\d[^>]*>[^<]*'+x,s)])
    for k in ['KEGG','STRING','Compara','M35','v12','release','downloaded on','accessed','md5','sha256','2026-']:
        pass
    t=open(os.path.basename(p)+'.txt').read()
    print('   provenance', {k:(k in s) for k in ['STRING: v12','v12.0','Compara','release 104','M35','org.Mm.eg.db','md5','checksum','downloaded on','KEGG release','kegg_annotation']})
