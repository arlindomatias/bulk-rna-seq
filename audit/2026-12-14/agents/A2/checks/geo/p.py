import re,sys
acc=sys.argv[1]
cur=None; S={}
for l in open(acc+'_soft.txt',encoding='utf-8',errors='replace'):
    l=l.rstrip('\n')
    if l.startswith('^SAMPLE'): cur=l.split(' = ')[1]; S[cur]={}
    elif l.startswith('!Sample_'):
        k,_,v=l.partition(' = ')
        S[cur].setdefault(k[8:],[]).append(v)
skip=('contact','status','submission','last_update','supplementary','platform','relation','geo_accession','type','channel_count','extract_protocol','data_row','series_id','library_','organism','taxid','instrument','molecule','treatment_protocol','growth_protocol')
for g,d in S.items():
    print(g, ' | '.join(f"{k}={'; '.join(v)[:110]}" for k,v in d.items() if not k.startswith(skip)))
d=next(iter(S.values()))
print('--- first sample full')
for k,v in d.items():
    if not k.startswith(('contact',)): print(k,'::',' ; '.join(v)[:900])
