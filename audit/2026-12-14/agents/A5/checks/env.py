import re,glob,yaml,os
R='.'
def pins(f):
    d={}
    for l in open(f):
        if l.startswith('http'):
            fn=l.strip().split('/')[-1].split('#')[0]
            fn=re.sub(r'\.(conda|tar\.bz2)$','',fn)
            n,v,b=fn.rsplit('-',2); d[n]=v
    return d
for y in sorted(glob.glob(R+'/*/envs/*.yaml')+glob.glob(R+'/analysis_from_geo_data/*/envs/*.yaml')):
    pf=y[:-5]+'.linux-64.pin.txt'
    if not os.path.exists(pf): continue
    p=pins(pf); deps=yaml.safe_load(open(y))['dependencies']
    bad=[]
    for s in deps:
        n,_,v=s.partition('=')
        if n not in p: bad.append(n+' missing')
        elif v and not p[n].startswith(v): bad.append(f'{n} yaml {v} pin {p[n]}')
    d=os.path.dirname(os.path.dirname(y))
    print(y.replace(R+'/',''),'pkgs',len(p),'issues',bad, '| unpinned in yaml', sum('=' not in s for s in deps),'/',len(deps))
    sfs=glob.glob(d+'/reports/sessionInfo*.txt')
    for sf in sfs:
        if ('metafor' in sf)!=('metafor' in y): continue
        t=open(sf).read(); mism=[];n=0
        for pk,v in re.findall(r'\b([A-Za-z][A-Za-z0-9.]+)_([0-9][0-9.\-]+)',t):
            for pre in ('r-','bioconductor-'):
                k=pre+pk.lower()
                if k in p:
                    n+=1
                    if p[k].replace('_','-').replace('-','.')!=v.replace('-','.'): mism.append((pk,v,p[k]))
        rv=re.search(r'R version (\S+)',t).group(1)
        print('   ',os.path.basename(sf),'checked',n,'R',rv,'pin r-base',p.get('r-base'),'mismatch',mism)
