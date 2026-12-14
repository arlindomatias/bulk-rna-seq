import re,sys,html
from html.parser import HTMLParser
class P(HTMLParser):
    def __init__(s): super().__init__(); s.skip=0; s.out=[]
    def handle_starttag(s,t,a):
        if t in('script','style','pre','table'): s.skip+=1
        if t=='img': s.out.append('[IMG %s]'%dict(a).get('alt'))
    def handle_endtag(s,t):
        if t in('script','style','pre','table'): s.skip-=1
        if t in('p','li','h1','h2','h3','div'): s.out.append('\n')
    def handle_data(s,d):
        if not s.skip: s.out.append(d)
p=P(); p.feed(open(sys.argv[1]).read()); print(re.sub(r'\n\s*\n+','\n',''.join(p.out)))
