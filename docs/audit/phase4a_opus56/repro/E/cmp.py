"""Diff committed result JSONs vs re-run at HEAD (drivers copied, output redirected); ignore timing/threads."""
import json,glob,os,re,math
E='/tmp/claude-1000/s/011430708240/scratchpad/E/repo/sandbox/results/'
skip=re.compile(r'_sec|runtime|time_|elapsed|omp|thread|key_findings|_ms$|rss|path',re.I)
def flat(o,p=''):
    if isinstance(o,dict):
        for k,v in o.items():
            if not skip.search(k): yield from flat(v,p+'.'+k)
    elif isinstance(o,list):
        for i,v in enumerate(o): yield from flat(v,p+f'[{i}]')
    else: yield p,o
for f in sorted(glob.glob(E+'*.json')):
    b=os.path.basename(f); a=dict(flat(json.load(open('/home/oliver/code/Damask/sandbox/results/'+b)))); c=dict(flat(json.load(open(f))))
    d=[k for k in a.keys()|c.keys() if a.get(k)!=c.get(k) and not (isinstance(a.get(k),float) and isinstance(c.get(k),(int,float)) and math.isclose(a[k],c[k],rel_tol=1e-6,abs_tol=1e-9))]
    print(b,'leaves',len(a),'differ',len(d),'status',a.get('.status'),'->',c.get('.status'))
    for k in sorted(d)[:14]: print('    ',k,a.get(k),'->',c.get(k))
