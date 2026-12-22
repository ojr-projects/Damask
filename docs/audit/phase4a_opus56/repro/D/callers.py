"""Static caller census: for each top-level def/class in src/damask count references in src (excluding own body/def/__all__), tests, sandbox/bench/scripts."""
import ast,re,pathlib,collections,hashlib
R=pathlib.Path('/home/oliver/code/Damask'); S=R/'src/damask'
files=sorted(S.glob('*.py')); trees={f:ast.parse(f.read_text()) for f in files}
def names(node):
    c=collections.Counter()
    for n in ast.walk(node):
        if isinstance(n,ast.Name): c[n.id]+=1
        elif isinstance(n,ast.Attribute): c[n.attr]+=1
    return c
src=collections.Counter(); defs=[]
for f,t in trees.items():
    src.update(names(t))
    for n in t.body:
        if isinstance(n,(ast.FunctionDef,ast.ClassDef)): defs.append((f.name,n))
def ext(ds):
    c=collections.Counter()
    for d in ds:
        for f in (R/d).rglob('*.py'):
            try:c.update(names(ast.parse(f.read_text())))
            except Exception as e: print('skip',f,e)
    return c
tst=ext(['tests']); sb=ext(['sandbox','bench','scripts'])
pub={}
for f,t in trees.items():
    for n in t.body:
        if isinstance(n,ast.Assign) and getattr(n.targets[0],'id','')=='__all__':
            pub[f.name]=set(ast.literal_eval(n.value))
# transitive closure from pipeline
body={n.name:set(names(n)) for _,n in defs}; own={n.name:f for f,n in defs}
pipe=set(); 
stack=['run_background_scan','run_contrast_scan']
while stack:
    x=stack.pop()
    if x in pipe: continue
    pipe.add(x); stack+= [y for y in body.get(x,()) if y in body]
print('file,name,lines,public,src_refs,tests,sandbox,reach_from_pipeline')
tot=collections.Counter()
for f,n in defs:
    ln=n.end_lineno-n.lineno+1
    s=src[n.name]-names(n)[n.name]
    if n.name.startswith('test_'): s-=1 # __test__ assignment
    reach=n.name in pipe
    if not reach or s<=0:
        print(f,n.name,ln,n.name in pub.get(f,()),s,tst[n.name],sb[n.name],reach,sep=',')
        tot[f]+=ln if not reach else 0
print('unreachable lines per file',dict(tot),sum(tot.values()))
print('\nDUP helper names'); d=collections.defaultdict(list)
for f,n in defs: d[n.name].append((f,n.end_lineno-n.lineno+1))
for k,v in d.items():
    if len(v)>1: print(k,v)
fp=collections.defaultdict(list)
for f,n in defs:
    if isinstance(n,ast.FunctionDef):
        b=n.body[1:] if isinstance(n.body[0],ast.Expr) else n.body
        fp[ast.dump(ast.Module(b,[]))].append((f,n.name))
print('identical bodies',[v for v in fp.values() if len(v)>1])
