import numpy as np, itertools, damask
from collections import Counter
from scipy.stats import chi2
from damask import surrogates as S, io
assert 'scratchpad/F' in damask.__file__
dn=lambda s: tuple(np.bincount(np.array(s[:-1],dtype=int)*4+np.array(s[1:],dtype=int),minlength=16))
rng0=np.random.default_rng(5)
from itertools import permutations
print("== dinuc uniformity")
for q in ([0,1,2,0,2,1,0,1],[0,0,1,0,2,2,0,1,1],[3,0,1,3,1,0,3,2,0],[0,1,0,2,0,3,0,1,2]):
    s=np.array(q,dtype=np.uint8)
    ref=[p for p in set(permutations(q)) if p[0]==q[0] and p[-1]==q[-1] and dn(p)==dn(q)]
    r=np.random.default_rng(9); n=20000
    c=Counter(tuple(S._shuffle_dinuc_segment(s.copy(),r)) for _ in range(n))
    e=n/len(ref); x=sum((c[p]-e)**2/e for p in ref)
    print(q,"n_paths",len(ref),"seen",len(c),"illegal",len(set(c)-set(ref)),"chi2 %.1f df %d p %.3f"%(x,len(ref)-1,chi2.sf(x,max(1,len(ref)-1))))
fails=0
for t in range(300):
    s=rng0.integers(0,4,size=rng0.integers(1,400)).astype(np.uint8)
    if dn(s.tolist())!=dn(S._shuffle_dinuc_segment(s.copy(),rng0).tolist()) and len(s)>1: fails+=1
print("dinuc count violations",fails,"/300")
print("== synonymous shuffle uniformity (short CDS enumerations)")
AA=S.CODON_TO_AA
def enum(cod,target=None):
    grp={}
    for i,c in enumerate(cod): grp.setdefault(AA[c],[]).append(i)
    opts=[[ (g,p) for p in set(permutations([cod[i] for i in g]))] for g in grp.values()]
    out=[]
    for combo in itertools.product(*opts):
        a=list(cod)
        for g,p in combo:
            for i,v in zip(g,p): a[i]=v
        out.append(tuple(a))
    if target is not None: out=[a for a in out if jn(a)==target]
    return out
jn=lambda a: tuple(np.bincount([(a[i]&3)*4+(a[i+1]>>4) for i in range(len(a)-1)],minlength=16))
def seq(cod): return np.array([b for c in cod for b in (c>>4,(c>>2)&3,c&3)],dtype=np.uint8)
def dec(s): s=s.astype(int); return tuple(s[0::3]*16+s[1::3]*4+s[2::3])
for sd in range(5):
    r=np.random.default_rng(sd)
    pool=[c for c in range(64) if S.STANDARD_GENETIC_CODE[c] in "LRSA"]
    cod=[int(x) for x in r.choice(pool,size=9)]
    for J in (False,True):
        ref=enum(cod,jn(cod) if J else None); n=6000
        c=Counter(dec(S._shuffle_codons_seq(seq(cod),preserve_junction_dinuc=J,n_mcmc_steps=2000,rng=r)) for _ in range(n))
        e=n/len(ref); x=sum((c[p]-e)**2/e for p in ref); bad=sum(v for k,v in c.items() if k not in set(ref))
        fr=[c[p]/e for p in ref]
        print("seed",sd,"J",J,"states",len(ref),"missed-target %.3f"%(bad/n),"chi2/df %.2f p %.2g"%(x/max(1,len(ref)-1),chi2.sf(x,max(1,len(ref)-1))),"max/min rel freq %.2f %.2f"%(max(fr),min(fr)),"identity rel freq %.2f"%(c[tuple(cod)]/e),"greedy" )
print("== realistic CDS, junction residual L1")
usage=np.random.default_rng(0).dirichlet(np.ones(61)*2); nonstop=[c for c in range(64) if S.STANDARD_GENETIC_CODE[c]!='*']
for L in (30,100,300,1000):
    z=[];same=[];samep=[]
    for sd in range(40):
        r=np.random.default_rng(sd); cod=r.choice(nonstop,size=L,p=usage); s=seq([int(x) for x in cod])
        o=S._shuffle_codons_seq(s,preserve_junction_dinuc=True,n_mcmc_steps=2000,rng=r)
        o2=S._shuffle_codons_seq(s,preserve_junction_dinuc=False,n_mcmc_steps=2000,rng=r)
        z.append(np.abs(S.codon_junction_dinuc_counts(o)-S.codon_junction_dinuc_counts(s)).sum()); same.append(np.mean(np.array(dec(o))==cod)); samep.append(np.mean(np.array(dec(o2))==cod))
        assert (AA[list(dec(o))]==AA[cod]).all() and Counter(dec(o))==Counter(cod.tolist())
    print(L,"frac exact",np.mean(np.array(z)==0),"max L1",max(z),"unchanged codons J %.3f plain %.3f"%(np.mean(same),np.mean(samep)))
