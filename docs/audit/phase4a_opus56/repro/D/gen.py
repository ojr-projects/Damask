import sys; sys.dont_write_bytecode=True
import numpy as np, warnings, math
warnings.simplefilter('ignore')
from damask.io import corpus_from_sequences
from damask.types import *
from damask import pipeline, contrasts
from scipy.stats import beta
def cp(k,n):
    lo=0 if k==0 else beta.ppf(.025,k,n-k+1); hi=1 if k==n else beta.ppf(.975,k+1,n-k)
    return f"{k}/{n}={k/n:.3f} [{lo:.3f},{hi:.3f}]"
def iid(rng,n,L,gc=None):
    if gc is None: return [rng.integers(0,4,L).astype(np.uint8) for _ in range(n)]
    out=[]
    for g in gc:
        p=np.array([(1-g)/2,g/2,g/2,(1-g)/2]); out.append(np.searchsorted(np.cumsum(p)[:3],rng.random(L),side='right').astype(np.uint8))
    return out
def dup(rng,seqs,n):
    """n sequences drawn from fewer uniques with geometric family sizes (repeat families / PCR duplicates)"""
    out=[]; i=0
    while len(out)<n:
        out+= [seqs[i]]*int(rng.geometric(0.4)); i+=1
    return out[:n]
def make(kind,rng,n=200,L=1000):
    gc=None
    if 'gc' in kind: gc=np.clip(rng.normal(.45,.08,n),.2,.8)
    s=iid(rng,n,L,gc)
    if 'dup' in kind: s=dup(rng,s,n)
    return s
def _rep(rng,s,u=40):
    """within-sequence repeats: 40-bp segments copied Geometric(0.4) times, contained in the sequence (= one jackknife block)"""
    L=len(s); out=[]; i=0
    while len(out)*u<L:
        a=(i*u)%L; out+= [s[a:a+u]]*int(rng.geometric(0.4)); i+=1
    return np.ascontiguousarray(np.concatenate(out)[:L])
_make0=make
def make(kind,rng,n=200,L=1000):
    s=_make0(kind,rng,n,L)
    return [_rep(rng,x) for x in s] if 'rep' in kind else s
