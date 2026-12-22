import numpy as np, damask, inspect
from damask import surrogates as S, io, contrasts, synth
from damask.types import *
assert 'scratchpad/F' in damask.__file__
def backoff(block,m,rng,mass=2.0):
    """one sampler for all orders, valid-only blocks (demo)"""
    n=len(block); b=block.astype(int); T=(np.bincount(b,minlength=4)+.5); T=T/T.sum(); T=T[None,:]
    code=np.zeros(n,int)
    for j in range(1,m+1):
        k=j+1; c=np.zeros(n-j,int)
        for i in range(k): c=c*4+b[i:i+n-j]
        N=np.bincount(c,minlength=4**k).reshape(-1,4); T=(N+mass*np.tile(T,(4,1)))/(N.sum(1,keepdims=True)+mass)
    cdf=np.cumsum(T,1); s=rng.integers(0,n-m+1); out=np.empty(n,np.uint8); out[:m]=b[s:s+m]; ctx=0
    for x in out[:m]: ctx=ctx*4+int(x)
    u=rng.random(n)
    for i in range(m,n):
        z=min(3,int((u[i]>=cdf[ctx]).sum())); out[i]=z; ctx=((ctx<<2)|z)&(4**m-1)
    return out
def G(X,Y,k):
    C=io.corpus_from_sequences([Y.seq_view(i) for i in range(Y.n_seqs)]+[X.seq_view(i) for i in range(X.n_seqs)],labels=[0]*Y.n_seqs+[1]*X.n_seqs)
    t=contrasts.test_contrast_c1_mask(contrasts.build_contrast_table(C,k),compute_rungs=False)[0]; return t.g2/t.df
masks=[Mask((0,1)),Mask((0,2)),Mask((0,1,2)),Mask((0,1,2,3))]
gc=lambda s: np.mean((s==1)|(s==2))
for name in("iid GC.30","Markov-2 AT-rich"):
  for m in (3,4,5):
    R={"current":[],"backoff":[]}; g={"current":[],"backoff":[]}; gx=[]
    for sd in range(5):
        r=np.random.default_rng(sd)
        if name[0]=="i": X=io.corpus_from_sequences([r.choice(4,size=5000,p=[.35,.15,.15,.35]).astype(np.uint8) for _ in range(60)])
        else:
            t=np.random.default_rng(77).dirichlet([6,3,3,6],size=(4,4)); X,_,_=synth.generate_markov(60,5000,order=2,transition_probs=t,seed=sd,strand_mode="both")
        r=np.random.default_rng(900+sd); gx.append(gc(X.concat_bases))
        for k,Y in (("current",S.generate_local_block_markov_surrogate(X,m,block_bp=5000,seed=sd+50)),("backoff",io.corpus_from_sequences([backoff(X.seq_view(i),m,r) for i in range(60)]))):
            R[k].append([G(X,Y,q) for q in masks]); g[k].append(gc(Y.concat_bases))
    print(name,"m",m,"GC real %.3f"%np.mean(gx),{k:("GC %.3f"%np.mean(g[k]),"G2/df",np.round(np.mean(R[k],0),2).tolist()) for k in R},flush=True)
