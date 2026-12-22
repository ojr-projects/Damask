import numpy as np, damask, inspect, time
from damask import surrogates as S
src=inspect.getsource(S._shuffle_codons_seq); assert src.count("max_passes = 8")==1
ns=dict(S.__dict__); exec("from __future__ import annotations\n"+src.replace("max_passes = 8","max_passes = 0"),ns); g=ns["_shuffle_codons_seq"]
ns2=[c for c in range(64) if S.STANDARD_GENETIC_CODE[c]!='*']; u=np.random.default_rng(0).dirichlet(np.ones(61)*2)
for L in (30,100,300,1000):
    for nm,f,st in (("greedy,2000",S._shuffle_codons_seq,2000),("no greedy,2000",g,2000),("no greedy,20000",g,20000)):
        z=[];t=time.time()
        for sd in range(40):
            r=np.random.default_rng(sd); cod=r.choice(ns2,size=L,p=u); s=np.array([b for c in cod for b in (c>>4,(c>>2)&3,c&3)],np.uint8)
            z.append(np.abs(S.codon_junction_dinuc_counts(f(s,preserve_junction_dinuc=True,n_mcmc_steps=st,rng=r))-S.codon_junction_dinuc_counts(s)).sum())
        print(L,nm,"exact %.3f max L1 %d"%(np.mean(np.array(z)==0),max(z)),"%.1fms"%((time.time()-t)*25))
