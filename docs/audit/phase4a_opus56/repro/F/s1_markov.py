import numpy as np, damask
from damask import surrogates as S, io, contrasts, decomposition as D, pipeline, synth
from damask.types import *
assert 'scratchpad/F' in damask.__file__
gc=lambda s: np.mean((s==1)|(s==2))
def km(s,k):
    c=np.zeros(len(s)-k+1,int)
    for j in range(k): c=c*4+s[j:j+len(c)]
    return c
rng=np.random.default_rng(1)
print("== GC drift (iid blocks, 5kb x40); GC target 0.25; surrogate GC, by order; kmer overlap")
seqs=[rng.choice(4,size=5000,p=[.375,.125,.125,.375]).astype(np.uint8) for _ in range(40)]
C=io.corpus_from_sequences(seqs)
C2=io.corpus_from_sequences([rng.choice(4,size=5000,p=[.375,.125,.125,.375]).astype(np.uint8) for _ in range(40)])
for m in (0,1,2,3,4,5,6,9):
    T=S.generate_local_block_markov_surrogate(C,m,block_bp=5000,seed=3)
    ov=[np.isin(km(T.seq_view(i),10),km(C.seq_view(i),10)).mean() for i in range(40)]
    ov0=[np.isin(km(C2.seq_view(i),10),km(C.seq_view(i),10)).mean() for i in range(40)]
    print(m,"GC real %.4f surr %.4f"%(gc(C.concat_bases),gc(T.concat_bases)),"10mer overlap %.3f (indep %.3f)"%(np.mean(ov),np.mean(ov0)), "obs/ctx %.2f shrink %.2f params/obs %.2f"%(5000/4**m,2/(2+5000/4**m),3*4**m/5000))
print("== short reads 59nt GC=0.30")
R=io.corpus_from_sequences([rng.choice(4,size=59,p=[.35,.15,.15,.35]).astype(np.uint8) for _ in range(5000)])
for m in range(6):
    T=S.generate_local_block_markov_surrogate(R,m,block_bp=5000,seed=3); print(m,"%.4f -> %.4f"%(gc(R.concat_bases),gc(T.concat_bases)))
print("== C1 real vs surrogate; truth = simple low order: G2/df & regime; rates over 10 reps")
def stack(b,f):
    return io.corpus_from_sequences([b.seq_view(i) for i in range(b.n_seqs)]+[f.seq_view(i) for i in range(f.n_seqs)],labels=[0]*b.n_seqs+[1]*f.n_seqs)
masks=[Mask((0,1)),Mask((0,1,2)),Mask((0,1,2,3)),Mask((0,2,3,6))]
for gcv in (0.25,0.38,0.5):
  p=[(1-gcv)/2,gcv/2,gcv/2,(1-gcv)/2]
  for m in (1,2,3,4,5):
    acc={k:[] for k in masks}; reg={k:[] for k in masks}
    for rep in range(6):
        rr=np.random.default_rng(100+rep)
        X=io.corpus_from_sequences([rr.choice(4,size=5000,p=p).astype(np.uint8) for _ in range(100)])
        Y=S.generate_local_block_markov_surrogate(X,m,block_bp=5000,seed=rep)
        ST=stack(Y,X)
        for k in masks:
            t=contrasts.build_contrast_table(ST,k); c=D.decompose_contrast_mask(t)
            acc[k].append(c.g2_init/c.df_eff); reg[k].append(c.regime if c.p_mask_cal<=.05/4 else 'null')
    print("GC",gcv,"m",m,{k.positions:(round(np.mean(acc[k]),2),{r:reg[k].count(r) for r in set(reg[k])}) for k in masks},flush=True)
