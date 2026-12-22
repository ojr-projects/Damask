import numpy as np, damask
from damask import surrogates as S, io, contrasts, counting, decomposition as D
from damask.types import *
assert 'scratchpad/F' in damask.__file__
m=Mask((0,1,2,3)); sw=np.array([-1,1,1,-1.])
f=lambda w: sw[w].prod(axis=1)       # unit-rms
def corp(r,n,L): return io.corpus_from_sequences([r.integers(0,4,size=L).astype(np.uint8) for _ in range(n)])
def eps_real(c):
    t=counting.count_mask(c,m).counts; p=t/t.sum(); w=np.array(list(np.ndindex(4,4,4,4))); return float((p.ravel()*f(w)).sum())
print("== realised window tilt E[v] (should be ~eps for w~exp(eps v) at window level); ESS")
for L in (50,200,1000):
    r=np.random.default_rng(L); bg=corp(r,3000,L); base=eps_real(bg)
    for agg in ("mean","sum"):
        for e in (0.02,0.05,0.1,0.5,5.,50.):
            c=S.generate_importance_resampled_spike_in(bg,m,f,e,score_agg=agg,seed=1)
            u=len({i.split('_rs')[0] for i in c.seq_ids})
            print("L",L,agg,"eps",e,"realised %.4f"%(eps_real(c)-base),"unique seqs %d/3000"%u,flush=True)
print("== eps=0 null: chi2 rejection at .05, mean G2/df, perm rejection")
def st(b,g): return io.corpus_from_sequences([b.seq_view(i) for i in range(b.n_seqs)]+[g.seq_view(i) for i in range(g.n_seqs)],labels=[0]*b.n_seqs+[1]*g.n_seqs)
for name in ("vs_source","vs_indep","indep_control"):
    g=[];rej=[];pr=[]
    for rep in range(120):
        r=np.random.default_rng(1000+rep); bg=corp(r,200,200); o=corp(r,200,200)
        sp=S.generate_importance_resampled_spike_in(bg,m,f,0.0,seed=rep)
        C={"vs_source":st(bg,sp),"vs_indep":st(o,sp),"indep_control":st(o,bg)}[name]
        t=contrasts.test_contrast_c1_mask(contrasts.build_contrast_table(C,m),compute_rungs=False)[0]
        g.append(t.g2/t.df); rej.append(t.p_value<=.05)
        acc,pm=contrasts.permutation_max_t_c1(C,[m],n_perm=99,seed=rep,stratified=False,stat="g2_mask_z",return_perm_matrix=True)
        pr.append((np.sum(pm[0]>=t.g2)+1)/100<=.05)
    print(name,"G2/df %.3f"%np.mean(g),"chi2 rej %.3f"%np.mean(rej),"perm rej %.3f"%np.mean(pr),flush=True)
print("== split halves straddling with 4x exact duplicates")
r=np.random.default_rng(0); fam=[r.integers(0,4,size=100).astype(np.uint8) for _ in range(500)]
c=io.corpus_from_sequences([x for x in fam for _ in range(4)],seq_ids=[f"f{i}_{j}" for i in range(500) for j in range(4)])
for by in("sequence","block"):
    a,b=S.split_corpus_halves(c,by=by); A={s.split('_')[0] for s in a.seq_ids};B={s.split('_')[0] for s in b.seq_ids}; print(by,"families in both halves",len(A&B)/500)
