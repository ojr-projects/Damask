# do the exact-tie / loose-tie alias rules ever change anything on E. coli? + BJ peel two-pass cost, dead fallback counters
from common import *
from damask import io,masks,pipeline
import time
A='''            if dg2 <= g2_exact_tie_tol and _is_margin_adjacent_orbit(
                best_orbit, step_cache[row_i][6]
            ):
                alias_members.add(row_i)
            elif'''
I=[(A,A.replace("alias_members.add(row_i)","alias_members.add(row_i); CNT['tie']+=1")),
 ("                    if diff_max <= 1e-4 * scale_ref:\n","                    CNT['loose_eval']+=1\n                    if diff_max <= 1e-4 * scale_ref:\n                        CNT['loose']+=1\n"),
 ("        if len(alias_members) >= 2:\n","        CNT['steps']+=1; CNT['rank']+=len(set(alias_map.get(best_row,[best_row])))>=2\n        if len(alias_members) >= 2:\n"),
 ("        # Extreme dynamic range fallback: symmetrise and add minimal relative diagonal jitter.\n","        CNT['jitter']+=1\n"),
 ("    # Exact single-RHS dsyrk + Cholesky fallback.\n","    CNT['chol_same' if same_support and effective_df>_PCG_MIN_DF else 'chol_other']+=1\n")]
S=patched_stats(I); S.CNT=CNT=dict(tie=0,loose=0,loose_eval=0,steps=0,rank=0,jitter=0,chol_same=0,chol_other=0)
N=patched_stats([("dg2 <= g2_exact_tie_tol and","False and"),("elif dg2 <= g2_tie_tol:","elif False:")])
c=io.load_corpus("/home/oliver/code/geno_data/Escherichia_coli_str_K-12_substr._MG1655.fna",strand_mode="both")
ident=0;tot=0;agree=0;jac=[];t=[0,0]
ms=masks.enumerate_masks(int(sys.argv[1]),orders=(2,3,4)) if hasattr(masks,"enumerate_masks") else None
if ms is None:
    import itertools; ms=[Mask((0,)+x) for r in (2,3,4) for x in itertools.combinations(range(1,int(sys.argv[1])),r-1)]
for m in ms:
    tb=counting.count_mask(c,m); k=priors.markov_order_for_mask(m)
    c1=Corpus(c.concat_bases,c.offsets,c.seq_ids,"single"); q=priors.markov_mixture_prior_for_mask(m,None if k==0 else counting.count_contiguous_kmers(c1,k+1),strand_mode="both")
    a=time.perf_counter(); _,s,_=S.scan_mask_with_peeling(tb,prior=q); b=time.perf_counter(); _,n,_=N.scan_mask_with_peeling(tb,prior=q)
    ident+=all(np.array_equal(getattr(s,x),getattr(n,x),equal_nan=True) for x in ("p_value","z_score","delta_hat","peel_step","alias_group")); tot+=1
    d=time.perf_counter(); z0,zs,st_=simple_peel(tb,prior=q); t[1]+=time.perf_counter()-d; t[0]+=b-a
    A1={int(i) for i in np.flatnonzero(s.peel_step>0)}; B1={g for x,_ in st_ for g in x}; agree+=A1==B1; jac.append(len(A1&B1)/max(1,len(A1|B1)))
print("E.coli masks",tot,"identical with both tie rules removed",ident,"counters",CNT,"score-only peel same set",agree,"mean jaccard %.3f"%np.mean(jac),"time cur/simple %.2f/%.2f s"%tuple(t))
