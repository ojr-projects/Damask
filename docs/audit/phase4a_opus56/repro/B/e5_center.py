from common import *
# centring bug in stratified_q_cmh RS: compare rs_scale to correct centring, null iid & with signal
rng=np.random.default_rng(1); mk=Mask((0,1,2)); K=int(sys.argv[1])
def right(c,strata,bs):
    # same estimator, but subtract w_b * sum_b u_b
    r=3;B0=stats.contrast_basis(r);S=np.zeros((27,27));U=[]
    for sv in np.unique(strata):
        sub=cal._subset_corpus_by_seq_indices(c,np.flatnonzero(strata==sv)); t=counting.count_mask(sub,mk); m=ipf.ipf(t.counts); f=stats.build_null_space_fisher(m.expected)
        P=la.solve_triangular(f.chol_inv_fisher,f.eff_basis.T@B0,lower=True);S+=P.T@P
        b=counting.count_mask_blocks(sub,mk,block_size=bs); e=m.expected.ravel(); v=B0.T@(f.eff_basis@la.cho_solve((f.chol_inv_fisher,True),f.eff_basis.T@(b.block_counts.reshape(b.n_blocks,-1)/e).T))
        w=b.block_windows/b.block_windows.sum(); v=v-np.outer(v.sum(1),w); U.append((1/(1-(w@w)),v))
    L=la.cholesky(S,lower=True); return sum(cw*(la.solve_triangular(L,v,lower=True)**2).sum() for cw,v in U)/27
for sig in (0,.15):
  for per in (2,4,20):
    a=[];b=[];pcur=[];pr=[]
    for _ in range(K):
        n=4*per; L=200000//n; x=rng.integers(0,4,(n,L),dtype=np.uint8)
        if sig: # diffuse: x3 depends on (x1+x2) parity on blocks of 3 -> pure 3-way interaction
            y=x[:,:L//3*3].reshape(n,-1,3); k=rng.random(y.shape[:2])<sig; y[...,2]=np.where(k,(y[...,0]+y[...,1])%4,y[...,2]); x=y.reshape(n,-1)
        L=x.shape[1]; sa=np.repeat(np.arange(4),per).astype(np.int32); c=Corpus(x.ravel().copy(),np.arange(n+1,dtype=np.int64)*L,tuple(map(str,range(n))),"single",strata=sa)
        q=cal.stratified_q_cmh(c,mk,block_size=50000,min_nu_second_order=1e9); R=right(c,sa,50000); a.append(q.rs_scale);b.append(R)
        pcur.append(q.p_value<1e-3);pr.append(st.chi2.sf(q.g2/R,27)<1e-3)
    print(f"signal={sig} 4 strata x {per} blocks: rs_scale current={np.mean(a):.3f} (B/(B-1)={per/(per-1):.3f}) correctly centred={np.mean(b):.3f} (sd/mean se {np.std(b)/K**.5:.3f}); reject@1e-3 current={np.mean(pcur):.3f} centred={np.mean(pr):.3f}",flush=True)
# 5kb cap
x=rng.integers(0,4,1_000_000,dtype=np.uint8); c=Corpus(x,np.array([0,len(x)],dtype=np.int64),("chr",),"both")
w=cal._chunk_corpus_to_window(c,5000,3); g=cal._equal_width_gc_bins(cal._sequence_gc_fractions(w),8)
for b in np.unique(g):
    s=cal._subset_corpus_by_seq_indices(w,np.flatnonzero(g==b)); t=counting.count_mask_blocks(s,mk,block_size=50000); print("stratum",b,"bases",s.total_bases,"blocks",t.n_blocks,"median block windows",np.median(t.block_windows))
