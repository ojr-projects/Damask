# ONE cmh core reproduces stratified_cmh_scan, e4_gap_stratified_scan and stratified_q_cmh (all modes)
from common import *
def gap_tables(c,mask):
    r,g=mask.order,mask.gaps; k=counting.count_contiguous_kmers(c,mask.span)
    ga=tuple(a for a in range(mask.span) if a not in mask.positions)
    return np.transpose(k,ga+mask.positions).reshape((4**g,)+(4,)*r).astype(float)
def cmh(tables,mask,both,priors_=None,min_n=16):
    """tables: list of (n, conj) ; conj=True -> add the reverse-complement partner stratum. Returns z per cell, Q, df."""
    r=mask.order; pal=mask.is_palindromic and both; rc=M.build_rc_word_perm(r).astype(int); d=4**r
    R=np.zeros(d); 
    B0=np.asarray(stats._cached_default_symmetric_basis((4,)*r) if pal else stats.contrast_basis(r)); S=np.zeros((B0.shape[1],)*2); u=np.zeros(B0.shape[1])
    for i,(n,conj) in enumerate(tables):
        if n.sum()<min_n: continue
        q=priors_[i] if priors_ else None; m=ipf.ipf(n,prior=q,compute_diagnostics=False,return_log_potentials=False); 
        f=stats.build_null_space_fisher(m.expected,is_palindromic_both_strand=pal and not conj,zero_tol=1e-11*n.sum()/d if m.has_boundary_zeros else 0.)
        if not f.effective_df: continue
        a=f.active_mask; b=B0[a]*(2. if conj else 1.); u+=b.T@(n.ravel()-m.expected.ravel())[a]
        P=la.solve_triangular(f.chol_inv_fisher,f.eff_basis.T@b,lower=True); S+=(2. if pal and not conj else 1.)*(P.T@P)
    R=B0@u; V=np.einsum("ij,jk,ik->i",B0,S,B0); w,U=la.eigh(S); k=w>1e-10*max(1,w.max()); Q=float((((U.T@u)[k])**2/w[k]).sum())
    with np.errstate(all="ignore"): z=np.where(V>1e-10,R/np.sqrt(V),np.nan)
    return z,Q,int(k.sum()),R,V
if __name__=="__main__":
    mx=0
    for seed in range(4):
      for strand in ("single","both"):
        c=synth.generate_gc_mixture(60,4000,(.35,.5,.65),(.4,.3,.3),seed=seed,strand_mode=strand)
        for mask in (Mask((0,1)),Mask((0,2)),Mask((0,1,2)),Mask((0,1,3)),Mask((0,2,4)),Mask((0,1,3,4)),Mask((0,1,2,5))):
            both=strand=="both"; pal=mask.is_palindromic and both; g=mask.gaps
            subs=[cal._subset_corpus_by_seq_indices(c,np.flatnonzero(c.strata==s)) for s in np.unique(c.strata)]
            def gt(cc):
                T=gap_tables(cc,mask)
                if pal and g:
                    rg=M.build_rc_word_perm(g).astype(int); return [(T[i],int(rg[i])!=i) for i in range(4**g) if i<=rg[i]]
                return [(t,False) for t in T]
            cases={"gc":([(counting.count_mask(s,mask).counts.astype(float),False) for s in subs],lambda:cal.stratified_cmh_scan(c,mask),dict(mode="gc_cmh")),
                   "e4":(gt(c),lambda:cal.e4_gap_stratified_scan(c,mask),dict(mode="e4")),
                   "e4gc":([t for s in subs for t in gt(s)],lambda:cal.e4_gap_stratified_scan(c,mask,gc_strata_n=3),dict(mode="e4_gc_cmh"))}
            for k,(T,scan,kw) in cases.items():
                z,Q,df,_,_=cmh(T,mask,both); w=scan(); q=cal.stratified_q_cmh(c,mask,**kw); s=w.word_code.astype(int)
                dz=np.nanmax(abs(z[s]-w.z_score)); mm=int((np.isnan(z[s])!=np.isnan(w.z_score)).sum()); dq=abs(Q-q.g2)/max(1,q.g2)
                mx=max(mx,dz,dq)
                if dz>1e-7 or dq>1e-7 or mm or df!=q.df: print("DIFF",strand,mask.positions,k,dz,dq,mm,df,q.df)
    print("max |dz| / rel|dQ| over all modes:",mx)
