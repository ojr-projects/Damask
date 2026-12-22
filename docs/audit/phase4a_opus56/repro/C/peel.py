from h import *
# (a) peel path: package vs simple "argmax dG2 of one-shot score z^2"/"dG2 only" choice; (b) stale zero_tol df
from damask.types import MaskCountTable
from scipy.stats import chi2
import scipy.linalg as la
def simple_peel(tbl,cal=1.,top=3):
    """rank by T2b score on current fit; exact refit only of top candidates; df from Fisher of the winner only"""
    r=tbl.mask.order;n=4**r;obs=tbl.counts.astype(float);K=obs.shape[-1]
    mask=np.ones(obs.shape,bool);m0=I.ipf(obs);f=S.build_null_space_fisher(m0.expected);g=C._g2_masked(obs,m0.expected);d0=f.effective_df
    km=min(8,max(2,d0//(K-1)//3));gate=min(1e-4,.05/n);tr=[]
    for _ in range(km):
        if f.effective_df<=d0//2: break
        z2=((obs-m0.expected).ravel()**2/np.where(f.diag_var>1e-10,f.diag_var,np.inf)).reshape(n,K).max(1); z2[~mask.reshape(n,K)[:,0]]=0
        best=None
        for a in np.argsort(z2)[::-1][:top]:
            mt=mask.copy();mt.reshape(n,K)[a]=False;m1=I.ipf(obs,mask=mt,init=m0.expected);ga=C._g2_masked(obs,m1.expected,mt)
            if best is None or ga<best[0]: best=(ga,a,mt,m1)
        if best is None or chi2.sf((g-best[0])/cal,K-1)>=gate: break
        tr.append((int(best[1]),g-best[0])); g,_,mask,m0=best[0],0,best[2],best[3]; f=S.build_null_space_fisher(m0.expected,active_mask=mask)
    return tr,g,f.effective_df
same=tot=0;t1=t2=0;nst=0;mx=0;dfd=0
for i in range(40):
    rng=np.random.default_rng(i); r=[2,3,4][i%3]; K=2+(i%2)
    lam=np.full((4,)*r+(K,),[4000,800,200][r-2]/1.)*np.exp(rng.normal(0,.03,(4,)*r+(K,)))
    for _ in range(3): lam[tuple(rng.integers(0,4,r))+(K-1,)]*=np.exp(rng.choice([-.8,.8]))
    m=Mask(tuple(range(r))); tb=MaskCountTable(mask=m,counts=rng.poisson(lam),n_windows=int(lam.sum()),n_loci=int(lam.sum()),strand_mode="single",label_levels=tuple(map(str,range(K))))
    t=time.time();p=C.peel_contrast_mask_curve(tb);t1+=time.time()-t
    t=time.time();s=simple_peel(tb);t2+=time.time()-t
    a=p.peel_g2_trace;b=np.array([x[1] for x in s[0]]); tot+=1; nst+=len(a)
    ok=len(a)==len(b) and np.allclose(a,b,atol=1e-5); same+=ok; dfd+= p.cur_fisher.effective_df!=s[2]
print(f"peel: identical trace {same}/{tot}, steps {nst}, df differs {dfd}; time pkg {t1:.1f}s simple {t2:.1f}s",flush=True)
# (b) sparse tables: df of final state vs df with zero_tol derived from final fit
bad=0;n=0;pk=0
for i in range(150):
    rng=np.random.default_rng(1000+i); r=[3,4][i%2]
    lam=np.full((4,)*r+(2,),1.2)*np.exp(rng.normal(0,.7,(4,)*r+(2,))); lam[(0,)*r+(1,)]=60
    m=Mask(tuple(range(r))); tb=MaskCountTable(mask=m,counts=rng.poisson(lam),n_windows=int(lam.sum()),n_loci=int(lam.sum()),strand_mode="single",label_levels=("0","1"))
    p=C.peel_contrast_mask_curve(tb); 
    if not p.peel_g2_trace.size: continue
    n+=1; tol=1e-11*tb.counts.sum()/tb.counts.size
    d=S.build_null_space_fisher(p.cur_m0.expected,active_mask=p.blank_mask,zero_tol=tol).effective_df
    if d!=p.cur_fisher.effective_df: bad+=1; print("  df pkg",p.cur_fisher.effective_df,"df with zero_tol",d,"boundary",p.cur_m0.has_boundary_zeros) if bad<4 else 0
print(f"stale zero_tol: {bad}/{n} peeled sparse tables have wrong final df")
