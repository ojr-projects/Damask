from h import *
# genuine end-to-end run_contrast_scan(..., decomposition=DecompositionConfig()) Level-1 p_mask_adj on iid exchangeable null
from damask.pipeline import run_contrast_scan
from damask.types import DecompositionConfig, ScanConfig
L=int(sys.argv[1]);R=int(sys.argv[2]); ms=[Mask((0,1,2,3,4))]
k=km=kw=0;t=time.time();ps=[]
for i in range(int(sys.argv[3]),int(sys.argv[3])+R):
    rng=np.random.default_rng(i); c=corpus(iid(rng,100,L),[1]*50+[0]*50)
    s=run_contrast_scan(c,ScanConfig(strand_mode="single",seed=i),masks=ms,n_perm=39,multiplicity_mode="max_t",stratified_perm=False,compute_rungs=False,decomposition=DecompositionConfig())
    p=min(d.p_mask_adj for d in s.decomposition_cards); ps.append(p); print(i,p,min(d.p_mask_cal for d in s.decomposition_cards),flush=True); k+=p<=.05; km+=min(d.p_mask_cal for d in s.decomposition_cards)<=.025; kw+=s.rejected.any()
print(f"e2e L={L} R={R} t={time.time()-t:.0f}s Level-1 p_mask_adj FWER {k/R:.3f}[{ci(k,R)[0]:.3f},{ci(k,R)[1]:.3f}] median p {np.median(ps):.3f}; marginal p_mask_cal Bonf {km/R:.3f}; word maxT {kw/R:.3f}",flush=True)
