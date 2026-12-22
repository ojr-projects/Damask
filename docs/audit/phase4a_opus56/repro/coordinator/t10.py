import sys, warnings; warnings.filterwarnings("ignore")
import numpy as np, dataclasses, time
from damask import synth, pipeline
from damask.types import ScanConfig, Mask, DecompositionConfig
w,sd0,R=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
def mk(x,l,s):
    n,L=x.shape; b=synth.generate_iid(n,L,seed=s,strand_mode="single")
    nm=[k.name for k in dataclasses.fields(b) if isinstance(getattr(b,k.name),np.ndarray) and getattr(b,k.name).size==n*L][0]
    return dataclasses.replace(b,**{nm:x.astype(np.uint8).ravel()},labels=np.array(l,np.int32))
h=n=mc=0; t=time.time()
for s in range(R):
    if time.time()-t>75: break
    rng=np.random.default_rng([21,sd0,s])
    if w=="tandem":
        a=np.tile(rng.integers(0,4,(40,40)),(1,4)); b=rng.integers(0,4,(200,160))
        r=pipeline.run_contrast_scan(mk(np.vstack([a,b]),[1]*40+[0]*200,s),ScanConfig(strand_mode="single"),masks=[Mask((0,1,2)),Mask((0,1,3)),Mask((0,1,2,3))],n_perm=199); h+=bool(r.rejected.any())
    else:
        L=int(w)
        x=rng.integers(0,4,(60,L)); r=pipeline.run_contrast_scan(mk(x,[1]*30+[0]*30,s),ScanConfig(strand_mode="single"),masks=[Mask((0,1,2,3,4))],n_perm=99,decomposition=DecompositionConfig())
        d=r.decomposition_cards[0]; h+=d.p_mask_adj<=.05; mc+=d.p_mask_cal<=.05
    n+=1
print(w,sd0,"hits",h,"of",n,"marginal",mc)
