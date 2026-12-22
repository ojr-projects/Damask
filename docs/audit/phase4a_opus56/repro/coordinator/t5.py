import warnings; warnings.filterwarnings("ignore")
import numpy as np, dataclasses
from damask import synth, pipeline
from damask.types import ScanConfig, Mask, DecompositionConfig
m=Mask((0,2)); R=12; full=dec=0; regs=[]
for s in range(R):
    c=synth.generate_iid(200,1000,seed=s,strand_mode="single")
    f=[k.name for k in dataclasses.fields(c) if isinstance(getattr(c,k.name),np.ndarray) and getattr(c,k.name).size==200000][0]
    x=getattr(c,f).copy().reshape(200,1000); rng=np.random.default_rng([5,s])
    for a,b in ((0,0),(1,1),(2,2)):          # A.A, C.C, G.G planted in fg half
        for i in range(100):
            p=rng.choice(998,25,replace=False); x[i,p]=a; x[i,p+2]=b
    c=dataclasses.replace(c,**{f:x.ravel()},labels=np.repeat([1,0],100).astype(c.labels.dtype if c.labels is not None else np.int32))
    n=[]
    for d in (None,DecompositionConfig()):
        r=pipeline.run_contrast_scan(c,ScanConfig(strand_mode="single"),masks=[m],n_perm=200,decomposition=d); n.append(int(r.rejected.sum()))
    regs.append((n[0],n[1],r.decomposition_cards[0].regime))
print(regs)
