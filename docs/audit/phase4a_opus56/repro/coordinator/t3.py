# independent check: iid-given-GC genome with random isochores; gc_cmh word FWER by order
import sys, warnings; warnings.filterwarnings("ignore")
import numpy as np
from damask import synth, pipeline
from damask.types import ScanConfig, Mask
design=sys.argv[1]; R=int(sys.argv[2])
L=2_000_000
ms=[Mask((0,1)),Mask((0,2)),Mask((0,1,2)),Mask((0,1,3)),Mask((0,1,2,3))]
hit={2:0,3:0,4:0}; z2={2:[],3:[],4:[]}
import dataclasses
for s in range(R):
    rng=np.random.default_rng([7,s]); base=synth.generate_iid(1,L,seed=s,strand_mode="both")
    gc=np.empty(L)
    if design=="aligned":
        for i in range(0,L,20000): gc[i:i+20000]=rng.choice([.35,.6])
    elif design=="homog": gc[:]=.5
    else:
        i=0
        while i<L:
            n=int(rng.exponential(20000))+1; gc[i:i+n]=rng.uniform(.3,.65); i+=n
    isgc=rng.random(L)<gc; b=rng.random(L)<.5
    seq=np.where(isgc,np.where(b,1,2),np.where(b,0,3)).astype(np.uint8)
    f=[k.name for k in dataclasses.fields(base) if getattr(base,k.name) is not None and isinstance(getattr(base,k.name),np.ndarray) and getattr(base,k.name).size==L]
    assert len(f)==1,(f,[k.name for k in dataclasses.fields(base)])
    c=dataclasses.replace(base,**{f[0]:seq})
    r=pipeline.run_background_scan(c,ScanConfig(strand_mode="both",explainer="E2"),masks=ms,calibration_mode="gc_cmh")
    w=r.words; o=np.array([ms[i].order for i in w.mask_idx]); 
    for k in hit:
        q=(o==k)&np.isfinite(w.p_value); hit[k]+=bool(np.min(w.p_value[q])*q.sum()<.05); z2[k].append(np.mean(w.z_score[q]**2))
print(design,R,{k:(hit[k],round(float(np.mean(z2[k])),2)) for k in hit})
