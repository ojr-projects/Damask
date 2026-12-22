# B1: min_effect tiny delta0 vs jackknife t on 4x tandem dup null; B2: rao_scott flag no-op; B5: E4 sparse
import sys, warnings; warnings.filterwarnings("ignore")
import numpy as np, dataclasses
from damask import synth, pipeline
from damask.types import ScanConfig, Mask
def dup(s,nb,unit=2500,copies=4,bs=50000):
    rng=np.random.default_rng([11,s]); L=nb*bs
    return np.concatenate([np.tile(rng.integers(0,4,unit),copies) for _ in range(L//(unit*copies))]).astype(np.uint8)
def corp(seq,s):
    base=synth.generate_iid(1,seq.size,seed=s,strand_mode="single")
    f=[k.name for k in dataclasses.fields(base) if isinstance(getattr(base,k.name),np.ndarray) and getattr(base,k.name).size==seq.size][0]
    return dataclasses.replace(base,**{f:seq})
w=sys.argv[1]
if w=="mineff":
    m=[Mask((0,1,2,3))]; h={0.0:0,1e-6:0}; R=100
    for s in range(R):
        c=corp(dup(s,20),s)
        for d in h:
            r=pipeline.run_background_scan(c,ScanConfig(strand_mode="single",explainer="E2",min_effect_delta0=d),masks=m,calibration_mode="block_jackknife"); h[d]+=bool(r.rejected.any())
    print("B=20 BJ word FWER by delta0",h,"of",R)
if w=="rs":
    m=[Mask((0,2,3))]
    for ex,cal in (("E2","none"),("E4","none"),("E2","gc_cmh")):
        c=corp(dup(1,20),1); out=[]
        for rs in (False,True):
            r=pipeline.run_background_scan(c,ScanConfig(strand_mode="single",explainer=ex),masks=m,calibration_mode=cal,rao_scott=rs); out.append((r.mask_results[0].p_value,r.calibration_applied,r.words.p_value.copy()))
        print(ex,cal,"mask p off/on",out[0][0],out[1][0],"labels",out[0][1],out[1][1],"words identical",np.array_equal(out[0][2],out[1][2],equal_nan=True))
if w=="e4":
    h=0;R=150
    for s in range(R):
        c=synth.generate_iid(1,20000,seed=s,strand_mode="single")
        r=pipeline.run_background_scan(c,ScanConfig(strand_mode="single",explainer="E4"),masks=[Mask((0,2,3,6))]); h+=bool(r.rejected.any())
    print("E4 sparse word Holm FWER",h,"of",R)
