# eps=0 spike-in vs independent bg: permutation size; and lsgkm-style n/a
import warnings; warnings.filterwarnings("ignore")
import numpy as np, dataclasses, sys
from damask import synth, surrogates as S, pipeline
from damask.types import ScanConfig, Mask
sig=0; ctl=0; R=40
for s in range(R):
    a=synth.generate_iid(400,300,seed=2*s,strand_mode="single"); b=synth.generate_iid(400,300,seed=2*s+1,strand_mode="single")
    f=S.generate_importance_resampled_spike_in(a,Mask((0,1,2)),lambda w:np.zeros(len(w)),0.0,seed=s)
    for q in (f,a):
        x=synth.generate_iid(800,300,seed=9,strand_mode="single")
        nm=[k.name for k in dataclasses.fields(x) if isinstance(getattr(x,k.name),np.ndarray) and getattr(x,k.name).size==240000][0]
        x=dataclasses.replace(x,**{nm:np.concatenate([getattr(q,nm),getattr(b,nm)])},labels=np.repeat([1,0],400).astype(np.int32))
        rej=bool(pipeline.run_contrast_scan(x,ScanConfig(strand_mode="single"),masks=[Mask((0,1)),Mask((0,1,2)),Mask((0,1,2,3))],n_perm=200).rejected.any())
        if q is f: sig+=rej
        else: ctl+=rej
print("eps=0 spike-in FWER",sig,"/",R," independent control",ctl,"/",R)
