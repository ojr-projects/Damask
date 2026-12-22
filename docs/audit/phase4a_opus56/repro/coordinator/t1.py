# Suspect 1: focal word under none / block_jackknife+RS / gc_cmh / E4 -> regime label
import sys, warnings; warnings.filterwarnings("ignore")
import numpy as np
from damask import synth, pipeline
from damask.types import ScanConfig, DecompositionConfig, Mask
mode=sys.argv[1]
import inspect
if mode=="sig":
    print(inspect.signature(synth.plant_word)); print(inspect.signature(synth.generate_iid)); print(inspect.signature(ScanConfig)); print(inspect.signature(Mask)); sys.exit()
from collections import Counter
C=Counter()
m=Mask(positions=(0,1,3) if mode.startswith("E4") else (0,1,2,3))
for s in range(12):
    c=synth.generate_iid(n_seqs=60,seq_len=20000,seed=s,strand_mode="single")
    w="ACG" if mode.startswith("E4") else "ACGA"
    code=0
    for ch in w: code=code*4+"ACGT".index(ch)
    c=synth.plant_word(c,m,code,log_fold_lambda=0.8,seed=100+s)
    c=c[0] if isinstance(c,tuple) else c
    cfg=ScanConfig(strand_mode="single",explainer="E4" if mode.startswith("E4") else "E2")
    r=pipeline.run_background_scan(c,cfg,masks=[m],calibration_mode={"none":"none","bj":"block_jackknife","gc":"gc_cmh","E4":"none"}[mode],rao_scott=(mode=="bj"),decomposition=DecompositionConfig())
    d=r.decomposition_cards[0]
    C[d.regime]+=1
    if s<2: print(mode,s,d.regime,"p_mask",d.p_mask_cal,"g2_init",round(d.g2_init,1),"g2_res",round(d.g2_res_kmax,1),"p_res",d.p_res_cal,"f1",round(d.f_peel_star_1,3),"k",d.k_peeled)
print(mode,dict(C))
