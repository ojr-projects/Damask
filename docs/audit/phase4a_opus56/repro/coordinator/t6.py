import sys, warnings; warnings.filterwarnings("ignore")
import numpy as np
from collections import Counter
from damask import synth, pipeline
from damask.types import ScanConfig, Mask, DecompositionConfig
C={3:Counter(),4:Counter()}
for s in range(8):
    c=synth.generate_iid(100,20000,seed=s,strand_mode="single")
    code=0
    for ch in "ACGTCA": code=code*4+"ACGT".index(ch)
    c=synth.plant_word(c,Mask((0,1,2,3,4,5)),code,log_fold_lambda=float(sys.argv[1]),seed=50+s)
    r=pipeline.run_background_scan(c,ScanConfig(strand_mode="single",explainer="E2",max_span=6,orders=(3,4)),decomposition=DecompositionConfig())
    for d in r.decomposition_cards: C[d.order][d.regime]+=1
print("6-mer lam",sys.argv[1],{k:dict(v) for k,v in C.items()})
