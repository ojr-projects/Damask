import numpy as np, damask, sys
sys.path.insert(0,'/tmp/claude-1000/s/011430708240/scratchpad/F/base/tests')
from test_p4_diffuse_oracle_fail import _stack_binary_corpora as st
from damask import synth, surrogates as S, contrasts, decomposition as D, pipeline, io
from damask.types import *
t2=np.full((4,4,4),.21)
for a in range(4):
    for b in range(4): t2[a,b,(a+b)%4]=.37
m=Mask((0,1,3)); R={k:[] for k in("naive_diff","E4rej","m2_reject","m2_reg","m2_g2df")}
for sd in range(300):
    fg,_,_=synth.generate_markov(16,5000,order=2,transition_probs=t2,seed=sd,strand_mode="single")
    s1=S.generate_local_block_markov_surrogate(fg,0,block_bp=5000,seed=sd); s2=S.generate_local_block_markov_surrogate(fg,2,block_bp=5000,seed=sd+9999)
    a=D.decompose_contrast_mask(contrasts.build_contrast_table(st(s1,fg),m)); R["naive_diff"].append(a.regime=="diffuse")
    R["E4rej"].append(contrasts.e4_gap_stratified_contrast_c1(st(s1,fg),m).p_value<=.05)
    c=D.decompose_contrast_mask(contrasts.build_contrast_table(st(s2,fg),m)); R["m2_reject"].append(c.p_mask_cal<=.05); R["m2_g2df"].append(c.g2_init/c.df_eff); R["m2_reg"].append(c.regime=="diffuse")
print({k:round(float(np.mean(v)),3) for k,v in R.items()})
# E4 power: genuine gapped order-3 signal, E4 gc residual path
r=np.random.default_rng(0)
for sd in range(3):
    r=np.random.default_rng(sd); sq=[r.integers(0,4,size=20000).astype(np.uint8) for _ in range(20)]
    for s in sq:
        for p in r.choice(19990,60,replace=False): s[p]=1;s[p+1]=3;s[p+2]=0;s[p+4]=2
    x=pipeline.run_background_scan(io.corpus_from_sequences(sq),ScanConfig(max_span=5,orders=(4,),explainer="E4",strand_mode="single"),masks=[Mask((0,1,2,4))],decomposition=DecompositionConfig(min_effect_mask_delta0=0.0)); c=x.decomposition_cards[0]
    print("E4 gapped focal spike",c.regime,"p_res",c.p_res_cal,"p_mask",c.p_mask_cal,"f1",round(c.f_peel_star_1,2))
