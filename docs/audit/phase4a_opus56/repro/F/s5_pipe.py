import numpy as np, damask, warnings; warnings.simplefilter("ignore")
from damask import pipeline, io, synth, surrogates as S, decomposition as D, contrasts, calibration, counting
from damask.types import *
assert 'scratchpad/F' in damask.__file__
dc=DecompositionConfig(min_effect_mask_delta0=0.0); m4=Mask((0,1,2,3))
def show(t,cs): 
    for c in cs: print(t,str(c.mask),c.regime,c.diffuse_subtype,"p_adj %.2g p_res %.2g f1 %.2f fk %.2f k %d G2 %.0f"%(c.p_mask_adj,c.p_res_cal,c.f_peel_star_1,c.f_peel_star_kmax,c.k_peeled,c.g2_init),{k:v for k,v in c.admissibility_flags.items() if v is not True})
print("== A focal spike (CTAG planted in iid) by calibration mode")
for sd in range(3):
    r=np.random.default_rng(sd); sq=[r.integers(0,4,size=20000).astype(np.uint8) for _ in range(20)]
    for s in sq:
        for p in r.choice(19990,60,replace=False): s[p:p+4]=[1,3,0,2]
    c=io.corpus_from_sequences(sq)
    for cm in("none","gc_cmh","block_jackknife"):
        x=pipeline.run_background_scan(c,ScanConfig(max_span=4,orders=(4,),explainer="E2",strand_mode="single",block_size=5000),masks=[m4],calibration_mode=cm,decomposition=dc); show(f"seed{sd} E2 {cm}",x.decomposition_cards)
    x=pipeline.run_background_scan(c,ScanConfig(max_span=5,orders=(4,),explainer="E4",strand_mode="single"),masks=[Mask((0,1,2,4))],decomposition=dc); show(f"seed{sd} E4",x.decomposition_cards)
print("== B test12 arm A through the public contrast pipeline (does G4 fire?)")
t2=np.full((4,4,4),.21)
for a in range(4):
    for b in range(4): t2[a,b,(a+b)%4]=.37
n=0
for sd in range(5):
    fg,_,_=synth.generate_markov(16,5000,order=2,transition_probs=t2,seed=sd,strand_mode="single")
    sh=S.generate_local_block_markov_surrogate(fg,0,block_bp=5000,seed=sd)
    c=io.corpus_from_sequences([sh.seq_view(i) for i in range(16)]+[fg.seq_view(i) for i in range(16)],labels=[0]*16+[1]*16,strand_mode="single")
    for strat in (False,):
        x=pipeline.run_contrast_scan(c,ScanConfig(max_span=4,orders=(3,),strand_mode="single"),masks=[Mask((0,1,3))],mode="C1",multiplicity_mode="max_t",n_perm=200,stratified_perm=strat,decomposition=dc); show(f"seed{sd}",x.decomposition_cards)
print("== C BF test16 through pipeline: is behrens_fisher_flag ever set?")
r=np.random.default_rng(0); fgs=[np.tile(r.integers(0,4,size=100).astype(np.uint8),4) for _ in range(30)]; bg=[r.integers(0,4,size=400).astype(np.uint8) for _ in range(150)]
c=io.corpus_from_sequences(bg+fgs,labels=[0]*150+[1]*30,strand_mode="single")
x=pipeline.run_contrast_scan(c,ScanConfig(max_span=4,orders=(4,),strand_mode="single"),masks=[m4],mode="C1",multiplicity_mode="max_t",n_perm=99,stratified_perm=False,decomposition=dc)
print("card flag",x.decomposition_cards[0].admissibility_flags["behrens_fisher_flag"],"direct",contrasts.check_behrens_fisher_dispersion(c,m4))
print("== D min-effect at boundary eps=delta0=.03: fraction passing gate vs p_min_effect<=.05")
sw=np.array([-1,1,1,-1.]); t=np.einsum('i,j,k,l->ijkl',sw,sw,sw,sw); p=np.exp(.03*t); p/=p.sum(); ps=0; pp=0
for sd in range(200):
    r=np.random.default_rng(sd); o=r.multinomial(1_000_000,p.ravel()).reshape(p.shape).astype(float)
    k=D.decompose_background_mask(MaskCountTable(mask=m4,counts=o,n_windows=1000000,n_loci=1000000,strand_mode="single"),config=DecompositionConfig(min_effect_mask_delta0=.03,run_downsampling_check=False))
    ps+=k.regime!="below_min_effect"; pp+=k.p_min_effect<=.05
print("pass gate",ps/200,"p_min_effect<=.05",pp/200)
print("== E focal-only scan with several equal-eps masks: does G8 (CV<=.25) eat it?")
for sd in range(4):
    r=np.random.default_rng(sd); sq=[]
    for _ in range(20):
        s=r.integers(0,4,size=20000).astype(np.uint8)
        for q in r.choice(19990,200,replace=False): s[q:q+4]=[1,3,0,2]
        sq.append(s)
    x=pipeline.run_background_scan(io.corpus_from_sequences(sq),ScanConfig(max_span=4,orders=(2,3,4),explainer="E2",strand_mode="single"),decomposition=dc)
    show(f"seed{sd}",x.decomposition_cards)
