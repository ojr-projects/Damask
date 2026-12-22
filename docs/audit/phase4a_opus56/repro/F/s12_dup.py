import numpy as np, damask
from multiprocessing import Pool
from damask import io, contrasts
from damask.types import *
assert 'scratchpad/F' in damask.__file__
m=Mask((0,1,2,3))
def one(a):
    sd,mode=a; r=np.random.default_rng([sd,7]); U=lambda n,L:[r.integers(0,4,size=L).astype(np.uint8) for _ in range(n)]
    if mode=="tandem_in_seq": fg=[np.tile(x,4) for x in U(30,100)]; bg=U(150,400)
    elif mode=="dup_across_seqs": fg=[x for x in U(30,100) for _ in range(4)]; bg=U(600,100)
    else: fg=U(120,100); bg=U(600,100)
    c=io.corpus_from_sequences(bg+fg,labels=[0]*len(bg)+[1]*len(fg),strand_mode="single")
    t=contrasts.test_contrast_c1_mask(contrasts.build_contrast_table(c,m),compute_rungs=False)[0]
    _,pm=contrasts.permutation_max_t_c1(c,[m],n_perm=99,seed=sd,stratified=False,stat="g2_mask_z",return_perm_matrix=True)
    return (np.sum(pm[0]>=t.g2)+1)/100<=.05, contrasts.check_behrens_fisher_dispersion(c,m)["flag"]
if __name__=="__main__":
    with Pool(4) as P:
        for k in ("iid","tandem_in_seq","dup_across_seqs"):
            v=np.array(P.map(one,[(s,k) for s in range(300)])); print(k,"g2_mask_z perm rejection at .05: %.3f"%v[:,0].mean(),"BF flag rate %.3f"%v[:,1].mean(),flush=True)
