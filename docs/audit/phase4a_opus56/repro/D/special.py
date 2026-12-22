from gen import *; from gen import _rep; import sys,time
from damask.types import DecompositionConfig as DC
from damask.synth import generate_markov
which=sys.argv[1]; reps=int(sys.argv[2]); t=time.time(); k={}
def add(m,x): k[m]=k.get(m,0)+int(bool(x))
for i in range(reps):
    rng=np.random.default_rng([11,i])
    if which=='fewblocks':   # 24 sequences -> ~24 blocks
        c=corpus_from_sequences(iid(rng,24,8000))
        for d in (0.,1e-6):
            r=pipeline.run_background_scan(c,ScanConfig(max_span=8,orders=(2,3),min_effect_delta0=d),calibration_mode='block_jackknife'); add(f'jk delta0={d}',r.rejected.any())
    elif which=='exact_e1':  # overdispersed, sparse r=4: fallback p-values uncalibrated
        for kind in ('iid','rep'):
            c=corpus_from_sequences([_rep(rng,x,10) for x in iid(rng,17,40)] if kind=='rep' else iid(rng,17,40))
            for sp in ('mask_nan','exact_e1'):
                r=pipeline.run_background_scan(c,ScanConfig(max_span=5,orders=(2,4),sparse_policy=sp),calibration_mode='block_jackknife'); add(f'{kind} {sp}',r.rejected.any())
    elif which=='level1':    # C1 decomposition mask-level max-T
        for kind in ('iid','rep'):
            n=80; c=corpus_from_sequences(make(kind,rng,n,150),labels=rng.permutation(np.r_[np.zeros(n//2,int),np.ones(n//2,int)]))
            r=pipeline.run_contrast_scan(c,ScanConfig(max_span=5,orders=(2,4)),n_perm=99,compute_rungs=False,decomposition=DC()); add(f'{kind} C1 cards p_mask_adj<=.05',any(x.p_mask_adj<=.05 for x in r.decomposition_cards)); add(f'{kind} C1 words',r.rejected.any())
    elif which=='bgcards':
        for kind in ('rep','gcrep','gc'):
            c=corpus_from_sequences(make(kind,rng,200,500))
            for nm,kw in (('none',{}),('rao_scott',dict(rao_scott=True)),('gc_cmh',dict(calibration_mode='gc_cmh')),('gc_cmh+rs',dict(calibration_mode='gc_cmh',rao_scott=True))):
                r=pipeline.run_background_scan(c,ScanConfig(max_span=5,orders=(2,3)),decomposition=DC(),**kw); add(f'{kind} cards {nm}',any(x.regime!='null' for x in r.decomposition_cards))
for m,v in k.items(): print(which,m,cp(v,reps))
print('sec',time.time()-t)
