from gen import *; from damask.types import DecompositionConfig as DC; from wiring_plant import plant,seqs
import collections,time
reg=collections.Counter(); hid=0; allrej=0; N=40; t=time.time()
for sd in range(N):
    rng=np.random.default_rng([9,sd]); bg=seqs(1000+sd,100); fg=seqs(2000+sd,100); ws=[(0,1),(2,3),(1,2)]
    for w in ws: plant(fg,rng,(0,3),w,.02)
    cc=corpus_from_sequences(bg+fg,strand_mode='single',labels=np.r_[np.zeros(100,int),np.ones(100,int)])
    kw=dict(masks=[Mask((0,3)),Mask((0,2)),Mask((0,4))],n_perm=200,multiplicity_mode='max_t',compute_rungs=False); cfg=ScanConfig(strand_mode='single',max_span=5,orders=(2,))
    a=pipeline.run_contrast_scan(cc,cfg,**kw); b=pipeline.run_contrast_scan(cc,cfg,decomposition=DC(),**kw); i=[4*x+y for x,y in ws]
    reg[b.decomposition_cards[0].regime]+=1; allrej+=a.rejected[i].all(); hid+=(a.rejected[i].all() and not b.rejected[i].any())
print('C1 max_t 3 planted fg words, regimes',dict(reg)); print('all 3 rejected without decomposition',cp(int(allrej),N)); print('all 3 hidden once decomposition is on',cp(int(hid),N),'sec',time.time()-t)
