from gen import *
from damask.types import DecompositionConfig as DC
from wiring_plant import plant,seqs
print('single planted word, background E2, r=2: p_res by seed')
for sd in range(6):
    rng=np.random.default_rng([5,sd]); ss=plant(seqs(40+sd),rng,(0,3),(0,1),.01)
    r=pipeline.run_background_scan(corpus_from_sequences(ss,strand_mode='single'),ScanConfig(max_span=5,orders=(2,),strand_mode='single',explainer='E2'),masks=[Mask((0,3)),Mask((0,2)),Mask((0,4))],decomposition=DC())
    x=r.decomposition_cards[0]; print(sd,x.regime,'p_res',x.p_res_cal,'g2',round(x.g2_init,1),'res',round(x.g2_res_kmax,1))
print('three fg words, contrast max_t')
for sd in range(4):
  for nw in (1,3):
    rng=np.random.default_rng([6,sd]); bg=seqs(70+sd,100); fg=seqs(80+sd,100)
    for w in [(0,1),(2,3),(1,2)][:nw]: plant(fg,rng,(0,3),w,.02)
    cc=corpus_from_sequences(bg+fg,strand_mode='single',labels=np.r_[np.zeros(100,int),np.ones(100,int)])
    ms=[Mask((0,3)),Mask((0,2)),Mask((0,4))]
    r=pipeline.run_contrast_scan(cc,ScanConfig(strand_mode='single',max_span=5,orders=(2,)),masks=ms,n_perm=200,compute_rungs=False,decomposition=DC())
    x=r.decomposition_cards[0]
    print(sd,nw,x.regime,'g2',round(x.g2_init,1),'cal',round(x.cal_scale,2),'df',x.df_eff,'p_mask_cal',x.p_mask_cal,'p_mask_adj',x.p_mask_adj)
    if sd==0:
        cs=pipeline._corpus_with_strand(cc,'single'); 
        a,pm=contrasts.permutation_max_t_c1(cs,ms,n_perm=200,stratified=False,stat='g2_mask_z',return_perm_matrix=True)
        print('   unstratified perm G2 (rescaled) mean per mask',pm.mean(1).round(1),'max',pm.max(1).round(1),'accumulated max-z quantiles',np.quantile(a.max_stats,[.5,.95,1]).round(1), 'WH obs',contrasts.wilson_hilferty_g2_z(np.array([x.g2_init]),x.cal_scale,x.df_eff))
        from damask import calibration as C
        st=C._equal_width_gc_bins(C._sequence_gc_fractions(cc),8); print('   auto GC strata x label',[(int((np.asarray(cc.labels)[st==s]==0).sum()),int((np.asarray(cc.labels)[st==s]==1).sum())) for s in np.unique(st)])
