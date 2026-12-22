from gen import *; import itertools,time
from damask import multiplicity as mu, decomposition as D
from damask.types import DecompositionConfig as DC
rng=np.random.default_rng(0)
bad=0; more=0
for _ in range(2000):
    M=rng.integers(1,8); W=rng.integers(1,30); wp=rng.random(M*W)**rng.integers(1,9); wp[rng.random(M*W)<.1]=np.nan; mp=rng.random(M)**rng.integers(1,9); idx=np.repeat(np.arange(M),W)
    g=mu.meinshausen_mask_then_word(mp,wp,idx)[2]; u=mu.meinshausen_mask_then_word(np.zeros(M),wp,idx)[2]
    bad+=(g&~u).any(); more+=(u&~g).any()
print('gated rejects something ungated misses:',bad,'/2000; ungated rejects extra:',more,'/2000')
# Holm / BH / Tarone vs brute force
err=0
for _ in range(2000):
    n=rng.integers(1,40); p=rng.random(n)**rng.integers(1,8); p[rng.random(n)<.1]=np.nan; v=p[~np.isnan(p)]; m=len(v)
    if m==0: continue
    s=np.sort(v); k=0
    while k<m and s[k]<=.05/(m-k): k+=1
    err+= mu.holm_adjust(p)[1].sum()!=k
    kb=max([j+1 for j in range(m) if s[j]<=.05*(j+1)/m],default=0); err+= mu.bh_adjust(p)[1].sum()!=kb
    pm=np.where(np.isnan(p),np.nan,p*rng.random(n)); q=pm[~np.isnan(p)]
    R=next(j for j in range(1,m+1) if (q<.05/j).sum()<=j); T=np.sort(v[q<.05/R]); k=0
    while k<len(T) and T[k]<=.05/(len(T)-k): k+=1
    err+= mu.tarone_fwer(p,pm)[1].sum()!=k
print('holm/bh/tarone brute-force mismatches',err)
# gate reachability at leaf 5
def cls(f): return D.classify_mask_regime(p_mask_adj=0.,alpha_m=.05,epsilon_rms=1.,delta0_mask=0.,downsampling_stable=None,g8_is_compositional_domain=False,p_res_cal=0.,f_peel_star_1=0.,f_peel_star_kmax=.1,k_peeled=0,rank1_var_frac=0.,pos_peakedness=(.4,.4),n_eff_wh=9.,df_eff=9.,top_phys_p_adj=1.,top_phys_r2=0.,admissibility_flags=f)[0]
print('all gates None/unevaluated ->',cls({k:None for k in D._G_REQUIRED_KEYS}),'; empty dict ->',cls({}))
seen={}
for kind in ('iid','rep','gc'):
  for ex,cal in (('E2','none'),('E3','none'),('E3','block_jackknife'),('E3','gc_cmh'),('E4','none')):
    c=corpus_from_sequences(make(kind,rng,60,400)); r=pipeline.run_background_scan(c,ScanConfig(max_span=5,orders=(2,3),explainer=ex),calibration_mode=cal,decomposition=DC())
    for x in r.decomposition_cards:
        for k,v in x.admissibility_flags.items(): seen.setdefault(k,set()).add(v)
print('flag values seen over 15 background scans',seen)
# canonical / duplicate masks
c=corpus_from_sequences(iid(rng,50,400)); S=Mask((0,1,3))
r=pipeline.run_background_scan(c,ScanConfig(max_span=5,orders=(3,)),masks=[S,S.mirror(),S]); print('S, mirror(S), S -> family',r.multiplicity.family_size_raw,'vs',pipeline.run_background_scan(c,ScanConfig(max_span=5,orders=(3,)),masks=[S]).multiplicity.family_size_raw)
# contrast ignores config fields
cl=corpus_from_sequences(iid(rng,60,400),labels=np.r_[np.zeros(30,int),np.ones(30,int)]); f=lambda **k:pipeline.run_contrast_scan(cl,ScanConfig(max_span=4,orders=(2,),**k),multiplicity_mode='holm').contrasts.rung3_p
print('C1 p identical with explainer/delta0/min_expected_cell/sparse_policy/peel_alpha changed',np.array_equal(f(),f(explainer='E1',min_effect_delta0=5.,min_expected_cell=1e6,sparse_policy='exact_e1',peel_alpha=.5)))
# option space
n=0; ok=0
for ex,cal,rs,mult,sp,st,ce,md in itertools.product(('E1','E2','E3','E4'),('none','block_jackknife','gc_cmh'),(0,1),('holm','order_holm','bh','tarone','meinshausen'),('none','mask_nan','exact_e1'),('single','both'),(0,1),(0,1)):
    n+=1; ok+= not ((cal=='gc_cmh' and ex=='E1') or (cal=='block_jackknife' and ex in('E1','E4')) or (rs and ex=='E1'))
print('background enum/bool option combos',n,'accepted',ok,'raise',n-ok,'(x2 decomposition on/off)')
# full default run
for kind in ('iid','rep'):
    t=time.time(); r=pipeline.run_background_scan(corpus_from_sequences(make(kind,np.random.default_rng(3),200,1000))); print('FULL DEFAULT ScanConfig,',kind,'false words',int(r.rejected.sum()),'family',r.multiplicity.family_size_raw,'masks',len(r.masks),'sec',round(time.time()-t,1),flush=True)
