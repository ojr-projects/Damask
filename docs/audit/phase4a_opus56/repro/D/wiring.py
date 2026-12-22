from gen import *
from damask.types import DecompositionConfig as DC
def seqs(seed,n=200,L=1000): return iid(np.random.default_rng(seed),n,L)
def plant(ss,rng,mask,word,rate):
    for s in ss:
        for t in rng.integers(0,len(s)-mask[-1],int(rate*len(s))):
            for p,b in zip(mask,word): s[t+p]=b
    return ss
c=corpus_from_sequences(seqs(1)); M2=[Mask((0,1)),Mask((0,2)),Mask((0,3))]
print('== config fields ignored by scan')
low=[''.join('acgt'[b] for b in s) for s in seqs(2,20,500)]
cl=corpus_from_sequences(low+low)
a=pipeline.run_background_scan(cl,ScanConfig(max_span=4,orders=(2,)))
b=pipeline.run_background_scan(cl,ScanConfig(max_span=4,orders=(2,),lowercase_policy='mask',dedup_sequences=True,trim_5p=50))
print('identical p with mask/dedup/trim set:',np.array_equal(a.words.p_value,b.words.p_value,equal_nan=True))
print('== rao_scott + E4 / gc_cmh')
for ex,cal in (('E4','none'),('E3','gc_cmh')):
    x=[pipeline.run_background_scan(c,ScanConfig(max_span=4,orders=(2,),explainer=ex),calibration_mode=cal,rao_scott=q) for q in (False,True)]
    print(ex,cal,'labels',[y.calibration_applied for y in x],'rs_scale',x[1].mask_results[0].rs_scale,'same p',x[0].mask_results[0].p_value==x[1].mask_results[0].p_value)
print('== decomposition silently dropped')
print('E1 cards',pipeline.run_background_scan(c,ScanConfig(max_span=4,orders=(2,),explainer='E1'),decomposition=DC()).decomposition_cards)
import dataclasses
cl2=corpus_from_sequences(seqs(3),labels=np.r_[np.zeros(100,int),np.ones(100,int)])
print('C2 cards',pipeline.run_contrast_scan(cl2,ScanConfig(max_span=4,orders=(2,)),mode='C2',decomposition=DC()).decomposition_cards)
print('== strong words: regime and suppression')
W={1:[(0,1)],2:[(0,1),(2,3)],3:[(0,1),(2,3),(1,2)]}
for nw,ws in W.items():
  for cal in ('none','block_jackknife','gc_cmh'):
    for mult in ('holm','meinshausen'):
      rng=np.random.default_rng(5); ss=seqs(4)
      for w in ws: plant(ss,rng,(0,3),w,.01)
      cc=corpus_from_sequences(ss,strand_mode='single')
      r=pipeline.run_background_scan(cc,ScanConfig(max_span=5,orders=(2,),strand_mode='single',explainer='E2'),masks=[Mask((0,3)),Mask((0,2)),Mask((0,4))],calibration_mode=cal,multiplicity_mode=mult,decomposition=DC())
      cd=r.decomposition_cards[0]; i=[j for j in range(16) if int(r.words.word_code[j]) in [4*x+y for x,y in ws]]
      print(nw,'planted',cal,mult,cd.regime,'k',cd.k_peeled,'f*',round(cd.f_peel_star_kmax,2),'p_res==p_mask',cd.p_res_cal==cd.p_mask_cal,'planted p_adj',np.array2string(r.p_adj[i],precision=1),'rejected',r.rejected[i])
print('== contrast, same planted words in fg only')
for nw,ws in W.items():
    rng=np.random.default_rng(6); bg=seqs(7,100); fg=seqs(8,100)
    for w in ws: plant(fg,rng,(0,3),w,.02)
    cc=corpus_from_sequences(bg+fg,strand_mode='single',labels=np.r_[np.zeros(100,int),np.ones(100,int)])
    for mult in ('holm','max_t'):
        r=pipeline.run_contrast_scan(cc,ScanConfig(strand_mode='single',max_span=5,orders=(2,)),masks=[Mask((0,3)),Mask((0,2)),Mask((0,4))],multiplicity_mode=mult,n_perm=200,compute_rungs=False,decomposition=DC())
        i=[4*x+y for x,y in ws]; cd=r.decomposition_cards[0]
        print(nw,mult,cd.regime,'f*',round(cd.f_peel_star_kmax,2),'p_adj',np.array2string(r.p_adj[i],precision=2),'rejected',r.rejected[i])
