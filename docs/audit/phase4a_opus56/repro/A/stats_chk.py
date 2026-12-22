import warnings; warnings.filterwarnings('ignore')
from common import *
rng=np.random.default_rng(5)
print('--- N_eff estimator on z~N(mu,1): truth vs est, NaN rate, CI cover')
for d in (9,27,81,243):
  for kind in ('one','iso'):
    for ncp in (100,1000):
      nan=0;est=[];cov=0;low=0;tr=[];n=1500
      for i in range(n):
        mu=np.zeros(d)
        if kind=='one': mu[0]=1
        else: mu=rng.standard_normal(d)
        mu*=np.sqrt(ncp/np.sum(mu**2)); T=np.sum(mu**2)**2/np.sum(mu**4)
        e,ci=D.compute_unbiased_neff_wh(mu+rng.standard_normal(d))
        if np.isnan(e): nan+=1; continue
        est.append(e);tr.append(T);cov+=ci[0]<=T<=ci[1]; low+=e/d<=.25
      m=len(est)
      print(f'd={d} {kind} ncp={ncp} NaN={nan/n:.3f} truth/d={np.median(tr)/d if m else 0:.3f} med est/d={np.median(est)/d if m else 0:.3f} CIcover={cov/max(m,1):.3f} P(low_ratio)={low/n:.3f}')
print('--- NaN rate null'); 
print(np.mean([np.isnan(D.compute_unbiased_neff_wh(rng.standard_normal(81))[0]) for _ in range(4000)]))
print('--- downsampling check: is it ever informative? delta0>0 grid')
import itertools
def ds_core(g2,df,N,d0,c=1.):
    # replicate body of downsampling_stability_check after fit
    eps=D.mask_rms_effect_size(g2,df,N,c)
    if eps<=0 or (d0>0 and eps<=d0): return False
    ncp=max(0,g2/c-df)
    for f in (4.,16.):
        e,p,(lo,hi)=D.test_mask_min_effect(c*(df+ncp/f),df,N/f,d0,cal_scale=c)
        if e<.5*eps or (d0>0 and e<=d0) or not(lo<=eps<=hi) or (d0==0 and p>.05): return False
    return True
bad=tot=0; tot0=agree=0
for df in (6,9,27,81,243):
  for N in (1e4,1e6,1e8):
    for ncp in (5,20,50,100,200,400,1000,1e4,1e5):
      for d0 in (.001,.01,.03,.1):
        eps=np.sqrt(ncp/N); tot+=1; bad+= ds_core(df+ncp,df,N,d0)!=(eps>d0)
      tot0+=1; agree+= ds_core(df+ncp,df,N,0.)==(ss.chi2.sf(df+ncp/16,df)<=.05)
print(f'delta0>0: differs from eps>d0 in {bad}/{tot}; delta0=0: equals [chi2.sf(df+ncp/16)<=.05] in {agree}/{tot0}')
print('--- null calibration of Rao templates, V4, WH scan (background, no peel) GC .36, N=200k')
for r,pal in ((2,False),(3,False),(4,False),(4,True)):
  P={};n=600 if r<4 else 300; V=[];W=[]
  for i in range(n):
    t=mk('null',r,pal,False,200000,0,rng,gc=.36); m=ipf.ipf(t.counts); f=S.build_null_space_fisher(m.expected,is_palindromic_both_strand=pal)
    q=D.post_peel_rao_projections(t.counts,m,f,t.mask,strand_mode=t.strand_mode)
    for a,b in q['templates'].items(): P.setdefault(a,[]).append(b['p'])
    V.append(D.relational_sector_test(t.counts,m,f,r,is_palindromic_both_strand=pal)[2])
    z,_=D.lowdin_whiten_wh_scores(t.counts,m.expected,f,pal); W.append(D.wh_coordinate_max_scan(z)[1]); 
    assert abs(z@z-q['chi2_score_adj'])<1e-6*max(1,z@z)
  print(r,pal,'n',n,{a:round(float(np.mean(np.array(b)<=.05)),3) for a,b in P.items()},'V4',np.mean(np.array(V)<=.05).round(3),'WH',np.mean(np.array(W)<=.05).round(3))
print('--- V4 test alternative content: GC-mixture SW^r and focal word also reject?')
for kind in ('word','iso','SW','WC'):
  n=60;p=[D.relational_sector_test(t.counts,m:=ipf.ipf(t.counts),S.build_null_space_fisher(m.expected),4)[2] for t in (mk(kind,4,False,False,200000,300,rng) for _ in range(n))]
  print(kind,'reject',np.mean(np.array(p)<.05))
print('--- Amari: null top-order KL*2N vs df ; r=4'); 
a=[];g=[]
for i in range(40):
  t=mk('null',4,False,False,200000,0,rng,gc=.36); A=D.amari_order_decomposition(t.counts); a.append(np.array(A)*2*200000); m=ipf.ipf(t.counts).expected; g.append(2*np.sum(t.counts*np.log(t.counts/m)))
print('mean 2N*KL by order (null)',np.mean(a,0).round(1),'df 12,54,108,81; max|2N KL_r - G2|',np.max(np.abs(np.array(a)[:,-1]-g)))
print('--- post-peel WH coords: is N_eff basis-dependent? word+SW r=4, big N')
for i in range(3):
  t=mk('mix',4,False,False,200000,3000,rng,gc=.5); c=card(t); k=CAP['k']
  zpre,_=D.lowdin_whiten_wh_scores(t.counts,k['pre_m0'].expected,k['pre_fisher'])
  post=k['post_m0'].expected; f=k['post_fisher']; act=f.active_mask
  outs=[]
  import scipy.linalg as la
  svd0=la.svd
  Bz,Bfull=D.lowdin_whiten_wh_scores(t.counts,post,f)
  # any other orthonormal basis of same null space: rotate
  for s in range(4):
    R=np.linalg.qr(np.random.default_rng(s).standard_normal((Bfull.shape[1],)*2))[0]
    B=Bfull@R; w=post.ravel(); a_=act.ravel(); 
    F=(B[a_]/w[a_,None]).T@B[a_]; ev,U=np.linalg.eigh(F); z=U@((U.T@(B[a_].T@((t.counts.ravel()-w)[a_]/w[a_])))/np.sqrt(ev))
    outs.append(round(D.compute_unbiased_neff_wh(z)[0],2))
  print('k',c.k_peeled,c.top_phys_axis,round(c.top_phys_r2,3),'z_top',round(c.top_phys_z,1),'wh_max_z',round(c.wh_max_z,1),'Neff card',round(c.n_eff_wh,2),'Neff rotated bases',outs)
