from common import *
import warnings; warnings.filterwarnings('ignore')
rng=np.random.default_rng(0)
print('--- H1 omnibus_result path: focal word')
for r in (3,4):
  lab=[];lab2=[]
  for i in range(40):
    t=mk('word',r,False,False,200000,1000,rng)
    o,_,_=S.scan_mask_with_peeling(t,max_peel=0)
    c0=card(t); c1=card(t,omnibus_result=o); lab.append(c0.regime);lab2.append(c1.regime)
  print(r,'no omnibus',{x:lab.count(x) for x in set(lab)},'| same omnibus passed',{x:lab2.count(x) for x in set(lab2)}, 'k',c1.k_peeled,'p_res',c0.p_res_cal,c1.p_res_cal)
print('--- H2 min effect: true eps == delta0*x; default delta0',DecompositionConfig().min_effect_mask_delta0)
for x in (.8,.9,1.,1.1):
  for N in (200000,):
    d0=.03; gate=0;tst=0;ds=0;n=400
    for i in range(n):
      t=mk('SW',4,False,False,N,N*(d0*x)**2,rng,gc=.5)
      f=ipf.ipf(t.counts).expected; g=2*np.sum(t.counts*np.log(t.counts/f))
      e,p,ci=D.test_mask_min_effect(g,81,N,d0); gate+=e>d0; tst+=p<=.05
    print(f'eps/d0={x} N={N}: point gate passes {gate/n:.3f}, ncx2 test rejects {tst/n:.3f} (n={n})')
print('--- H17 overdispersion: true eps fixed, counts duplicated c times')
for c in (1,2,4,8):
  es=[]
  for i in range(100):
    t=mk('SW',4,False,False,50000,50000*.1**2,rng,gc=.5).counts*c
    f=ipf.ipf(t).expected; g=2*np.sum(t*np.log(t/f)); N=t.sum()
    es.append((D.mask_rms_effect_size(g,81,N,cal_scale=c),np.sqrt(max(0,(g-c*81)/N))))
  print('c',c,'reported',np.mean(es,0)[0].round(4),'(G2-c df)/N',np.mean(es,0)[1].round(4),'truth .1')
print('--- H17b palindromic both: same u, single vs both')
for r in (2,4):
  B=D._wh_kron_vec((0,)*r)*2**r
  for pal in (False,True):
    es=[]
    for i in range(60):
      p=np.exp(.1*B);p/=p.sum(); x=rng.multinomial(50000,p).astype(float)
      if pal: x=x+x[build_rc_word_perm(r).astype(int)]
      t=MaskCountTable(mask=MASKS[r],counts=x.reshape((4,)*r),n_windows=int(x.sum()),n_loci=50000,strand_mode='both' if pal else 'single')
      es.append(card(t).epsilon_rms)
    print('r',r,'pal both' if pal else 'single','eps_rms',np.mean(es).round(4),'truth .1')
