import sys,warnings,json,numpy as np
sys.path.insert(0,'/tmp/claude-1000/s/011430708240/scratchpad/E/repo/sandbox'); warnings.simplefilter('ignore')
import run_s05_gc_mixtures as S
from damask import calibration as C, io, multiplicity as M
from collections import defaultdict
mode,ncon,reps,off,Ks,orders=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),[int(x) for x in sys.argv[5].split(',')],[int(x) for x in sys.argv[6].split(',')]
masks=[m for m in S._canonical_masks_r234() if m.order in orders]
def gen(seed):
  if mode=='linspace20k': return S._generate_long_mixed_gc_contigs(ncon,200000,20000,seed=seed)
  rng=np.random.default_rng(seed); out=[]
  for _ in range(ncon):
    L=200000
    if mode=='homog': g=np.full(L,.5)
    elif mode=='uniform20k_unaligned':
      o=rng.integers(0,20000); g=np.repeat(rng.uniform(.25,.75,12),20000)[o:o+L]
    u=rng.random(L); a=(1-g)/2; b=(u>=a).astype(np.uint8); b+=u>=.5; b+=u>=.5+g/2; out.append(b)
  return io.corpus_from_sequences(out,strand_mode='both')
R=defaultdict(lambda: defaultdict(list))
for rep in range(reps):
  c=gen(700_000_000+off*100000+rep)
  arms=[('K%d_w%d'%(k,w),k,w) for k in Ks for w in ((5000,) if mode!='uniform20k_unaligned' else (200,500,1000))]
  for nme,k,w in arms:
    ts=[C.stratified_cmh_scan(c,m,n_strata=k,gc_window_bp=w,use_existing_strata=False,prior_mode='E2') for m in masks]
    p=np.concatenate([t.p_value for t in ts]);z=np.concatenate([t.z_score for t in ts]);o=np.concatenate([t.order for t in ts])
    R[nme]['fwer'].append(bool(M.holm_adjust(p,alpha=.05)[1].any()))
    for r in orders:
      zz=z[(o==r)&np.isfinite(z)]
      R[nme][f'z2_r{r}'].append(float((zz**2).mean())); R[nme][f'lam_r{r}'].append(float(np.median(zz**2)/.4549))
      R[nme][f'f_r{r}'].append(bool(M.holm_adjust(p[o==r],alpha=.05)[1].any()))
      R[nme][f'var_r{r}'].append(float(np.nansum(np.concatenate([t.leverage_1_minus_h*t.exp for t in ts])[o==r])))
for n,d in R.items(): print(mode,ncon*200000,reps,n,{k:round(float(np.mean(v)),4) for k,v in d.items()},'fwer_k',sum(d['fwer']),flush=True)
