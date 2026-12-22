"""S8 Markov/E3 gate: is the residual FP a peeling defect or a planting artefact?  Same table size; words planted (a) at sequence level by the driver's
plant_word, (b) directly at table level: multinomial( q * exp(lam at ACG) )"""
import sys,numpy as np
sys.path.insert(0,'/tmp/claude-1000/s/011430708240/scratchpad/E/repo/sandbox')
import inspect, run_s08_peeling as S
from damask import synth,stats,counting,multiplicity,priors
from damask.types import Mask
from dataclasses import replace
src=inspect.getsource(S.run_part1b_self_overlapping_and_markov_e3) if hasattr(S,'run_part1b_self_overlapping_and_markov_e3') else ''
print([n for n in dir(S) if n.startswith('run_')])
import run_s01_null_calibration as S1
mask=Mask((0,1,3)); w=S.str_to_word_code("ACG")
i=inspect.getsource(S).find('def run_part1b'); print(inspect.getsource(S)[i:i+200])
pi,T=S1.make_markov_chain(2,dirichlet_alpha=2.0,strand_symmetric=False,seed=5)
q=S1.exact_markov_marginal_for_mask(mask,pi,T,strand_mode='single')
q=q/q.sum(); rng=np.random.default_rng(1); A=[0,0];Bb=[0,0];FA=FB=0
def fp(t):
  o=[]
  for mp in (0,8):
    _,x,_=stats.scan_mask_with_peeling(t,prior=q,t2a_screen_z=2.5,peel_alpha=1e-4,max_peel=mp)
    rj=multiplicity.holm_adjust(x.p_value,alpha=.05)[1]; o.append(int(sum(rj&(x.word_code!=w))))
  return o
N=40
for rep in range(N):
  c,_,_=synth.generate_markov(1,250000,order=2,transition_probs=T,seed=1000+rep,strand_mode='single')
  p=synth.plant_word(c,mask,w,log_fold_lambda=1.2,seed=5000+rep); t=counting.count_mask(p,mask)
  a=fp(t); A=[A[0]+a[0],A[1]+a[1]]; FA+=a[1]>0
  qq=q.ravel().copy(); qq[w]*=np.exp(1.2); qq/=qq.sum()
  n=rng.multinomial(int(t.counts.sum()),qq).reshape(4,4,4).astype(t.counts.dtype)
  b=fp(replace(t,counts=n)); Bb=[Bb[0]+b[0],Bb[1]+b[1]]; FB+=b[1]>0
print('sequence-planted FP off/on',A,'reps with any on',FA,'| table-planted off/on',Bb,'reps with any on',FB,'of',N)
