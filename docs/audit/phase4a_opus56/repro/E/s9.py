"""S9 iid-shift stress null: union over 2 masks each at 5% vs a proper joint max-T over both masks and Bonferroni over both."""
import sys,numpy as np,warnings; warnings.simplefilter('ignore')
sys.path.insert(0,'/tmp/claude-1000/s/011430708240/scratchpad/E/repo/sandbox')
import run_s09_equal_freq_contrast as S
from damask import contrasts as K
from damask.types import Mask
masks=[Mask((0,2,5)),Mask((0,1,2,3))]; kind=sys.argv[1]; R=int(sys.argv[2])
c=dict(union_asym=0,joint_asym=0,joint_perm=0,union_perm=0)
for rep in range(R):
  corp=S._build_stress_null_corpus(kind,600,80,55_000_000+rep); ps=[];ob=[]
  for m in masks:
    t=K.build_contrast_table(corp,m)
    _,x=K.test_contrast_c1_mask(t,mask_idx=0,t2a_screen_z=2.5,compute_rungs=False); ps.append(x.rung3_p[np.isfinite(x.rung3_p)&(x.df>0)])
    _,y=K.test_contrast_c1_mask(t,mask_idx=0,t2a_screen_z=1e9,compute_rungs=False); s=np.isfinite(y.g2_contrast)&(y.df>0); ob.append(float(np.sqrt(y.g2_contrast[s].max())))
  c['union_asym']+=any((p<.05/len(p)).any() for p in ps); a=np.concatenate(ps); c['joint_asym']+=bool((a<.05/len(a)).any())
  acc=K.permutation_max_t_c1(corp,masks,n_perm=99,seed=rep,stratified=True,stat='t2b'); c['joint_perm']+=bool(acc.empirical_p(np.array([max(ob)]))[0]<=.05)
  sep=[K.permutation_max_t_c1(corp,[m],n_perm=99,seed=rep,stratified=True,stat='t2b').empirical_p(np.array([o]))[0] for m,o in zip(masks,ob)]; c['union_perm']+=min(sep)<.05
print(kind,R,c)
