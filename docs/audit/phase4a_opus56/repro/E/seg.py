"""Tandem 4x segdup null (S6 generator): t_BJ+E>=5 vs one scalar (median deff) per mask with Normal reference."""
import sys,warnings,numpy as np; warnings.simplefilter('ignore')
sys.path.insert(0,'/tmp/claude-1000/s/011430708240/scratchpad/E/repo/sandbox')
import run_s06_repeats_overlap as S
from damask import calibration as C,counting,ipf,stats,multiplicity as M
from damask.types import Mask
from scipy import special
R=int(sys.argv[1]); k=dict(naive=0,t=0,median_scalar_normal=0); n=0
for rep in range(R):
  c=S._generate_local_tandem_segmental_null(20,100000,unit_len=2500,copy_factor=4,seed=77_000_000+rep)
  for m in (Mask((0,1,2,3)),Mask((0,2,4,6))):
    t=counting.count_mask(c,m); f=ipf.ipf(t.counts); fi=stats.build_null_space_fisher(f.expected,is_palindromic_both_strand=bool(m.is_palindromic and c.strand_mode=='both'))
    w=stats.score_words_t2b(t,f,fi); b=C.block_jackknife_variance(t,counting.count_mask_blocks(c,m,block_size=50000),f,fi)
    cd=w.word_code.astype(int); d=np.median(b.design_effect[cd]); n+=1
    for nm,p in (('naive',w.p_value),('t',b.p_calibrated[cd]),('median_scalar_normal',special.erfc(np.abs(w.z_score)/np.sqrt(2*d)))): k[nm]+=bool(M.holm_adjust(p,alpha=.05)[1].any())
print('segdup mask-reps',n,k)
