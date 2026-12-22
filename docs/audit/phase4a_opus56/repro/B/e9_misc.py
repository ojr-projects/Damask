from common import *; import time
from damask import masks,io
W=masks.str_to_word_code
N=patched_stats([("dg2 <= g2_exact_tie_tol and","False and"),("elif dg2 <= g2_tie_tol:","elif False:")])
NP=patched_stats([("effective_df > _PCG_MIN_DF:","False:")])
def fix(words,strand,r):
    o=np.full((4,)*r,2000.)
    for w in words:o[masks.word_code_to_tuple(W(w),r)]*=math.e
    return MaskCountTable(Mask(tuple(range(r))),o,int(o.sum()),int(o.sum()),strand)
for ws in (("ACGT","ACGA"),("AAAA","CCCC")):
    t=fix(ws,"single",4)
    for l,mod in (("current",stats),("no tie rules",N)):
        _,s,_=mod.scan_mask_with_peeling(t,tol=1e-12); i=np.flatnonzero((s.peel_step>0)|(s.alias_group>=0))
        print("noise-free",ws,l,[(masks.word_code_to_str(int(s.word_code[j]),4),int(s.peel_step[j]),str(s.test_kind[j]),round(float(s.delta_hat[j]),3)) for j in i])
    print("   simple",[([masks.word_code_to_str(g,4) for g in q],round(z,1)) for q,z in simple_peel(t)[2]])
# same with Poisson noise
rng=np.random.default_rng(0); same=0
for _ in range(500):
    t=fix(("ACGT","ACGA"),"single",4); c=rng.poisson(t.counts); t=MaskCountTable(t.mask,c,int(c.sum()),int(c.sum()),"single")
    a=stats.scan_mask_with_peeling(t)[1];b=N.scan_mask_with_peeling(t)[1]; same+=np.array_equal(a.p_value,b.p_value,equal_nan=True)
print("Poisson ACGT+ACGA: identical with rules removed",same,"/500")
# always-NaN alias classes on palindromic r=3 both
c=synth.generate_iid(1,200000,seed=1,strand_mode="both")
for r in (2,3,4,5):
    s=stats.scan_mask_with_peeling(counting.count_mask(c,Mask(tuple(range(r)))),max_peel=0)[1]; print("pal both r",r,"rows",len(s),"always NaN alias",int((s.alias_group>=0).sum()),[masks.word_code_to_str(int(x),r) for x in s.word_code[s.alias_group>=0]][:8])
# PCG timing
c=io.load_corpus("/home/oliver/code/geno_data/Escherichia_coli_str_K-12_substr._MG1655.fna",strand_mode="both")
for m in (Mask((0,1,2,4)),Mask((0,1,2,3,5))):
    tb=counting.count_mask(c,m)
    for l,mod in (("PCG",stats),("no PCG",NP)):
        t=time.perf_counter(); s=mod.scan_mask_with_peeling(tb)[1]; dt=time.perf_counter()-t
        if l=="PCG": se=s.se_delta.copy(); ref=dt
    t=time.perf_counter(); simple_peel(tb); print("E.coli",m.positions,"PCG %.2fs noPCG %.2fs simple %.2fs"%(ref,dt,time.perf_counter()-t),"max rel se diff",np.nanmax(abs(s.se_delta/se-1)),"n T2a",int((s.test_kind=='T2a').sum()))
