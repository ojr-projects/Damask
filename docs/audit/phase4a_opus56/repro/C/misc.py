from h import *
from scipy.stats import chi2,kstest
R=int(sys.argv[1])
# K=3 null: Holm FWER dense/sparse/overdispersed + p-uniformity of T1 and T2a/T2b
def k3(tag,gen,ms,R):
    f=0;tp=[];lam=[];rej1=0
    for i in range(R):
        rng=np.random.default_rng(i+5); q,l,st=gen(rng);c=corpus(q,l,st);P=[]
        for m in ms:
            mr,t=C.test_contrast_c1_mask(C.build_contrast_table(c,m),compute_rungs=False); P.append(t.rung3_p); tp.append(mr.p_value)
        P=np.concatenate(P); f+=multiplicity.holm_adjust(P,alpha=.05)[1].any(); lam.append(np.mean(P<.05))
    tp=np.array(tp); print(f"{tag}: Holm FWER {f/R:.3f}[{ci(f,R)[0]:.3f},{ci(f,R)[1]:.3f}] R={R}; word p<.05 frac {np.mean(lam):.3f}; T1 p<.05 {np.mean(tp<.05):.3f}",flush=True)
M=[Mask((0,1,2)),Mask((0,1,3))]
k3("K3 dense",lambda r:(iid(r,60,400),[0,1,2]*20,"single"),M,R)
k3("K3 dense pal both",lambda r:(iid(r,60,400),[0,1,2]*20,"both"),[Mask((0,1,2)),Mask((0,1,4,5))],R)
k3("K3 sparse r=4,5",lambda r:(iid(r,60,30),[0,1,2]*20,"single"),[Mask((0,1,2,3)),Mask((0,1,2,3,4))],R)
k3("K3 4x-dup overdispersed",lambda r:(dup(iid(r,60,200),4),list(np.repeat([0,1,2]*20,4)),"single"),M,R)
# rung: irreducible_rung==3 under null vs maxT reject
n=irr=0
for i in range(30):
    rng=np.random.default_rng(i); c=corpus(iid(rng,100,200),[1]*50+[0]*50)
    for m in M:
        t=C.test_contrast_c1_mask(C.build_contrast_table(c,m),seq_presence_counts=C.count_seq_presence_by_label(c,m))[1]; n+=len(t); irr+=(t.irreducible_rung>0).sum()
print(f"irreducible_rung>0 on pure null words: {irr/n:.3f} (n={n})")
# E4 contrast null size
for tag,m,st in (("gapped single",Mask((0,1,3)),"single"),("pal gapped both",Mask((0,1,3,4)),"both"),("pal g=2 both",Mask((0,1,4,5)),"both")):
    p=[]
    for i in range(R):
        rng=np.random.default_rng(i); c=corpus(iid(rng,60,1500),[0,1]*30,st); r=C.e4_gap_stratified_contrast_c1(c,m); p.append(r.p_value)
    p=np.array(p);k=int((p<.05).sum()); print(f"E4 {tag}: size {k/R:.3f}[{ci(k,R)[0]:.3f},{ci(k,R)[1]:.3f}] KS p={kstest(p,'uniform').pvalue:.3f}",flush=True)
