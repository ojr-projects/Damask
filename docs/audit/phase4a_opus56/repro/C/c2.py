from h import *
# C2 vs C1 (asymptotic Holm, T2a default) null FWER and planted power as fn of bg/fg ratio
R=int(sys.argv[2]); ratio=int(sys.argv[1]); masks=[Mask(m) for m in [(0,1,2),(0,1,3),(0,1,2,3)]]
nf=20;L=500
def scan(c):
    lab=np.asarray(c.labels); p1=[];p2=[]; F=C._subset_corpus(c,np.flatnonzero(lab==1));Bk=C._subset_corpus(c,np.flatnonzero(lab==0)); tz=[]
    d1=[];d2=[]
    for m in masks:
        _,t=C.test_contrast_c1_mask(C.build_contrast_table(c,m),compute_rungs=False); p1.append(t.rung3_p)
        _,w,_=C.test_contrast_c2_prior(C.counting.count_mask(F,m),C.counting.count_mask(Bk,m)); p2.append(w.p_value)
    return np.concatenate(p1),np.concatenate(p2)
k1=k2=k2c=0;w1=w2=w2c=0; lam1=[];lam2=[]
from scipy.stats import chi2
infl=1+1/ratio
for i in range(R):
    rng=np.random.default_rng(i*7+ratio)
    s=iid(rng,nf*(1+ratio),L); lab=[1]*nf+[0]*(nf*ratio)
    p1,p2=scan(corpus(s,lab)); p2c=chi2.sf(chi2.isf(p2,1)/infl,1)
    h=lambda p: bool(multiplicity.holm_adjust(p,alpha=.05)[1].any())
    k1+=h(p1);k2+=h(p2);k2c+=h(p2c)
    lam1.append(np.nanmedian(chi2.isf(p1,1))/.4549);lam2.append(np.nanmedian(chi2.isf(p2,1))/.4549)
    # plant ACGT (idx 27 in r=4) in fg, ~54 copies
    for q in rng.choice(nf*(L-4),44,replace=False): s[q//(L-4)][q%(L-4):q%(L-4)+4]=[0,1,2,3]
    p1,p2=scan(corpus(s,lab)); p2c=chi2.sf(chi2.isf(p2,1)/infl,1)
    a=64+64+27
    w1+=multiplicity.holm_adjust(p1,alpha=.05)[1][a];w2+=multiplicity.holm_adjust(p2,alpha=.05)[1][a];w2c+=multiplicity.holm_adjust(p2c,alpha=.05)[1][a]
f=lambda k:f"{k/R:.3f}[{ci(k,R)[0]:.3f},{ci(k,R)[1]:.3f}]"
print(f"bg/fg={ratio} R={R} FWER C1 {f(k1)} C2 {f(k2)} C2/(1+1/ratio) {f(k2c)} | lambdaGC C1 {np.mean(lam1):.3f} C2 {np.mean(lam2):.3f} | power C1 {f(w1)} C2 {f(w2)} C2corr {f(w2c)}",flush=True)
