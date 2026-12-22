from common import *
rng=np.random.default_rng(int(sys.argv[1])); K=int(sys.argv[2])
def run(mk,N,strand,mode):
    ps=[];fw=0;gx=[]
    for _ in range(K):
        x=rng.choice(4,N,p=[.3,.2,.2,.3]).astype(np.uint8); c=Corpus(x,np.array([0,N],dtype=np.int64),("c",),strand)
        q=cal.stratified_q_cmh(c,mk,mode=mode); ps.append(q.p_value); gx.append(q.g2/max(q.df,1))
        w=(cal.e4_gap_stratified_scan if mode=="e4" else cal.stratified_cmh_scan)(c,mk); p=w.p_value; ok=np.isfinite(p); fw+=np.nanmin(p)<.05/ok.sum()
    ps=np.array(ps); ns=4**mk.gaps if mode=="e4" else 8
    print(f"{mode} {mk.positions} {strand} N={N} mean count/cell/stratum={N*(2 if strand=='both' else 1)/ns/4**mk.order:.2f} Q/df={np.mean(gx):.3f} Q@.05={cp(int((ps<.05).sum()),K)} Q@.001={cp(int((ps<.001).sum()),K)} wordFWER.05={cp(int(fw),K)}",flush=True)
for mk,Ns in ((Mask((0,2,5)),(5000,20000,80000)),(Mask((0,2,3,6)),(20000,80000))):
    for N in Ns: run(mk,N,"both" if mk.is_palindromic else "single","e4")
for mk in (Mask((0,1,2,3)),):
    for N in (20000,80000): run(mk,N,"both","gc_cmh")
