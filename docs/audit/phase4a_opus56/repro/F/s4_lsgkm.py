import numpy as np, damask, time,sys
from multiprocessing import Pool
from damask import surrogates as S, io
assert 'scratchpad/F' in damask.__file__
def one(a):
    rep,n,dup=a; r=np.random.default_rng(rep)
    if dup==1:
        sq=[r.integers(0,4,size=150).astype(np.uint8) for _ in range(2*n)]; lab=[0]*n+[1]*n
    else:
        fam=[r.integers(0,4,size=150).astype(np.uint8) for _ in range(2*n//dup)]; sq=[x for x in fam for _ in range(dup)]
        lf=[0]*(n//dup)+[1]*(n//dup); lab=[l for l in lf for _ in range(dup)]
    d=S.lsgkm_two_sample_test(io.corpus_from_sequences(sq,labels=lab),n_perm=199,seed=rep); return d['auc'],d['p_value']
if __name__=="__main__":
    with Pool(2) as P:
        for n,dup,R in ((30,1,300),(100,1,200),(40,4,30)):
            t=time.time(); x=np.array(P.map(one,[(i,n,dup) for i in range(R)]))
            print("n/class",n,"dup",dup,"reps",R,"AUC mean %.3f sd %.3f"%(x[:,0].mean(),x[:,0].std()),"P(p<=.05)=%.3f P(p<=.01)=%.3f"%((x[:,1]<=.05).mean(),(x[:,1]<=.01).mean()),"%.0fs"%(time.time()-t),flush=True)
    r=np.random.default_rng(0); sq=[r.integers(0,4,size=150).astype(np.uint8) for _ in range(20)]+[r.integers(0,4,size=5).astype(np.uint8) for _ in range(4)]
    try: print("short seqs:",S.lsgkm_two_sample_test(io.corpus_from_sequences(sq,labels=[0,1]*12),n_perm=9))
    except Exception as e: print("short seqs exc",repr(e)[:300])
