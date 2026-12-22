import numpy as np, damask
from multiprocessing import Pool
from scipy.stats import mannwhitneyu
from damask import surrogates as S, io
from s4_lsgkm import one
B="/home/oliver/micromamba/envs/gkm/bin/"
def hold(a):
    rep,n=a; r=np.random.default_rng(rep); sq=[r.integers(0,4,size=150).astype(np.uint8) for _ in range(2*n)]; y=np.array([0]*n+[1]*n,np.int8)
    c=io.corpus_from_sequences(sq,labels=y); f0=S._stratified_kfold(y,2,np.random.default_rng(rep))[0]
    o=S._run_lsgkm_oof(c,y,n_folds=2,l=8,k=5,d=3,gkmtrain=B+"gkmtrain",gkmpredict=B+"gkmpredict",timeout_sec=120,rng=np.random.default_rng(rep))
    return mannwhitneyu(o[f0][y[f0]==1],o[f0][y[f0]==0],alternative="greater").pvalue
if __name__=="__main__":
    with Pool(2) as P:
        p=np.array(P.map(hold,[(i,30) for i in range(300)])); print("single hold-out + Mann-Whitney n=30: P(p<=.05)=%.3f P(p<=.01)=%.3f"%((p<=.05).mean(),(p<=.01).mean()),flush=True)
        x=np.array(P.map(one,[(i,40,4) for i in range(40)])); print("4x duplicates, random founder labels: AUC mean %.3f, P(p<=.05)=%.3f"%(x[:,0].mean(),(x[:,1]<=.05).mean()),flush=True)
    r=np.random.default_rng(0); sq=[r.integers(0,4,size=150).astype(np.uint8) for _ in range(20)]+[r.integers(0,4,size=5).astype(np.uint8) for _ in range(4)]
    for i in range(3):
        try: print("short seqs:",S.lsgkm_two_sample_test(io.corpus_from_sequences(sq,labels=[0,1]*12),n_perm=9,seed=i))
        except Exception as e: print("short seqs exc",repr(e)[:300])
