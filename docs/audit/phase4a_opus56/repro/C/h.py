import os,sys,time,math,warnings
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
sys.path.insert(0,"/home/oliver/code/Damask/src"); sys.dont_write_bytecode=True
import numpy as np
from scipy.stats import beta
from damask import contrasts as C, multiplicity, synth, ipf as I, stats as S
from damask.types import Corpus, Mask
warnings.filterwarnings("ignore")
def corpus(seqs,labels,strand="single"):
    off=np.zeros(len(seqs)+1,np.int64); off[1:]=np.cumsum([len(s) for s in seqs])
    return Corpus(concat_bases=np.concatenate(seqs).astype(np.uint8),offsets=off,seq_ids=tuple(map(str,range(len(seqs)))),strand_mode=strand,labels=np.asarray(labels,np.int64))
def iid(rng,n,L,p=(.25,)*4): return [x for x in rng.choice(4,size=(n,L),p=p)]
def mk1(rng,n,L,T):
    cdf=np.cumsum(T,1); x=np.empty((n,L),int); x[:,0]=rng.integers(0,4,n)
    u=rng.random((n,L))
    for i in range(1,L): x[:,i]=(u[:,i,None]>cdf[x[:,i-1]]).sum(1).clip(0,3)
    return [r for r in x]
def dup(seqs,k):  # each unique sequence repeated k times
    return [s for s in seqs for _ in range(k)]
_draw0=C._draw_binary_permutations
def full(corp,masks,B,seed,t2b=True):
    """obs in column 0. returns G2[m,1+B], c[m,1+B], df[m], T2b[m,1+B], pipeline Level-1 p per mask"""
    lab=np.asarray(corp.labels)
    def draw(labels,n_perm,seed,strata,stratified):
        p=_draw0(labels,n_perm-1,seed,strata,stratified) if n_perm>1 else np.empty((len(labels),0),np.uint8)
        return np.concatenate([labels.astype(np.uint8)[:,None],p],1)
    rec=[]; wh=C.wilson_hilferty_g2_z
    def wh2(g,c,df): rec.append((np.array(g),np.array(c)*np.ones(len(g)),df)); return wh(g,c,df)
    C._draw_binary_permutations=draw; C.wilson_hilferty_g2_z=wh2
    try:
        C.permutation_max_t_c1(corp,masks,n_perm=B+1,seed=seed,stratified=False,stat="g2_mask_z")
        T=None
        if t2b: _,T=C.permutation_max_t_c1(corp,masks,n_perm=B+1,seed=seed,stratified=False,stat="t2b",return_perm_matrix=True)
    finally: C._draw_binary_permutations=_draw0; C.wilson_hilferty_g2_z=wh
    return np.array([r[0] for r in rec]),np.array([r[1] for r in rec]),np.array([r[2] for r in rec]),T
def pval(Z):  # maxT global p, column 0 obs
    m=Z.max(0); return (1+np.sum(m[1:]>=m[0]))/(Z.shape[1])
def allp(G,c,df,T):
    WH=C.wilson_hilferty_g2_z; M,B1=G.shape; o={}
    zp=np.array([WH(G[i],c[i],df[i]) for i in range(M)])
    o["fixed_BF"]=pval(zp)
    zs=zp.copy()
    for i in range(M):
        resc=G[i,1:]*c[i,0]/c[i,1:]; zs[i,0]=WH(np.array([G[i,0]]),resc.mean()/df[i],df[i])[0]
    o["pipeline"]=pval(zs)
    o["rawG2_WH"]=pval(np.array([WH(G[i],1.0,df[i]) for i in range(M)]))
    o["G2/df"]=pval(G/df[:,None])
    o["G2/mean"]=pval(G/G.mean(1,keepdims=True))
    o["(G2-mu)/sd"]=pval((G-G.mean(1,keepdims=True))/G.std(1,keepdims=True))
    U=G/c; o["U=G2/c (U-mu)/sd"]=pval((U-U.mean(1,keepdims=True))/U.std(1,keepdims=True))
    s=np.sort(G,1); pm=np.array([(B1-np.searchsorted(s[i],G[i],side='left'))/B1 for i in range(M)])
    o["minp"]=pval(-pm)
    if T is not None: o["T2b"]=pval(T); o["T2b/sqrt(c_BF)"]=pval(T/np.sqrt(c))
    return o
def ci(k,n): return (beta.ppf(.025,k,n-k+1) if k else 0., beta.ppf(.975,k+1,n-k) if k<n else 1.)
