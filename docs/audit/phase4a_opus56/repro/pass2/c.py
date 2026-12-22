import sys, time, warnings; warnings.filterwarnings("ignore")
import numpy as np, damask
# run with PYTHONPATH=<repo>/src:<this folder>; most scripts take a dummy first argument, e.g. `python bg.py x iid E2 single 400`
from collections import Counter
from damask import synth, pipeline as P, io, surrogates as S, decomposition as D, calibration as K
from damask.types import ScanConfig, DecompositionConfig, Mask
from damask.masks import str_to_word_code as W
C=io.corpus_from_sequences
T0=time.time(); LIM=50
w=sys.argv[1]; a=sys.argv[2:]
def rng(s): return np.random.default_rng([987654,s])
def ok(): return time.time()-T0<LIM
def u8(x): return x.astype(np.uint8)
M3=[Mask((0,1,2)),Mask((0,1,3)),Mask((0,2,3))]; M4=Mask((0,1,2,3))
def gcseq(r,L,mean=20000,lo=.3,hi=.65):
    gc=np.empty(L); i=0
    while i<L:
        n=int(r.exponential(mean))+1; gc[i:i+n]=r.uniform(lo,hi); i+=n
    g=r.random(L)<gc; b=r.random(L)<.5
    return u8(np.where(g,np.where(b,1,2),np.where(b,0,3)))
def wil(k,n):
    from scipy.stats import beta
    return "%d/%d=%.3f [%.3f,%.3f]"%(k,n,k/max(n,1),0 if k==0 else beta.ppf(.025,k,n-k+1),1 if k==n else beta.ppf(.975,k+1,n-k))
