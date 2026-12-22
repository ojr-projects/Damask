import warnings; warnings.filterwarnings('ignore')
from common import *
from damask import pipeline, io
from damask.types import ScanConfig
from collections import Counter
import sys
def corp(kind,seed,n=100,L=4000):
    rng=np.random.default_rng(seed); X=rng.choice(4,size=(n,L),p=[.25]*4).astype(np.uint8)
    if kind=='motif':  # contiguous 6-mer CACGTT planted ~ every 1000bp
        w=[1,0,1,2,3,3]
        for i in range(n):
            for s in rng.integers(0,L-6,size=L//400): X[i,s:s+6]=w
    if kind=='motif4':
        w=[1,3,0,2]
        for i in range(n):
            for s in rng.integers(0,L-4,size=L//400): X[i,s:s+4]=w
    if kind=='gcdomain':
        st=(np.cumsum(rng.random((n,L))<1/200,axis=1)+rng.integers(0,2,(n,1)))%2
        u=rng.random((n,L)); gc=np.where(st==1,.62,.38); isgc=rng.random((n,L))<gc; b=rng.integers(0,2,(n,L))
        X=np.where(isgc,1+b,3*b).astype(np.uint8)
    if kind=='gcdomain_short':
        st=(np.cumsum(rng.random((n,L))<1/15,axis=1)+rng.integers(0,2,(n,1)))%2
        gc=np.where(st==1,.65,.35); isgc=rng.random((n,L))<gc; b=rng.integers(0,2,(n,L))
        X=np.where(isgc,1+b,3*b).astype(np.uint8)
    return io.corpus_from_sequences([X[i] for i in range(n)],strand_mode='single')
if __name__=='__main__':
  masks4=[Mask(p) for p in [(0,1,2,3),(0,1,2,4),(0,1,3,4),(0,2,3,4),(0,1,2,5),(0,1,3,5),(0,1,4,5),(0,2,3,5),(0,2,4,5),(0,3,4,5)]]
  masks3=[Mask(p) for p in [(0,1,2),(0,1,3),(0,2,3),(0,1,4),(0,2,4),(0,3,4)]]
  masks2=[Mask((0,d)) for d in range(1,7)]
  for kind in ('motif4','motif','gcdomain','gcdomain_short'):
    for ms,nm in ((masks2,'r2'),(masks3,'r3'),(masks4,'r4')):
      for mode in ('none','gc_cmh'):
        cc=Counter(); per=[]
        for s in range(3):
          res=pipeline.run_background_scan(corp(kind,s),ScanConfig(max_span=8,orders=(ms[0].order,),explainer='E2',strand_mode='single'),masks=ms,calibration_mode=mode,decomposition=DecompositionConfig())
          cards=res.decomposition_cards; cc.update(c.regime for c in cards)
          e=np.array([c.epsilon_rms for c in cards]); per.append(round(float(e.std()/max(e.mean(),1e-12)),2))
          sup=words=0
        raw=Counter()
        print(kind,nm,mode,dict(cc),'CV by seed',per,flush=True)
