"""Feasibility check for the signature map window size (26 Dec 2026, coordinator, exploratory).

Raw top-order vectors (no shuffle control), upper-case hg38 on chr17, 20, 21, 22 only, 5 kb blocks
split odd/even within each window, projected on the 15 frozen transfer-22 source signatures.
Prints the table quoted in docs/audit/HANDOFF_NEON_MAP.md section 2.
"""
import sys,gzip,json,os
os.environ['OMP_NUM_THREADS']='4'
sys.path.insert(0,'/home/oliver/code/Damask/src')
import numpy as np
from damask import ipf,signature
from pathlib import Path
CH=['chr17','chr20','chr21','chr22']; g={};c=None
for l in gzip.open('/home/oliver/data/chip/_downloads/hg38.fa.gz','rb'):
    if l[:1]==b'>':
        c=l[1:].split()[0].decode(); c=c if c in CH else None
        if c:g[c]=[]
    elif c:g[c].append(l.strip())
code=np.full(256,9,np.int64)
for b,v in zip(b'ACGT',range(4)): code[b]=v
B=5000
rc=lambda k:np.array([int(''.join(str(3-int(d)) for d in reversed(np.base_repr(i,4).zfill(k))),4) for i in range(4**k)])
RC={k:rc(k) for k in(3,4)}
cnt={3:{},4:{}};gc={}
for c in CH:
    a=code[np.frombuffer(b''.join(g[c]),np.uint8)]; n=len(a)//B
    for k in(3,4):
        m=len(a)-k+1; w=np.zeros(m,np.int64); ok=np.ones(m,bool)
        for j in range(k): w=w*4+np.where(a[j:j+m]<4,a[j:j+m],0); ok&=a[j:j+m]<4
        blk=np.arange(m)//B; ok&=blk<n
        cnt[k][c]=np.bincount(blk[ok]*4**k+w[ok],minlength=n*4**k).reshape(n,-1)
    s=a[:n*B].reshape(n,B); gc[c]=(((s==1)|(s==2)).sum(1),(s<4).sum(1))
R=Path('/home/oliver/code/Damask/sandbox/results/transfer22_sources'); sig={4:[],3:[]};nm=[]
for f in sorted(R.glob('*.sig.json')):
    s=signature.load_signature(f); nm.append(s.name.split('_')[0])
    for i,k in enumerate((4,3)): v=s.entries[i].excess_vector; sig[k].append(v/np.linalg.norm(v))
def vec(x,k): # x windows x words, both strands pooled
    x=x+x[:,RC[k]]; ok=x.min(1)>=15
    p=np.log(np.maximum(x,.5)/x.sum(1,keepdims=True)); return np.array([ipf.top_interaction(q.reshape((4,)*k)).ravel() for q in p]),ok
for k in(4,3):
  for W in(100,250,500,1000):
    q=W*1000//B; A=[];O=[];E=[];G=[]
    for c in CH:
        C=cnt[k][c]; n=len(C)//q; C=C[:n*q].reshape(n,q,-1)
        use=C.sum((1,2))>W*1000*.2
        A.append(C.sum(1)[use]);E.append(C[:,::2].sum(1)[use]);O.append(C[:,1::2].sum(1)[use])
        x,y=[z[:n*q].reshape(n,q).sum(1)[use] for z in gc[c]]; G.append(x/y)
    A,E,O=map(np.concatenate,(A,E,O));G=np.concatenate(G)
    VA,ok=vec(A,k);VE,_=vec(E,k);VO,_=vec(O,k); S=np.array(sig[k]).T
    d=lambda V:(V-V[ok].mean(0))@S
    if ok.sum()<10: print(k,W,len(A),'ok',ok.mean().round(2));continue
    r=[np.corrcoef(d(VE)[ok,j],d(VO)[ok,j])[0,1] for j in range(S.shape[1])]
    rg=[abs(np.corrcoef(d(VA)[ok,j],G[ok])[0,1]) for j in range(S.shape[1])]
    print(k,W,'n',len(A),'supported',ok.mean().round(2),'half-half r median',np.median(r).round(2),'range',np.min(r).round(2),np.max(r).round(2),'|r| with GC median',np.median(rg).round(2),'max',np.max(rg).round(2),flush=True)
