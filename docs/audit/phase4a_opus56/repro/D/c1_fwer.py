from gen import *; import sys,time
kind=sys.argv[1]; reps=int(sys.argv[2]); seed=int(sys.argv[3])
cfg=ScanConfig(max_span=5,orders=(2,3))
modes={'default(max_t)':dict(),'holm':dict(multiplicity_mode='holm'),'tarone':dict(multiplicity_mode='tarone')}
k={m:0 for m in modes}; nr={m:0 for m in modes}; t=time.time()
for i in range(reps):
    rng=np.random.default_rng([seed,i,7]); n=100; L=400
    if kind=='gcmis': s=iid(rng,n,L,np.concatenate([np.clip(rng.normal(.40,.08,n//2),.2,.8),np.clip(rng.normal(.50,.08,n//2),.2,.8)])); lab=np.r_[np.zeros(n//2,int),np.ones(n//2,int)]
    elif kind=='dupclass':  # independent families in each class: label permutation not exchangeable within family
        s=dup(rng,iid(rng,n,L),n//2)+dup(rng,iid(rng,n,L),n//2); lab=np.r_[np.zeros(n//2,int),np.ones(n//2,int)]
    else: s=make(kind,rng,n,L); lab=rng.permutation(np.r_[np.zeros(n//2,int),np.ones(n//2,int)])
    c=corpus_from_sequences(s,labels=lab)
    for m,kw in modes.items():
        r=pipeline.run_contrast_scan(c,cfg,compute_rungs=False,**kw)
        k[m]+=r.rejected.any(); nr[m]+=r.rejected.sum()
for m in modes: print(kind,m,'FWER',cp(int(k[m]),reps),'mean false words',nr[m]/reps,'of',len(r.contrasts),flush=True)
print('sec',time.time()-t)
