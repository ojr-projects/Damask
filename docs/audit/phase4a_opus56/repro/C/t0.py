from h import *
rng=np.random.default_rng(1)
ms=[Mask(m) for m in [(0,1),(0,3),(0,1,2),(0,1,3),(0,2,5),(0,1,2,3),(0,1,3,4),(0,2,3,6)]]
for n,L in ((200,200),(60,60)):
    c=corpus(iid(rng,n,L),[1]*(n//2)+[0]*(n//2))
    t=time.time(); G,cc,df,T=full(c,ms,199,0,t2b=False); t1=time.time(); r=full(c,ms,199,0); print(n,L,t1-t,time.time()-t1, allp(*r)); print(df, G.mean(1)/df, (G/cc).mean(1)/df)
