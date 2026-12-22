from h import *
B=99
for n,L,ms in ((100,60,[(0,1,2,3,4)]),(100,30,[(0,1,2,3,4)]),(40,30,[(0,1,2,3,4)]),(40,25,[(0,1,2,3)])):
    t=time.time();rng=np.random.default_rng(0); c=corpus(iid(rng,n,L),[1]*(n//2)+[0]*(n//2))
    r=full(c,[Mask(m) for m in ms],B,0,t2b=False); print(n,L,ms,round(time.time()-t,2),"kappa",(r[0][:,1:]/r[1][:,1:]).mean()/r[2],"mean c",r[1].mean(),"G2/df",r[0].mean()/r[2],flush=True)
