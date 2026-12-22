from h import *
# very sparse nulls, Level-1 only (no T2b), B=99
B=99
for tag,n,L,ms in (("n=40 L=25 r=4,5",40,25,[(0,1,2,3,4),(0,1,2,3)]),("n=100 L=30 r=5",100,30,[(0,1,2,3,4),(0,1,2,4,5)]),("n=100 L=30 r=3,4,5",100,30,[(0,1,2),(0,1,2,3),(0,1,2,3,4)])):
    R=int(sys.argv[1]); out={};K=[];t=time.time()
    for i in range(R):
        rng=np.random.default_rng(i+31*n); c=corpus(iid(rng,n,L),[1]*(n//2)+[0]*(n//2))
        r=full(c,[Mask(m) for m in ms],B,i,t2b=False); K.append((r[0][:,1:]/r[1][:,1:]).mean(1)/r[2])
        for k,v in allp(*r).items(): out[k]=out.get(k,0)+(v<=.05)
    print(tag,f"R={R} t={time.time()-t:.0f}s kappa={np.round(np.mean(K,0),2)}"," ".join(f"{k}={v/R:.3f}[{ci(v,R)[0]:.3f},{ci(v,R)[1]:.3f}]" for k,v in out.items()),flush=True)
