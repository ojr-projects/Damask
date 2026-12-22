from h import *
which=sys.argv[1]; R=int(sys.argv[2]); B=199
ms=[Mask(m) for m in [(0,1),(0,3),(0,1,2),(0,1,3),(0,2,3),(0,2,5),(0,1,2,3),(0,1,2,4),(0,1,3,4),(0,2,3,6)]]
SW=np.array([-1,1,1,-1])
def diffuse(rng,n,L,e):
    s=rng.integers(0,2,(n,L))*2-1; u=rng.random((n,L))
    for i in range(3,L): s[:,i]=np.where(u[:,i]<.5+e/2,1,-1)*s[:,i-1]*s[:,i-2]*s[:,i-3]
    pick=rng.integers(0,2,(n,L)); return [x for x in np.where(s>0,np.where(pick,1,2),np.where(pick,0,3))]
out={}
nf,nb=(100,100) if "bal" in which else (40,200)
for i in range(R):
    rng=np.random.default_rng(77+i); L=150
    if "diffuse" in which: q=diffuse(rng,nf,L,.10 if nf==100 else .13)+iid(rng,nb,L)
    else:
        q=iid(rng,nf+nb,L)
        for j in rng.choice(nf,40 if nf==100 else 22,replace=False): p=rng.integers(0,L-4); q[j][p:p+4]=[0,1,2,3]
    r=full(corpus(q,[1]*nf+[0]*nb),ms,B,i)
    a=allp(*r); 
    m2=max(1,0)
    for k,v in a.items(): out[k]=out.get(k,0)+(v<=.05)
print(which,R," ".join(f"{k}={v/R:.3f}[{ci(v,R)[0]:.2f},{ci(v,R)[1]:.2f}]" for k,v in out.items()),flush=True)
