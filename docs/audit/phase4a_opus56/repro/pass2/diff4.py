from c import *
# concatenated tetramers drawn from a pure 4-way-interaction law (margins uniform); amplitude eps at the tetramer grid
kind,eps=a[0],float(a[1])
for L in (10000,50000):
    cn=Counter(); sub=Counter(); t=time.time()
    for s in range(12):
        if time.time()-t>24: break
        r=rng(s+L); 
        if kind=="iso":
            g=r.standard_normal((4,)*4)
            for ax in range(4): g-=g.mean(axis=ax,keepdims=True)
        elif kind=="WC":
            w_=np.full((4,4),-.25); w_[[0,3,1,2],[3,0,2,1]]=.75; g=np.einsum('ad,bc->abcd',w_,w_)
        elif kind=="SW":
            v=np.array([-1,1,1,-1.]); g=np.einsum('a,b,c,d->abcd',v,v,v,v)
        elif kind=="mix":
            v=np.array([-1,1,1,-1.]); g=np.einsum('a,b,c,d->abcd',v,v,v,v); 
        g/=np.sqrt((g**2).mean()); lp=eps*g
        if kind=="mix": lp[0,2,1,2]+=np.log(1+eps*16)
        p=np.exp(lp); p/=p.sum()
        X=[np.array(np.unravel_index(r.choice(256,L//4,p=p.ravel()),(4,)*4)).T.ravel() for _ in range(20)]
        rr=P.scan_background(C([u8(x) for x in X],strand_mode="single"),ScanConfig(strand_mode="single",explainer="E2",block_size=L//4),masks=[M4],decomposition=DecompositionConfig())
        d=rr.decomposition_cards[0]; cn[d.regime]+=1; sub[d.diffuse_subtype]+=1
    print("D4",kind,eps,"bp",L*20,dict(cn),dict(sub),flush=True)
