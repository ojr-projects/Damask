from c import *
# null error rate of the default scan_background: any word rejected; any mask p_adj <= .05
null,ex,strand,R=a[0],a[1],a[2],int(a[3]); hw=hm=n=0; ms=M3+[M4,Mask((0,1,3,4))]
for s in range(R):
    if not ok(): break
    r=rng(s)
    if null=="iid": x=[u8(r.integers(0,4,50000)) for _ in range(20)]
    elif null=="iso": x=[gcseq(r,1_000_000)]
    elif null=="tand": x=[np.concatenate([np.tile(u8(r.integers(0,4,2500)),4) for _ in range(100)])]
    elif null=="isotand": x=[np.concatenate([np.tile(gcseq(r,2500,lo=g,hi=g+1e-9),4) for g in np.repeat(r.uniform(.3,.65,25),4)])]
    elif null=="local": y=u8(r.integers(0,4,1_000_000)); y[300000:310000]=np.tile(u8(r.integers(0,4,50)),200); x=[y]
    elif null=="few": x=[np.concatenate([np.tile(u8(r.integers(0,4,2500)),4) for _ in range(50)])]
    elif null=="mk1": c,_,_=synth.generate_markov(1,1_000_000,order=1,dirichlet_alpha=2.,seed=77000+s,strand_mode="single"); x=[c.seq_view(0)]
    res=P.scan_background(C(x,strand_mode=strand),ScanConfig(strand_mode=strand,explainer=ex),masks=ms,decomposition=DecompositionConfig())
    hw+=bool(res.rejected.any()); hm+=any(d.p_mask_adj<=.05 for d in res.decomposition_cards); n+=1
print("BG",null,ex,strand,"word",wil(hw,n),"mask",wil(hm,n))
