from common import *
rng=np.random.default_rng(int(sys.argv[2])); K=int(sys.argv[1]); N=400000
for sd in (.03,.08):
  for r in (2,3):
    m=Mask(tuple(range(r))); H={}
    for _ in range(K):
        g=np.repeat(np.clip(rng.normal(.5,sd,N//5000),.2,.8),5000); u=rng.random(N); v=rng.random(N)<.5
        s=np.where(u<g,np.where(v,1,2),np.where(v,0,3)).astype(np.uint8); c=Corpus(s,np.array([0,N],dtype=np.int64),("x",),"single")
        t=counting.count_mask(c,m); f=ipf.ipf(t.counts); F=stats.build_null_space_fisher(f.expected); t1=stats.test_mask_t1(t,f,fisher=F)
        o={"pooled raw":t1.p_value}
        for B in (20,80): o[f"pooled RS B={B}"]=cal.rao_scott_scale_t1(t1,t,counting.count_mask_blocks(c,m,block_size=N//B),F).p_value
        for n in (8,16): 
            q=cal.stratified_q_cmh(c,m,n_strata=n); o[f"Q_CMH {n} strata"]=q.p_value; o[f"Q_CMH {n} strata + RS"]=cal.stratified_q_cmh(c,m,n_strata=n,block_size=5000).p_value
        for k,p in o.items(): H[k]=H.get(k,0)+(p<.05)
    print(f"GC heterogeneity sd={sd} per 5kb, r={r}, N=400k:"); [print("   ",k,cp(int(x),K)) for k,x in H.items()]; sys.stdout.flush()
