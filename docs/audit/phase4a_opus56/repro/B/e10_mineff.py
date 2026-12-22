from common import *
from damask import pipeline
rng=np.random.default_rng(5); K=int(sys.argv[1]); N=80000; m=[Mask((0,1,2,3))]
for B in (10,20,40):
    r={0.:0,1e-6:0,.05:0}
    for _ in range(K):
        s=np.tile(rng.integers(0,4,(N//80,20),dtype=np.uint8),(1,4)).ravel(); c=Corpus(s,np.array([0,N],dtype=np.int64),("x",),"single")
        for d in r:
            a=pipeline.run_background_scan(c,ScanConfig(explainer="E2",orders=(4,),max_span=4,strand_mode="single",block_size=N//B,min_effect_delta0=d),masks=m,calibration_mode="block_jackknife"); r[d]+=bool(a.rejected.any())
    print(f"pipeline block_jackknife, tandem x4 null, r=4, B={B}: Holm FWER.05 by min_effect_delta0:",{d:cp(k,K) for d,k in r.items()},flush=True)
