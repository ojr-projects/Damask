from common import *
from damask import pipeline
# (a) E4 / gc_cmh + rao_scott labels; (b) skipped strata deflate rs_scale; (c) 5kb cap
rng=np.random.default_rng(0)
s=np.tile(rng.integers(0,4,(5000,20),dtype=np.uint8),(1,4)).ravel()
c=Corpus(s,np.array([0,len(s)],dtype=np.int64),("x",),"both"); m=[Mask((0,1,3))]
for ex,cm in (("E4","none"),("E4","gc_cmh"),("E2","gc_cmh")):
    a=pipeline.run_background_scan(c,ScanConfig(explainer=ex,orders=(3,),max_span=4,block_size=5000),masks=m,rao_scott=True,calibration_mode=cm)
    b=pipeline.run_background_scan(c,ScanConfig(explainer=ex,orders=(3,),max_span=4,block_size=5000),masks=m,rao_scott=False,calibration_mode=cm)
    print("rao_scott on",ex,cm,"label=",repr(a.calibration_applied),"rs_scale=",a.mask_results[0].rs_scale,"p on/off",a.mask_results[0].p_value,b.mask_results[0].p_value,"word p identical",np.array_equal(a.words.p_value,b.words.p_value,equal_nan=True))
for md in ("e4","e4_gc_cmh","gc_cmh"):
    a=cal.stratified_q_cmh(c,m[0],mode=md,block_size=5000);b=cal.stratified_q_cmh(c,m[0],mode=md)
    print("stratified_q_cmh",md,"rs_scale",a.rs_scale,"df_eff",a.df_eff,"p blocks/noblocks",a.p_value,b.p_value)
def tand(n): return np.tile(rng.integers(0,4,(n//80+1,20),dtype=np.uint8),(1,4)).ravel()[:n]
def corp(ls,strata=None):
    x=[tand(l) for l in ls]; o=np.concatenate([[0],np.cumsum(ls)]).astype(np.int64); return Corpus(np.concatenate(x),o,tuple(map(str,range(len(ls)))),"single",strata=strata)
mk=Mask((0,1,2)); K=int(sys.argv[1])
def run(lab,ls,st_):
    p=[];rs=[];nb=0
    for _ in range(K):
        q=cal.stratified_q_cmh(corp(ls,st_),mk,mode="gc_cmh",block_size=50000); p.append(q.p_value); rs.append(q.rs_scale)
    p=np.array(p); print(lab,"mean rs_scale %.2f"%np.mean(rs),"type-I@.05",cp(int((p<.05).sum()),K),"@.001",cp(int((p<.001).sum()),K),flush=True)
run("strata 6x45kb single-seq + 1 stratum of 4x45kb (tandem x4)",[45000]*10,np.array([0,1,2,3,4,5,6,6,6,6],dtype=np.int32))
run("same, every stratum >=2 seqs                              ",[45000]*10,np.array([0,0,1,1,2,2,3,3,4,4],dtype=np.int32))
run("7 chromosomes as strata, 45kb each                        ",[45000]*7,np.arange(7,dtype=np.int32))
