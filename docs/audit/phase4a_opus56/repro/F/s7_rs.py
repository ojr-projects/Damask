import numpy as np, damask, math, sys
from multiprocessing import Pool
from scipy import stats as ss
from damask import stats, ipf, calibration
from damask.types import *
assert 'scratchpad/F' in damask.__file__
m=Mask((0,1,2,3)); c=np.array([-.5,.5,.5,-.5]); sw=np.einsum('i,j,k,l->ijkl',c,c,c,c)
def one(a):
    sd,B,sig=a; r=np.random.default_rng([sd,B]); n=5000; bl=np.empty((B,4,4,4,4),np.int32)
    for b,e in enumerate(r.normal(0,sig,B)):
        p=np.exp(e*16*sw); p/=p.sum(); bl[b]=r.multinomial(n,p.ravel()).reshape(4,4,4,4)
    t=bl.sum(0).astype(float); T=MaskCountTable(mask=m,counts=t,n_windows=int(t.sum()),n_loci=int(t.sum()),strand_mode="single")
    bt=BlockCountTables(mask=m,block_counts=bl,block_windows=np.full(B,n,dtype=np.int64),block_unit="macro_block",n_loci=B*n,strand_mode="single")
    m0=ipf.ipf(t); f=stats.build_null_space_fisher(m0.expected,is_palindromic_both_strand=False); t1=stats.test_mask_t1(T,m0,fisher=f)
    x=calibration.rao_scott_scale_t1(t1,T,bt,f,order="auto",min_nu_second_order=10.)
    return x.p_value, ss.f.sf(x.g2/x.rs_scale/x.df_eff,x.df_eff,B-1), x.df_eff
if __name__=="__main__":
    with Pool(1) as P:
        for B,sig in ((64,.11),(24,.11),(64,0.)):
            v=np.array(P.map(one,[(s,B,sig) for s in range(6000 if B==64 and sig else 3000)],chunksize=50))
            print("B",B,"sigma",sig,"df_eff med %.1f"%np.median(v[:,2]),"n",len(v),{al:("chi2 %.4f"%(v[:,0]<=al).mean(),"F %.4f"%(v[:,1]<=al).mean()) for al in (.05,.0025)},"implied 20-mask FWER chi2 %.3f F %.3f"%(1-(1-(v[:,0]<=.0025).mean())**20,1-(1-(v[:,1]<=.0025).mean())**20),flush=True)
