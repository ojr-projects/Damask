import numpy as np
from damask import decomposition as D, ipf
rng=np.random.default_rng(1); v=np.array([1,-1,-1,1])/2.
u=np.einsum('i,j,k->ijk',v,v,v); u/=np.sqrt((u**2).mean()); eps=.1
p=np.exp(eps*u); p/=p.sum(); N=200000
for c in (1,2,4):
    e=[];f=[]
    for _ in range(100):
        o=c*rng.multinomial(N//c,p.ravel()).reshape(4,4,4).astype(float)
        m=np.asarray(ipf.ipf(o).expected); g=2*np.sum(o*np.log(o/m))
        e.append(D.mask_rms_effect_size(g,27,N,cal_scale=c)); f.append(np.sqrt(max(0,g-c*27)/N))
    print("overdispersion",c,"true eps .1  current",round(np.mean(e),4)," (G2-c*df)/N form",round(np.mean(f),4))
