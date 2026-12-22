# Suspect 2: downsampling_stability_check vs its own closed form
import numpy as np
from damask import decomposition as D
rng=np.random.default_rng(0); n=0; same=0; dec=[]
for i in range(400):
    r=int(rng.integers(2,5)); N=int(10**rng.uniform(3,7)); k=4**r
    p=np.exp(rng.normal(0,rng.choice([0,.01,.03,.1,.3]),k)); p/=p.sum()
    o=rng.multinomial(N,p).reshape((4,)*r)
    from damask import ipf
    e=np.asarray(ipf.ipf(o.astype(float)).expected); a=o>0
    g=2*np.sum(o[a]*np.log(o[a]/e[a])); df=3**r
    for d0 in (0.03,0.0):
        ds=D.downsampling_stability_check(o,delta0_mask=d0)
        eps=D.mask_rms_effect_size(g,df,N)
        dec.append((d0,ds,eps>d0))
a=np.array(dec,float)
for d0 in (0.03,0.0):
    s=a[a[:,0]==d0]; print("delta0",d0,"n",len(s),"stable",int(s[:,1].sum()),"eps>d0",int(s[:,2].sum()),"disagree",int((s[:,1]!=s[:,2]).sum()))
