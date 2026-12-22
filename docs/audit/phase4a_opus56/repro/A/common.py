import numpy as np, sys, os
from scipy import stats as ss, optimize
from damask import decomposition as D, ipf, stats as S
from damask.masks import build_rc_word_perm
from damask.types import Mask, MaskCountTable, DecompositionConfig
MASKS={2:Mask((0,3)),3:Mask((0,1,2)),4:Mask((0,1,2,3)),5:Mask((0,1,2,3,4))}
CAP={}
_orig=D._build_card_from_state
def _wrap(**k):
    c=_orig(**k)
    CAP.clear(); CAP.update(df_res=int(k['post_fisher'].effective_df),k=k)
    return c
D._build_card_from_state=_wrap
def basis(r,pal): return D.build_tau_adapted_wh_basis(r,pal)
def base_p(r,gc):
    b=np.array([(1-gc)/2,gc/2,gc/2,(1-gc)/2]); p=b
    for _ in range(r-1): p=np.kron(p,b)
    return p
def pattern(kind,r,pal,rng):
    n=4**r; rc=build_rc_word_perm(r).astype(int)
    def sym(u): return u+u[rc]*(rc!=np.arange(n)) if pal else u
    if kind=='null': return np.zeros(n)
    if kind in('word','word_neg'):
        a=rng.integers(n); u=np.zeros(n); u[a]=1.; u=np.maximum(u,u[rc]) if pal else u; return u if kind=='word' else -u
    if kind=='two':
        while True:
            a,b=rng.integers(n,size=2)
            dig=lambda x:np.array([(x>>(2*i))&3 for i in range(r)])
            dh=min((dig(x)!=dig(b)).sum() for x in ([a,rc[a]] if pal else [a]))
            if dh>=2: break
        u=np.zeros(n); u[[a,b]]=1.; return np.maximum(u,u[rc]) if pal else u
    if kind=='SW': return D._wh_kron_vec((0,)*r)*2**r
    if kind=='WC':
        if r==2: return D._build_pairwise_wc_vector(2)
        return D._build_r4_stack_templates()[0]
    if kind=='iso':
        B=basis(r,pal); return B@rng.standard_normal(B.shape[1])
    if kind=='WWWW':   # IUPAC enrichment: indicator all in {A,T}
        w=np.array([1.,0,0,1.]); v=w
        for _ in range(r-1): v=np.kron(v,w)
        return v
def g2_exact(p,q0,r,pal,contrast,N):
    if contrast: t=np.stack([N*q0,N*p],-1).reshape((4,)*r+(2,))
    else: t=(N*p).reshape((4,)*r)
    m=ipf.ipf(t,compute_diagnostics=False,return_log_potentials=False).expected
    g=2*np.sum(np.where(t>0,t*np.log(np.where(t>0,t,1)/m),0))
    return g*(0.5 if pal else 1)*(2 if pal else 1) # per n_loci: fold doubles counts, G2 halves
def tilt(u,p0,s): 
    p=p0*np.exp(s*(u-u.max() if s*u.max()>50 else u)); return p/p.sum()
def solve(u,p0,r,pal,contrast,N,ncp):
    f=lambda s:g2_exact(tilt(u,p0,s),p0,r,pal,contrast,N)-ncp
    hi=1e-3
    while f(hi)<0:
        hi*=2
        if hi>1e3: return None
    return tilt(u,p0,optimize.brentq(f,0,hi,rtol=1e-3))
def mk(kind,r,pal,contrast,N,ncp,rng,gc=None):
    gc=rng.choice([.5,.36]) if gc is None else gc
    p0=base_p(r,gc); 
    if kind=='null': p=p0
    elif kind=='mix':  # word 60% + SW 40% of ncp, sequential tilts
        p=solve(pattern('SW',r,pal,rng),p0,r,pal,contrast,N,.4*ncp)
        q=solve(pattern('word',r,pal,rng),p0,r,pal,contrast,N,.6*ncp)
        if p is None or q is None: return None
        p=p*q/p0; p/=p.sum()
    else:
        p=solve(pattern(kind,r,pal,rng),p0,r,pal,contrast,N,ncp)
        if p is None: return None
    rc=build_rc_word_perm(r).astype(int)
    def draw(p):
        x=rng.multinomial(N,p).astype(float); return x+x[rc] if pal else x
    if contrast: x=np.stack([draw(p0),draw(p)],-1).reshape((4,)*r+(2,))
    else: x=draw(p).reshape((4,)*r)
    n=int(x.sum())
    return MaskCountTable(mask=MASKS[r],counts=x,n_windows=n,n_loci=N*(2 if contrast else 1),strand_mode='both' if pal else 'single',label_levels=('0','1') if contrast else None)
def card(t,cfg=None,**kw):
    f=D.decompose_contrast_mask if t.label_levels else D.decompose_background_mask
    return f(t,config=cfg or DecompositionConfig(),**kw)
