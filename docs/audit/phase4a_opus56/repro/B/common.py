import os,sys,types as _t,importlib.util,math,warnings
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
sys.path.insert(0,"/home/oliver/code/Damask/src"); sys.dont_write_bytecode=True
import numpy as np, scipy.linalg as la, scipy.stats as st
warnings.filterwarnings("ignore")
from damask import stats,ipf,counting,calibration as cal,synth,masks as M,priors
from damask.types import *
def cp(k,n):
    lo=st.beta.ppf(.025,k,n-k+1) if k else 0.; hi=st.beta.ppf(.975,k+1,n-k) if k<n else 1.
    return f"{k}/{n}={k/n:.4f}[{lo:.4f},{hi:.4f}]"
def patched_stats(repls):
    src=open("/home/oliver/code/Damask/src/damask/stats.py").read()
    for a,b in repls:
        assert src.count(a)==1,(a,src.count(a)); src=src.replace(a,b)
    m=_t.ModuleType("damask.stats_patched"); m.__file__="patched"; sys.modules[m.__name__]=m
    exec(compile(src,"patched","exec"),m.__dict__); return m
def simple_peel(table,prior=None,alpha=1e-4,max_peel=8,mask_idx=0):
    """score-only greedy: argmax|z|, alias = collinear with winner (one mat-vec), blank, refit."""
    obs=np.asarray(table.counts,float); shp=obs.shape; r=obs.ndim
    pal=bool(table.mask.is_palindromic and table.strand_mode=="both")
    rc=M.build_rc_word_perm(r).astype(int); codes=np.arange(obs.size)
    sel=codes[codes<=rc] if pal else codes
    zc=st.norm.isf(alpha/2); act=np.ones(shp,bool); steps=[]; ini=None
    for step in range(max_peel+1):
        m=ipf.ipf(obs,prior=prior,mask=None if not steps else act,init=ini,compute_diagnostics=False,return_log_potentials=False)
        tot=obs[act].sum(); zt=1e-11*tot/act.sum() if m.has_boundary_zeros else 0.
        f=stats.build_null_space_fisher(m.expected,active_mask=act,is_palindromic_both_strand=pal,zero_tol=zt)
        e=m.expected.ravel(); v=f.diag_var; ok=f.active_mask&(v>1e-10*np.maximum(e,1e-300))
        z=np.full(obs.size,np.nan); z[ok]=(obs.ravel()-e)[ok]/np.sqrt(v[ok]); zs=z[sel]
        if step==0: z0=zs.copy()
        if step==max_peel or not np.isfinite(zs).any(): break
        b=int(np.nanargmax(abs(zs)))
        if abs(zs[b])<=zc: break
        Z=np.zeros((f.effective_df,obs.size)); Z[:,f.active_mask]=la.solve_triangular(f.chol_inv_fisher,f.eff_basis.T,lower=True)
        if pal: Z=Z+Z[:,rc]
        Z=Z[:,sel]; n=np.linalg.norm(Z,axis=0); c=np.abs(Z[:,b]@Z)/np.where(n>0,n*n[b],np.inf)
        grp=np.flatnonzero((c>=1-1e-6)&ok[sel])
        steps.append(([int(g) for g in grp],float(zs[b])))
        for g in grp: act.ravel()[sel[g]]=False; act.ravel()[rc[sel[g]] if pal else sel[g]]=False
        ini=m.expected
    return z0,zs,steps
