# ONE block-RS for every CMH mode: per-block score = sum over strata, centre once, 2nd-order + F ref, no nu switch, no skipped strata
from common import *; from e3_cmh import gap_tables
def fit(n,r):
    m=ipf.ipf(n); f=stats.build_null_space_fisher(m.expected,zero_tol=1e-11*n.sum()/n.size if m.has_boundary_zeros else 0.); B0=stats.contrast_basis(r); a=f.active_mask
    P=la.solve_triangular(f.chol_inv_fisher,f.eff_basis.T@B0[a],lower=True)
    G=np.zeros((B0.shape[1],n.size)); G[:,a]=B0[a].T@f.eff_basis@la.cho_solve((f.chol_inv_fisher,True),f.eff_basis.T/m.expected.ravel()[a])
    return G,P.T@P
def rs(U,S,w):
    L=la.cholesky(S,lower=True); Z=la.solve_triangular(L,U,lower=True); t=Z.sum(1); Q=t@t; w=w/w.sum(); Z=Z-np.outer(t,w); K=Z.T@Z/(1-w@w); nu=1/(w@w)-1; d=len(S)
    t1=np.trace(K); t2=max(nu*nu/((nu-1)*(nu+2))*((K*K).sum()-t1*t1/nu),t1*t1/d); df=t1*t1/t2; return Q,t1/d,st.f.sf(Q/(t2/t1)/df,df,df*nu)
rng=np.random.default_rng(3); K=int(sys.argv[1]); tand=lambda n:np.tile(rng.integers(0,4,(n//80+1,20),dtype=np.uint8),(1,4)).ravel()[:n]
def go(lab,nseq,L,strata,kind,mk):
    cur=[];new=[];sc=[]
    for _ in range(K):
        c=Corpus(np.concatenate([tand(L) for _ in range(nseq)]),np.arange(nseq+1,dtype=np.int64)*L,tuple(map(str,range(nseq))),"single",strata=strata); r=mk.order
        if kind=="gc":
            b=counting.count_mask_blocks(c,mk,block_unit="sequence",max_blocks=nseq); T=b.block_counts.reshape(nseq,-1).astype(float); U=0;S=0
            for s in np.unique(strata):
                i=strata==s; G,V=fit(T[i].sum(0).reshape((4,)*r),r); S=S+V; X=np.zeros((V.shape[0],nseq)); X[:,i]=G@T[i].T; U=U+X
            w=b.block_windows.astype(float); cur.append(cal.stratified_q_cmh(c,mk,block_size=50000).p_value)
        else:
            subs=[Corpus(c.concat_bases[j*L:(j+1)*L],np.array([0,L],dtype=np.int64),("x",),"single") for j in range(nseq)]
            T=np.stack([gap_tables(s,mk).reshape(4**mk.gaps,-1) for s in subs]); U=0;S=0
            for g in range(T.shape[1]): G,V=fit(T[:,g].sum(0).reshape((4,)*r),r); S=S+V; U=U+G@T[:,g].T
            w=T.sum((1,2)); cur.append(cal.stratified_q_cmh(c,mk,mode="e4",block_size=50000).p_value)
        Q,s_,p=rs(U,S,w); new.append(p); sc.append(s_)
    f=lambda p:" ".join(cp(int((np.array(p)<a).sum()),K) for a in (.05,.01)); print(lab,"| current",f(cur),"| unified",f(new),"mean scale %.2f"%np.mean(sc),flush=True)
go("gc: 7 one-sequence strata",7,45000,np.arange(7,dtype=np.int32),"gc",Mask((0,1,2)))
go("gc: 6 one-seq strata + 1x4",10,45000,np.array([0,1,2,3,4,5,6,6,6,6],dtype=np.int32),"gc",Mask((0,1,2)))
go("gc: 5 strata x 2",10,45000,np.repeat(np.arange(5),2).astype(np.int32),"gc",Mask((0,1,2)))
go("gc: 4 strata x 10",40,10000,np.tile(np.arange(4),10).astype(np.int32),"gc",Mask((0,1,2)))
go("e4 (0,1,3) 20 blocks",20,20000,None,"e4",Mask((0,1,3)))
