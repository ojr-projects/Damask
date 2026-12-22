# RS / jackknife calibration on real sequences; N fixed, B varies
from common import *
scen=sys.argv[1]; nrep=int(sys.argv[2]); seed=int(sys.argv[3]); N=int(sys.argv[4]); orders=[int(x) for x in sys.argv[5].split(",")]
strand=sys.argv[6] if len(sys.argv)>6 else "single"
rng=np.random.default_rng(seed); BS=tuple(int(x) for x in os.environ.get('BS','20,40,100').split(','))
def seqgen():
    if scen=="iid": return rng.integers(0,4,N,dtype=np.uint8)
    if scen=="tandem4": # every 20-mer unit repeated 4x
        u=rng.integers(0,4,(N//80+1,20),dtype=np.uint8); return np.repeat(u,4,axis=0).reshape(-1,20).ravel()[:N] if 0 else np.tile(u,(1,4)).ravel()[:N]
    if scen=="patchy": # 10% of 200-bp segments are 20bp x10 tandem arrays
        s=rng.integers(0,4,(N//200,200),dtype=np.uint8); k=rng.random(len(s))<.10
        s[k]=np.tile(rng.integers(0,4,(k.sum(),20),dtype=np.uint8),(1,10)); return s.ravel()
    if scen=="onearray": # iid + ONE 800-bp array (20-mer x40) somewhere
        s=rng.integers(0,4,N,dtype=np.uint8); i=rng.integers(0,N-800); s[i:i+800]=np.tile(rng.integers(0,4,20,dtype=np.uint8),40); return s
    if scen=="power": # tandem4 background, ACGT-like word planted (word code 27 at r=4) genome-wide
        s=np.tile(rng.integers(0,4,(N//80+1,20),dtype=np.uint8),(1,4)).ravel()[:N]
        for i in rng.integers(0,N-4,int(float(os.environ['NPL']))): s[i:i+4]=(0,1,2,3)
        return s
    if scen=="gcblocks": # smooth-ish isochores: GC per 5% chunk ~ N(.5,.04), plus nothing else
        g=np.repeat(np.clip(rng.normal(.5,.04,20),.3,.7),N//20); u=rng.random(N); v=rng.random(N)<.5
        return np.where(u<g,np.where(v,1,2),np.where(v,0,3)).astype(np.uint8)
from collections import defaultdict
H=defaultdict(lambda:[0,0]); al=(.05,.01,.001)
def rec(k,p):
    for a in al: H[k+(a,)][0]+=p<=a; H[k+(a,)][1]+=1
fw=defaultdict(int);hit=defaultdict(int); scales=defaultdict(list)
for rep in range(nrep):
    s=seqgen(); c=Corpus(s,np.array([0,len(s)],dtype=np.int64),("x",),strand)
    for r in orders:
        m=Mask((0,2) if r==2 and strand=="single" else tuple(range(r))) ; tb=counting.count_mask(c,m)
        pal=m.is_palindromic and strand=="both"
        f0=ipf.ipf(tb.counts); F=stats.build_null_space_fisher(f0.expected,is_palindromic_both_strand=pal); t1=stats.test_mask_t1(tb,f0,fisher=F)
        d=F.effective_df; rec((r,0,"raw"),t1.p_value)
        w=stats.score_words_t2b(tb,f0,F); nw=len(w); ok=np.isfinite(w.z_score); sel=w.word_code.astype(int)
        for B in BS:
            bt=counting.count_mask_blocks(c,m,block_size=-(-(len(s)-m.span+1)//B)); assert bt.n_blocks==B
            for o,l in (("auto","cur_auto"),(1,"rs1_chi2"),(2,"rs2_chi2")):
                q=cal.rao_scott_scale_t1(t1,tb,bt,F,order=o); rec((r,B,l),q.p_value)
                if o==1: c1=q.rs_scale; scales[r,B].append(c1)
                if o==2: c2,df2=q.rs_scale,q.df_eff
            nu=B-1
            rec((r,B,"rs1_F(d,d*nu)"),st.f.sf(t1.g2/c1/d,d,d*nu))
            rec((r,B,"rs2_F(df,df*nu)"),st.f.sf(t1.g2/c2/df2,df2,df2*nu))
            ex=f0.expected.ravel(); W=bt.block_windows/bt.block_windows.sum()
            z=la.solve_triangular(F.chol_inv_fisher,F.eff_basis.T@(bt.block_counts.reshape(B,-1)/ex).T,lower=True)
            K=z.T@z; sg=rng.integers(0,2,(1999,B))*2.-1; Q=np.einsum("ij,ij->i",sg@K,sg); rec((r,B,"signflip"),(1+(Q>=K.sum()*(1-1e-12)).sum())/2000)
            jk=cal.block_jackknife_variance(tb,bt,f0,F)
            a=.05/ok.sum(); zz=w.z_score[ok]
            P={"raw":2*st.norm.sf(abs(zz)),"jk_t":jk.p_calibrated[sel][ok],"z/sqrt(c1)":2*st.norm.sf(abs(zz)/math.sqrt(max(c1,1))),"jk_norm":2*st.norm.sf(abs(jk.z_calibrated[sel][ok]))}
            de=jk.design_effect[sel][ok]; dd=(nu*de+20*c1)/(nu+20) # eBayes-shrunk deff, t_{nu+20}
            P["shrunk_t(nu+20)"]=2*st.t.sf(abs(zz)/np.sqrt(dd),nu+20)
            for k,p in P.items(): fw[r,B,k]+=np.nanmin(p)<a; hit[r,B,k]+=bool(r==4 and p[np.flatnonzero(sel[ok]==27)[0]]<a) if r==4 else 0
print(f"## {scen} N={N} nrep={nrep} strand={strand}")
for r in orders:
    print("mean c1:",{B:round(float(np.mean(scales[r,B])),2) for B in BS})
    for k in sorted({k[:3] for k in H if k[0]==r},key=str): print(f" T1 r={r} B={k[1]:3d} {k[2]:16s}"," ".join(f"a={a}:{cp(*H[k+(a,)])}" for a in al))
    for k in [k for k in fw if k[0]==r]: print(f" WORD-FWER.05 r={r} B={k[1]:3d} {k[2]:16s} {cp(fw[k],nrep)} hit27={hit[k]/nrep:.3f}")
