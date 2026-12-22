from common import *; import time
# instrument alias rules & run a variant without them
A='''            if dg2 <= g2_exact_tie_tol and _is_margin_adjacent_orbit(
                best_orbit, step_cache[row_i][6]
            ):
                alias_members.add(row_i)
            elif'''
rec=patched_stats([(A,A.replace("alias_members.add(row_i)","alias_members.add(row_i); CNT['tie']+=1")),
 ("                    if diff_max <= 1e-4 * scale_ref:\n","                    CNT['loose_eval']+=1\n                    if diff_max <= 1e-4 * scale_ref:\n                        CNT['loose']+=1\n"),
 ("        if len(alias_members) >= 2:\n","        CNT['steps']+=1; CNT['rank']+=len(set(alias_map.get(best_row,[best_row])))>=2\n        if len(alias_members) >= 2:\n")])
CNT=dict(tie=0,loose=0,loose_eval=0,steps=0,rank=0); rec.CNT=CNT
r=int(sys.argv[1]); pal=sys.argv[2]=="both"; nrep=int(sys.argv[3]); seed=int(sys.argv[4])
rng=np.random.default_rng(seed); mask=Mask(tuple(range(r))); rc=M.build_rc_word_perm(r).astype(int)
n=4**r; codes=np.arange(n); sel=codes[codes<=rc] if pal else codes
out={}
for lab,nm,lam in (("null",0,0),("1motif",1,.5),("2adj",2,.5),("3rand",3,.5)):
  for mu in (20,200):
    same=firstsame=0; T=[0,0]; res={k:[0,0,0,0] for k in ("cur","greedy_postz","unpeeled","peeledset")}; C0=dict(CNT)
    for _ in range(nrep):
        main=[rng.normal(0,.35,(4,)*(r-1)) for _ in range(r)]
        L=sum(np.expand_dims(main[a],a) for a in range(r))
        L=L.ravel()
        if pal: L=.5*(L+L[rc])
        mot=[]
        if nm:
            w=int(rng.integers(n)); mot=[w]
            if nm==2: mot.append(w^int(rng.integers(1,4)))
            if nm==3: mot=[int(x) for x in rng.choice(n,3,replace=False)]
            for w in mot:
                for x in ({w,rc[w]} if pal else {w}): L[x]+=lam
        p=np.exp(L); p*=mu*n/p.sum()
        if pal: f=rng.poisson(p/2); c=f+f[rc]
        else: c=rng.poisson(p)
        tb=MaskCountTable(mask,c.reshape((4,)*r).astype(np.int64),int(c.sum()),int(c.sum()),"both" if pal else "single")
        t=time.perf_counter(); _,s,_=rec.scan_mask_with_peeling(tb); T[0]+=time.perf_counter()-t
        t=time.perf_counter(); z0,zs,steps=simple_peel(tb); T[1]+=time.perf_counter()-t
        a={int(i) for i in np.flatnonzero(s.peel_step>0)}; b={g for q,_ in steps for g in q}
        same+=a==b
        ms={int(np.flatnonzero(sel==min(w,rc[w] if pal else w))[0]) for w in mot}
        al=.05/len(sel); pz=lambda z:2*st.norm.sf(abs(z))
        R={}
        R["cur"]={int(i) for i in np.flatnonzero(s.p_value<al)}
        pg=pz(zs)
        for q,z in steps:
            for g in q: pg[g]=pz(z) if len(q)==1 else np.nan
        R["greedy_postz"]={int(i) for i in np.flatnonzero(pg<al)}
        R["unpeeled"]={int(i) for i in np.flatnonzero(pz(z0)<al)}
        R["peeledset"]={g for q,z in steps for g in q if pz(z)<al and len(q)==1}
        for k,v in R.items():
            res[k][0]+=len(v&ms); res[k][1]+=len(ms); res[k][2]+=bool(v-ms); res[k][3]+=len(v-ms)
    d={k:CNT[k]-C0[k] for k in CNT}
    print(f"r={r} pal={pal} {lab} mu={mu} n={nrep} same_peelset={cp(same,nrep)} t_cur={T[0]/nrep*1e3:.1f}ms t_simple={T[1]/nrep*1e3:.1f}ms alias:{d}")
    for k,v in res.items(): print(f"   {k:13s} power={v[0]/max(1,v[1]):.3f} P(any false)={cp(v[2],nrep)} meanfalse={v[3]/nrep:.2f}",flush=True)
