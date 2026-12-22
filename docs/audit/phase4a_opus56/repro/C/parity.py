from h import *
# pipeline observed T2b (test_contrast_c1_mask screen=1e9) vs identity column of permutation_max_t_c1; g2 likewise
def run(tag,mk,R):
    bad=0;badg=0;n=0;worst=0;worstg=0;ex=None;lt=0; badc=0
    for i in range(R):
        rng=np.random.default_rng(i); c,ms=mk(rng)
        G,cc,df,T=full(c,ms,0,0)
        for j,m in enumerate(ms):
            mr,t=C.test_contrast_c1_mask(C.build_contrast_table(c,m),t2a_screen_z=1e9,compute_rungs=False)
            o=np.sqrt(max(0,t.g2_contrast.max())); p=T[j,0]; n+=1
            d=abs(o-p); 
            if d>1e-6: bad+=1
            if d>worst: worst=d; ex=(i,m.positions,o,p)
            if 0<o-p<1e-6: lt+=1
            dg=abs(mr.g2-G[j,0]); worstg=max(worstg,dg); badg+=dg>1e-6
            badc+= mr.df!=df[j]
    print(f"{tag}: masks={n} |T2b obs-perm|>1e-6: {bad} worst={worst:.3g} ex={ex}; obs>perm by <1e-6: {lt}; G2 mismatch {badg} worst {worstg:.3g}; df obs!=df_s {badc}",flush=True)
M=[Mask(x) for x in [(0,1),(0,1,2),(0,1,3),(0,1,2,3),(0,1,4,5),(0,1,2,3,4)]]
run("dense",lambda r:(corpus(iid(r,40,200),[1]*20+[0]*20,"both"),M),15)
run("sparse",lambda r:(corpus(iid(r,40,25),[1]*20+[0]*20),M),40)
run("sparse_ds",lambda r:(corpus(iid(r,40,25),[1]*20+[0]*20,"both"),M),40)
run("AT-rich sparse",lambda r:(corpus(iid(r,40,40,(.47,.03,.03,.47)),[1]*20+[0]*20,"both"),M),40)
run("fixed-site",lambda r:(corpus([np.r_[x[:10],2,3,x[10:]] for x in iid(r,40,10,(.4,.1,.1,.4))],[1]*20+[0]*20),M),40)
