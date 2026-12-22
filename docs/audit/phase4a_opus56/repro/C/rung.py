from h import *
ms=[Mask((0,1,2)),Mask((0,1,3)),Mask((0,1,2,3))]
# size of rung2 when compositions differ (rung-2 null true), rung1 window vs seq Fisher, and time
r2=[];r1w=[];r1f=[];sat=[];T={True:0,False:0}
for i in range(60):
    rng=np.random.default_rng(i); L=1500 if i%2 else 200
    c=corpus(iid(rng,30,L,(.3,.2,.2,.3))+iid(rng,30,L,(.25,.25,.25,.25)),[1]*30+[0]*30)
    n=corpus(iid(rng,60,L),[1]*30+[0]*30)
    for m in ms:
        tb=C.build_contrast_table(c,m)
        for cr in (True,False):
            t=time.time(); sp=C.count_seq_presence_by_label(c,m) if cr else None
            x=C.test_contrast_c1_mask(tb,compute_rungs=cr,seq_presence_counts=sp)[1]; T[cr]+=time.time()-t
            if cr: r2.append(x.rung2_p)
        tn=C.build_contrast_table(n,m); a=C.test_contrast_c1_mask(tn)[1].rung1_p
        b=C.test_contrast_c1_mask(tn,seq_presence_counts=C.count_seq_presence_by_label(n,m))[1].rung1_p
        r1w.append(a); r1f.append(b); 
        if L==1500 and m.order==3: sat.append(np.mean(b==1))
r2=np.concatenate(r2);r1w=np.concatenate(r1w);r1f=np.concatenate(r1f)
print(f"rung2 size under pure composition shift {np.mean(r2<.05):.3f} n={r2.size}; rung1 window null size {np.mean(r1w<.05):.3f}; rung1 seqFisher null size {np.mean(r1f<.05):.3f}; Fisher p==1 frac at L=1500 r=3: {np.mean(sat):.3f}")
print(f"time per-mask test with rungs {T[True]:.2f}s vs without {T[False]:.2f}s")
