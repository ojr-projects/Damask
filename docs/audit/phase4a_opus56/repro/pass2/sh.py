from c import *
k,sh,strat=a[0],int(a[1]),a[2]=="1"; hw=hm=n=0; t=0
while ok():
    r=np.random.default_rng([55,sh,n])
    if k=="tandem": x=[np.tile(u8(r.integers(0,4,40)),4) for _ in range(40)]+[u8(r.integers(0,4,160)) for _ in range(200)]; lab=[1]*40+[0]*200; ms=M3+[M4]
    elif k=="tandL": x=[np.tile(u8(r.integers(0,4,500)),4) for _ in range(40)]+[u8(r.integers(0,4,2000)) for _ in range(200)]; lab=[1]*40+[0]*200; ms=M3+[M4]
    elif k=="plain": x=[u8(r.integers(0,4,160)) for _ in range(240)]; lab=[1]*40+[0]*200; ms=M3+[M4]
    elif k=="k3t": x=[np.tile(u8(r.integers(0,4,100)),4) for _ in range(20)]+[u8(r.integers(0,4,400)) for _ in range(120)]; lab=[2]*20+[1]*60+[0]*60; ms=[M3[0]]
    elif k=="k3p": x=[u8(r.integers(0,4,400)) for _ in range(140)]; lab=[2]*20+[1]*60+[0]*60; ms=[M3[0]]
    c=C(x,strand_mode="single",labels=np.array(lab,np.int32))
    if strat: c0=c
    from damask import contrasts as Q
    if strat:
        import dataclasses
        ne=min(8,max(1,c.n_seqs//20)); c=dataclasses.replace(c,strata=K._equal_width_gc_bins(K._sequence_gc_fractions(c),ne))
    q=Q.permutation_max_t_c1(c,ms,n_perm=99,seed=n,stratified=strat)
    hw+=min(np.nanmin(p) for p in q.word_p_adj)<=.05; hm+=np.nanmin(q.mask_p_adj)<=.05; n+=1
print("SH",k,int(strat),hw,hm,n)
