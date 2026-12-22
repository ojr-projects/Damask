from c import *
from damask import contrasts as Q
k,sh=a[0],int(a[1]); h=n=pw=0
while ok():
    r=np.random.default_rng([55,sh,n])
    if k in("k3pair","k3pow"):
        x=[np.tile(u8(r.integers(0,4,100)),4) for _ in range(20)]+[u8(r.integers(0,4,400)) for _ in range(120)]; lab=np.array([2]*20+[1]*60+[0]*60)
        if k=="k3pow":
            for i in range(20,80):
                p=r.choice(130,3,replace=False)*3; x[i][p[:,None]+np.arange(3)]=[0,2,1]
        ps=[]
        for i,j in ((0,1),(0,2),(1,2)):
            q=np.flatnonzero((lab==i)|(lab==j)); c=C([x[t] for t in q],strand_mode="single",labels=(lab[q]==j).astype(np.int32))
            ps.append(np.nanmin(Q.permutation_max_t_c1(c,[M3[0]],n_perm=199,seed=n,stratified=False).word_p_adj[0]))
        h+=3*min(ps)<=.05
        if k=="k3pow": pw+=np.nanmin(Q.permutation_max_t_c1(C(x,strand_mode="single",labels=lab.astype(np.int32)),[M3[0]],n_perm=99,seed=n,stratified=False).word_p_adj[0])<=.05
    else:
        x=[];st=[];lab=[]
        for i in range(60):
            g=r.beta(2,2)*.6+.2
            for l in (0,1):
                y=u8(r.choice(4,400,p=[(1-g)/2,g/2,g/2,(1-g)/2]))
                if k=="c4pow" and l:
                    p=r.choice(130,4,replace=False)*3; y[p[:,None]+np.arange(3)]=[0,2,1]
                x.append(y);st.append(i);lab.append(l)
        c=io.Corpus if False else C(x,strand_mode="single",labels=np.array(lab,np.int32))
        import dataclasses; c=dataclasses.replace(c,strata=np.array(st,np.int32))
        h+=bool(P.scan_contrast(c,ScanConfig(strand_mode="single"),masks=[Mask((0,1)),M3[0]],n_perm=199).rejected.any())
    n+=1
print("PW",k,h,n,"joint3",pw)
