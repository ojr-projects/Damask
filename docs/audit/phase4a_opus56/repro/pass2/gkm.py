from c import *
B="/home/oliver/micromamba/envs/gkm/bin"; h=n=h2=0
while ok():
    r=rng(n); h+=S.lsgkm_two_sample_test(C([u8(r.integers(0,4,150)) for _ in range(80)],labels=np.repeat([0,1],40).astype(np.int32)),seed=n,gkm_bin_dir=B)["p_value"]<=.05
    dd=[]
    for _ in range(20):
        y=u8(r.integers(0,4,150))
        for j in range(4): z=y.copy(); z[r.integers(150)]=r.integers(4); dd.append(z)
    h2+=S.lsgkm_two_sample_test(C(dd,labels=np.repeat([0,1],40).astype(np.int32)),seed=n,gkm_bin_dir=B)["p_value"]<=.05; n+=1
print("lsgkm independent null",h,"/",n,"near-duplicate families",h2,"/",n)
