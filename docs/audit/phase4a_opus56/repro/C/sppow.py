from h import *
# n=100 L=60 r=5: null size and power of Level-1 (diffuse/focal r=5 plant ACGTA in 45% of fg)
ms=[Mask((0,1,2,3,4)),Mask((0,1,2,3,5))];R=int(sys.argv[1])
for tag,npl in (("null",0),("plant 45/50 ACGTA",45)):
    out={}
    for i in range(R):
        rng=np.random.default_rng(i);q=iid(rng,100,60)
        for j in range(npl): p=rng.integers(0,55);q[j][p:p+5]=[0,1,2,3,0]
        r=full(corpus(q,[1]*50+[0]*50),ms,99,i,t2b=True)
        for k,v in allp(*r).items(): out[k]=out.get(k,0)+(v<=.05)
    print(tag,R," ".join(f"{k}={v/R:.3f}[{ci(v,R)[0]:.2f},{ci(v,R)[1]:.2f}]" for k,v in out.items()),flush=True)
