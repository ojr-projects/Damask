from h import *
L=int(sys.argv[1]);R=int(sys.argv[2]);out={};K=[]
for i in range(R):
    rng=np.random.default_rng(i); r=full(corpus(iid(rng,100,L),[1]*50+[0]*50),[Mask((0,1,2,3,4))],39,i,t2b=False); K.append((r[0]/r[1]).mean()/r[2][0])
    for k,v in allp(*r).items(): out[k]=out.get(k,0)+(v<=.05)
print(f"null r=5 n=100 L={L} R={R} B=39 kappa={np.mean(K):.2f}"," ".join(f"{k}={v/R:.3f}[{ci(v,R)[0]:.2f},{ci(v,R)[1]:.2f}]" for k,v in out.items()),flush=True)
