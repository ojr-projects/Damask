from h import *
R=int(sys.argv[2]); which=sys.argv[1].split(","); B=199
M34=[Mask(m) for m in [(0,1,2),(0,1,3),(0,2,3),(0,2,5),(0,1,2,3),(0,1,2,4),(0,1,3,4),(0,2,3,6)]]
M2=[Mask((0,1)),Mask((0,3))]
M5=[Mask((0,1,2,3,4)),Mask((0,1,2,4,6)),Mask((0,1,2,3)),Mask((0,1,2))]
Tr=np.random.default_rng(99); TA=.55*Tr.dirichlet([1.]*4,4)+.45/4; TB=.55*Tr.dirichlet([1.]*4,4)+.45/4
def gen(s,rng):
    st="both" if s.endswith("_ds") else "single"; s=s.replace("_ds","")
    if s=="iid_bal": q=iid(rng,200,150); l=[1]*100+[0]*100; m=M2+M34
    if s=="iid_1:5": q=iid(rng,240,150); l=[1]*40+[0]*200; m=M2+M34
    if s=="sparse_r5": q=iid(rng,60,40); l=[1]*30+[0]*30; m=M5
    if s=="vsparse_r5": q=iid(rng,40,25); l=[1]*20+[0]*20; m=M5
    if s=="BF_small4x": q=dup(iid(rng,10,150),4)+iid(rng,200,150); l=[1]*40+[0]*200; m=M2+M34
    if s=="BF_big4x": q=iid(rng,40,150)+dup(iid(rng,50,150),4); l=[1]*40+[0]*200; m=M2+M34
    if s=="BF_bal4x": q=dup(iid(rng,25,150),4)+iid(rng,100,150); l=[1]*100+[0]*100; m=M2+M34
    if s=="lower_bal": q=mk1(rng,100,150,TA)+mk1(rng,100,150,TB); l=[1]*100+[0]*100; m=M34
    if s=="lower_1:5": q=mk1(rng,40,150,TA)+mk1(rng,200,150,TB); l=[1]*40+[0]*200; m=M34
    if s=="lower_BF": q=dup(mk1(rng,10,150,TA),4)+mk1(rng,200,150,TB); l=[1]*40+[0]*200; m=M34
    tile=lambda n,k=4,L=152: [np.tile(x,k) for x in iid(rng,n,L//k)]
    if s=="tan_small": q=tile(40)+iid(rng,200,152); l=[1]*40+[0]*200; m=M2+M34
    if s=="tan_big": q=iid(rng,40,152)+tile(200); l=[1]*40+[0]*200; m=M2+M34
    if s=="tan_bal": q=tile(100)+iid(rng,100,152); l=[1]*100+[0]*100; m=M2+M34
    if s=="tan2_small": q=tile(40,2)+iid(rng,200,152); l=[1]*40+[0]*200; m=M2+M34
    if s=="lower_big1st": q=mk1(rng,40,150,TB)+mk1(rng,200,150,TA); l=[1]*40+[0]*200; m=M34
    return corpus(q,l,st),m
for s in which:
    out={}; kap=[]; t=time.time()
    for i in range(R):
        rng=np.random.default_rng([i,abs(hash(s))%1] ) if 0 else np.random.default_rng(1000003*i+sum(map(ord,s)))
        c,m=gen(s,rng); r=full(c,m,B,i,t2b=False); kap.append((r[0][:,1:]/r[1][:,1:]).mean(1)/r[2])
        for k,v in allp(*r).items(): out[k]=out.get(k,0)+(v<=.05)
    print(f"{s} R={R} B={B} t={time.time()-t:.0f}s kappa={np.round(np.mean(kap,0),2)}")
    for k,v in out.items(): print(f"   {k:12s} {v/R:.3f} [{ci(v,R)[0]:.3f},{ci(v,R)[1]:.3f}]",flush=True)
