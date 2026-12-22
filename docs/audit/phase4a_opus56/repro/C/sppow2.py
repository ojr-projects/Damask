from h import *
import types
src=open('power.py').read().split('def diffuse')[1].split('out={}')[0]; exec("SW=0\ndef diffuse"+src)
ms=[Mask((0,1,2,3)),Mask((0,1,2,3,5))];out={};R=100
for i in range(R):
    rng=np.random.default_rng(i); q=diffuse(rng,50,60,.24)+iid(rng,50,60)
    r=full(corpus(q,[1]*50+[0]*50),ms,99,i,t2b=False)
    for k,v in allp(*r).items(): out[k]=out.get(k,0)+(v<=.05)
print("diffuse r=4 + sparse r=5 mask, n=100 L=60",R," ".join(f"{k}={v/R:.3f}[{ci(v,R)[0]:.2f},{ci(v,R)[1]:.2f}]" for k,v in out.items()),flush=True)
