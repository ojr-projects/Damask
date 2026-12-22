from h import *
# leverage blow-up: max-T null critical value, dense family alone vs with sparse r=4 mask; power for planted r=3 word
A=[Mask((0,1,2)),Mask((0,1,3))]; Bm=[Mask((0,1,2,3)),Mask((0,1,2,4))]
g0=C._LEVERAGE_GUARD
for tag,p in (("AT-rich(.4/.1)",(.4,.1,.1,.4)),):
  for guard in (1e-10,1e-2):
    C._LEVERAGE_GUARD=guard; cvA=[];cvAB=[];wa=wab=0;R=int(sys.argv[1])
    for i in range(R):
        rng=np.random.default_rng(i);q=iid(rng,100,40,p)
        for j in range(50): s=rng.integers(0,37);q[j][s:s+3]=[1,2,1]
        _,_,_,T=full(corpus(q,[1]*50+[0]*50),A+Bm,99,i)
        q95=lambda X: np.sort(X[:,1:].max(0))[94]
        cvA.append(q95(T[:2]));cvAB.append(q95(T)); o=T[0,0]
        wa+=o>cvA[-1]; wab+=o>cvAB[-1]
    print(f"L=40 {tag} guard={guard}: median 5% crit |z| r=3 only {np.median(cvA):.2f}, +2 sparse r=4 masks {np.median(cvAB):.2f} (max {max(cvAB):.1f}); r=3 mask detection {wa/R:.2f} -> {wab/R:.2f} R={R}",flush=True)
C._LEVERAGE_GUARD=g0
