"""S10 part1b: is the 'oracle-fail' arm a true null? Rung-3 (4^r x 2) contrast with Beta(5,3) vs Beta(3,5) per-seq GC; and an asymmetric design that would fail."""
import numpy as np
from damask import ipf
from itertools import product
def table(a,b,r,rng=np.random.default_rng(0)):
    x,w=np.polynomial.legendre.leggauss(80); g=(x+1)/2; pdf=g**(a-1)*(1-g)**(b-1)*w; pdf/=pdf.sum()
    out=np.zeros((4,)*r)
    for gg,p in zip(g,pdf):
        v=np.array([(1-gg)/2,gg/2,gg/2,(1-gg)/2]); t=v
        for _ in range(r-1): t=np.multiply.outer(t,v)
        out+=p*t
    return out
N=400*150
for lab,(fa,fb),(ba,bb) in [('S10 1b: B(5,3) v B(3,5)',(5,3),(3,5)),('asymmetric var: B(2,2) v B(20,20)',(2,2),(20,20)),('B(5,3) v B(30,50)',(5,3),(30,50))]:
    for r in (2,3):
        n=np.stack([table(ba,bb,r)*N,table(fa,fb,r)*N],-1)
        e=ipf.ipf(n,compute_diagnostics=False,return_log_potentials=False).expected
        print(lab,'r',r,'G2 noncentrality=%.2f on %d df'%(2*(n*np.log(n/e)).sum(),3**r))
