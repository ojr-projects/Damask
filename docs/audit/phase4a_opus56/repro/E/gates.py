"""P(a method with TRUE per-family error exactly 5% passes each gate) at the gate's n (independent-binomial)."""
from scipy.stats import binom, beta
hi=lambda k,n: 1. if k>=n else beta.ppf(.975,k+1,n-k)
lo=lambda k,n: 0. if k<=0 else beta.ppf(.025,k,n-k+1)
def cap(n,f): 
    ok=[k for k in range(n+1) if f(k,n)]; return max(ok) if ok else -1
s1=lambda k,n: k/n<=.08 and lo(k,n)<=.05
up=lambda u:(lambda k,n: hi(k,n)<=u)
G=[("S1/S7 point<=.08&lo<=.05",200,s1),("  same",240,s1),("  same (1B BJ)",250,s1),("  same",400,s1),("  same",800,s1),
("S5 pooled hi<=.15",50,up(.15)),("S5 per-arm fwer<=.10",10,lambda k,n:k/n<=.10),
("S6 lattice hi<=.10",300,up(.10)),("S6 segdup hi<=.20",40,up(.20)),
("S8 null lo<=.05&hi<=.12",300,lambda k,n: lo(k,n)<=.05 and hi(k,n)<=.12),
("S9 stress hi<=.12",200,up(.12)),("S10 PASS hi<=.12",100,up(.12)),("S10 PASS hi<=.12",80,up(.12)),("S10 PASS hi<=.12",200,up(.12)),("S2 E4 hi<=.10",450,up(.10))]
for nme,n,f in G:
    k=cap(n,f); print(f"{nme:28s} n={n:4d} kmax={k:3d}  P(pass|.05)={binom.cdf(k,n,.05):.3f}  P(pass|.0975)={binom.cdf(k,n,.0975):.3f}  P(pass|.10)={binom.cdf(k,n,.10):.3f}  P(pass|.15)={binom.cdf(k,n,.15):.3f}")
