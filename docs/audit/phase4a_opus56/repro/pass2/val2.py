# pass probability of the validation rule at n=20/40 for a truly miscalibrated method
from scipy.stats import binom,norm
def lo(k,n,z=1.96):
    p=k/n; d=1+z*z/n; return max(0,(p+z*z/(2*n)-z*((p*(1-p)+z*z/(4*n))/n)**.5)/d)
for n in (20,40,400):
    print(n,{t:round(sum(binom.pmf(k,n,t) for k in range(n+1) if lo(k,n)<=.05 and k/n<=.1),2) for t in (.05,.1,.15,.2)})
