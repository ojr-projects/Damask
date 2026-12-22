import warnings; warnings.filterwarnings('ignore')
from types import SimpleNamespace as NS
from common import *
rng=np.random.default_rng(6)
def flag(ncps,df,N):
    g=ss.ncx2.rvs(df,ncps,random_state=rng); return D.check_g8_exchangeability([NS(epsilon_rms=np.sqrt(max(0,x-df)/N)) for x in g])['exchangeable']
print('P(flagged compositional) by CV<=.25; M masks, all truly equal eps')
for df in (9,81):
  for M in (2,10):
    for ncp in (10,20,40,100,1000): print(df,M,ncp,np.mean([flag(np.full(M,float(ncp)),df,1e6) for _ in range(1000)]))
print('unequal: eps ratio 1.6 (ncp ratio 2.56), M=2, huge N:',np.mean([flag(np.array([1e4,2.56e4]),81,1e6) for _ in range(300)]))
print('10 masks, eps uniform on [0.6,1.4] x mean (truly heterogeneous), ncp~1e4',np.mean([flag(1e4*rng.uniform(.6,1.4,10)**2,81,1e6) for _ in range(500)]))
