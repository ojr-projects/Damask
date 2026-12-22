# alternative G8: >=3 rejected masks of the order, majority have SW-axis share>=.5 with common sign; plus C1 contrast & p_min
import warnings; warnings.filterwarnings('ignore')
from pipe import *
from damask import counting
M={2:[Mask((0,d)) for d in range(1,7)],3:[Mask(p) for p in [(0,1,2),(0,1,3),(0,2,3),(0,1,4),(0,2,4),(0,3,4)]],4:[Mask(p) for p in [(0,1,2,3),(0,1,2,4),(0,1,3,4),(0,2,3,4),(0,1,2,5),(0,1,3,5),(0,1,4,5),(0,2,3,5),(0,2,4,5),(0,3,4,5)]]}
for kind in ('motif4','motif','gcdomain','gcdomain_short'):
  for r in (2,3,4):
    a=b=n=0
    for s in range(6):
      c=corp(kind,100+s); cards=[]; sw=[]
      for m in M[r]:
        t=counting.count_mask(c,m); f=ipf.ipf(t.counts.astype(float)); fi=S.build_null_space_fisher(f.expected)
        q=D.post_peel_rao_projections(t.counts,f,fi,m,strand_mode='single'); z=q['templates']['SW_all']['z']; x2=q['chi2_score_adj']; d=3**r
        rej=ss.chi2.sf(x2,d)<=.05/len(M[r]); cards.append((np.sqrt(max(0,x2-d)/t.counts.sum()),rej)); sw.append(((z*z-1)/max(x2-d,1e-9),np.sign(z)) if rej else None)
      if not any(r_ for _,r_ in cards): continue
      n+=1; e=np.array([x[0] for x in cards]); a+=e.std()/e.mean()<=.25
      v=[x for x in sw if x]; g=[x for x in v if x[0]>=.5]
      b+= len(v)>=3 and len(g)>len(v)/2 and abs(sum(x[1] for x in g))==len(g)
    print(kind,r,'corpora with a rejected mask',n,'| CV rule flags',a,'| SW-axis majority rule flags',b,flush=True)
