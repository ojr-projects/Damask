from common import *
rng=np.random.default_rng(77); r=4; P={}; V=[];W=[];G=[]
for i in range(1500):
    t=mk('null',r,True,False,200000,0,rng,gc=.36); m=ipf.ipf(t.counts); f=S.build_null_space_fisher(m.expected,is_palindromic_both_strand=True)
    q=D.post_peel_rao_projections(t.counts,m,f,t.mask,strand_mode='both')
    for a,b in q['templates'].items(): P.setdefault(a,[]).append(b['p'])
    V.append(D.relational_sector_test(t.counts,m,f,r,is_palindromic_both_strand=True)[2])
    z,_=D.lowdin_whiten_wh_scores(t.counts,m.expected,f,True); W.append(D.wh_coordinate_max_scan(z)[1])
print({a:round(float(np.mean(np.array(b)<=.05)),4) for a,b in P.items()},'V4',np.mean(np.array(V)<=.05),'WH',np.mean(np.array(W)<=.05),'se .0056')
