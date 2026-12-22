import collections
from damask import pipeline as p
B=collections.Counter();C=collections.Counter()
o=p.run_background_scan;q=p.run_contrast_scan
def rb(corpus,config=None,**k):
    g=config or p.ScanConfig(); r=o(corpus,config,**k); B[(g.explainer,k.get('calibration_mode','none'),bool(k.get('rao_scott')),k.get('multiplicity_mode','holm'),g.sparse_policy,g.strand_mode,g.min_effect_delta0>0,k.get('decomposition') is not None)]+=1; return r
def rc(corpus,config=None,**k):
    r=q(corpus,config,**k); C[(k.get('mode','C1'),k.get('multiplicity_mode'),k.get('decomposition') is not None)]+=1; return r
p.run_background_scan=rb;p.run_contrast_scan=rc
def pytest_sessionfinish(session):
    open('/tmp/claude-1000/s/011430708240/scratchpad/D/spy.txt','w').write(f'background distinct combos {len(B)}\n'+'\n'.join(map(str,sorted(B.items(),key=str)))+f'\ncontrast distinct {len(C)}\n'+'\n'.join(map(str,sorted(C.items(),key=str)))+'\n')
