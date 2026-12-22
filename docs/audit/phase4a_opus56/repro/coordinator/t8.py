import dataclasses, numpy as np
from damask import synth, surrogates as S
def arr(c): return max((getattr(c,k.name) for k in dataclasses.fields(c) if isinstance(getattr(c,k.name),np.ndarray) and getattr(c,k.name).dtype==np.uint8),key=lambda a:a.size)
c=synth.generate_iid(1,1_000_000,(.375,.125,.125,.375),seed=1,strand_mode="single")
r=synth.generate_iid(5000,59,(.35,.15,.15,.35),seed=1,strand_mode="single")
for m in range(1,6):
    print("order",m,[ (round(float(np.isin(arr(x),(1,2)).mean()),3),round(float(np.isin(arr(S.generate_local_block_markov_surrogate(x,m,seed=2)),(1,2)).mean()),3)) for x in (c,r)])
