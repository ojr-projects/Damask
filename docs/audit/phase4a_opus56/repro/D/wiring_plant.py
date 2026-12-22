from gen import *
def seqs(seed,n=200,L=1000): return iid(np.random.default_rng(seed),n,L)
def plant(ss,rng,mask,word,rate):
    for s in ss:
        for t in rng.integers(0,len(s)-mask[-1],int(rate*len(s))):
            for p,b in zip(mask,word): s[t+p]=b
    return ss
