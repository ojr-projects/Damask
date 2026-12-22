import sys; sys.path.insert(0,'/tmp/claude-1000/s/011430708240/scratchpad/A')
from common import *
rng=np.random.default_rng(3)
# contrast eps: single vs palindromic both, same per-locus signal (ncp 1000 at N loci per class)
for pal in(False,True):
    print('contrast r=3 pal',pal,np.mean([card(mk('SW',3,pal,True,100000,1000,rng,gc=.5)).epsilon_rms for _ in range(15)]).round(4),'expected',round(np.sqrt(1000/5e4),4))
