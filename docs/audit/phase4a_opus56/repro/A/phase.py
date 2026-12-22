from common import *
from damask import decomposition as D
print('phase contrast: K=2 masks/calls only in tests; perm mode null uniform check')
rng=np.random.default_rng(1); M=[Mask((0,d)) for d in range(1,12)]
ps=[]
for i in range(2000):
    X=rng.chisquare(9,size=(11,200)); ps.append(D.excess_spectrum_and_phase_contrast(M,X[:,0],np.full(11,9.),np.ones(11),perm_matrix=X[:,1:])['phase_p'])
print('perm level .05:',np.mean(np.array(ps)<=.05))
# contiguous dinucleotide decay: CpG-like d=1,2 excess, no 3bp periodicity
g=np.array([9*(1+20*np.exp(-d/1.5)) for d in range(1,12)]); X=rng.chisquare(9,size=(11,500))
o=D.excess_spectrum_and_phase_contrast(M,g,np.full(11,9.),np.ones(11),perm_matrix=X); print('smooth decay, no periodicity: contrast',o['phase_contrast'],'p',o['phase_p'])
# geometry_concentration
from types import SimpleNamespace as NS
def fam(gs): return D.aggregate_geometry_families([NS(geometry_family='x',regime='null',epsilon_rms=0.,g2_init=g,cal_scale=1.,df_eff=9.) for g in gs])[0].concentration_ratio
for n in (1,2,5,20,100): print('null family n_masks',n,'mean concentration',np.mean([fam(rng.chisquare(9,n)) for _ in range(400)]).round(3))
