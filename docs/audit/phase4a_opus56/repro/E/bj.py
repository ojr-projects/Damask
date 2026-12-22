import sys,warnings,json,numpy as np
sys.path.insert(0,'/tmp/claude-1000/s/011430708240/scratchpad/E/repo/sandbox')
warnings.simplefilter('ignore')
import run_s01_null_calibration as S
from damask import calibration,counting,ipf,multiplicity,stats,synth
from damask.types import Mask
from scipy import special
nseq,L,reps,off=map(int,sys.argv[1:5])
masks=(Mask((0,1)),Mask((0,2)),Mask((0,1,2)),Mask((0,1,3)),Mask((0,2,4)),Mask((0,1,2,3)),Mask((0,1,2,4)),Mask((0,1,3,4)),Mask((0,1,2,3,4)),Mask((0,1,2,3,5)))
norm=lambda z: special.erfc(np.abs(z)/2**.5)
from collections import Counter
rej=Counter(); n=0; fam=Counter()
ebins=[0,2,5,10,20,40,80,160,1e9]; tail=np.zeros((8,5)) # n, t<1e-4 pos, neg, normnominal<1e-4, |.|t<1e-3
NF=199
for si,sm in enumerate(('single','both')):
  for m in range(1,6):
    pi,T=S.make_markov_chain(m,dirichlet_alpha=2.0,strand_symmetric=sm=='both',seed=S.SEED_BASE+50000+100*si+m)
    q={k:S.exact_markov_marginal_for_mask(k,pi,T,strand_mode=sm) for k in masks}
    for rep in range(reps):
      seed=900_000_000+off*1_000_000+si*100000+m*10000+rep
      c,_,_=synth.generate_markov(nseq,L,order=m,transition_probs=T,seed=seed,strand_mode=sm)
      P={k:[] for k in ('nom','t','norm','t_floor','norm_floor','med_norm')}; Ex=[]; ZZ=[]; RR=[]
      rng=np.random.default_rng(seed)
      sg=rng.choice([-1.,1.],size=(nseq,NF))
      wb=[]
      for k,tb in zip(masks,counting.count_masks(c,masks)):
        r=k.order; pal=bool(k.is_palindromic and sm=='both')
        f=ipf.ipf(tb.counts,prior=q[k],return_log_potentials=False,compute_diagnostics=False)
        zt=1e-11*tb.n_windows/4**r if f.has_boundary_zeros else 0.
        fi=stats.build_null_space_fisher(f.expected,is_palindromic_both_strand=pal,zero_tol=zt)
        w=stats.score_words_t2b(tb,f,fi)
        bt=counting.count_mask_blocks(c,k,block_unit='sequence',max_blocks=nseq)
        bv=calibration.block_jackknife_variance(tb,bt,f,fi)
        cd=w.word_code.astype(int); bad=~np.isfinite(w.p_value)
        z=bv.z_calibrated[cd].copy(); pt=bv.p_calibrated[cd].copy(); d=bv.design_effect[cd]
        z[bad]=np.nan; pt[bad]=np.nan
        fl=np.sqrt(np.maximum(d,1.)); zf=w.z_score/fl
        P['nom'].append(w.p_value);P['t'].append(pt);P['norm'].append(norm(z))
        P['t_floor'].append(np.where(bad,np.nan,calibration._t_two_sided_p(zf,bv.df_t)));P['norm_floor'].append(norm(zf))
        sel=(~bad)&(w.exp>=5)
        md=max(1.,np.median(d[sel])) if sel.any() else 1.
        P['med_norm'].append(norm(w.z_score/md**.5))
        Ex.append(w.exp)
        R=(fi.eff_basis@bv.v_mat)
        full=np.zeros((tb.counts.size,nseq)); full[fi.active_mask]=R; R=full[cd]; R[bad]=0
        # wild (Rademacher) bootstrap studentised
        num=R@sg; ssq=(R**2).sum(1)[:,None]; var=(ssq-num**2/nseq)*nseq/(nseq-1)
        with np.errstate(all='ignore'): zs=np.abs(num/np.sqrt(np.maximum(var,1e-12)))
        zs[~np.isfinite(zs)]=0; zs[bad]=0
        RR.append(zs); ZZ.append(np.where(np.isfinite(z),np.abs(z),0))
      Ex=np.concatenate(Ex); C={k:np.concatenate(v) for k,v in P.items()}; n+=1
      def hol(name,p):
        fam[name]+=np.isfinite(p).sum()
        if np.any(multiplicity.holm_adjust(p,alpha=.05)[1]): rej[name]+=1
      for k,p in C.items(): hol(k,p)
      for e in (5,10,20,40,80): hol(f't_E{e}',np.where(Ex>=e,C['t'],np.nan))
      hol('norm_E40',np.where(Ex>=40,C['norm'],np.nan)); hol('nom_E5',np.where(Ex>=5,C['nom'],np.nan))
      hol('t_floor_E5',np.where(Ex>=5,C['t_floor'],np.nan)); hol('med_norm_E5',np.where(Ex>=5,C['med_norm'],np.nan))
      Zs=np.concatenate(ZZ); R=np.concatenate(RR)
      for e in (0,5):
        s=Ex>=e
        if (1+(R[s].max(0)>=Zs[s].max()).sum())/(NF+1)<=.05: rej[f'signflip_maxT_E{e}']+=1
      zsgn=np.concatenate([x for x in [C['t']]])
      bi=np.digitize(Ex,ebins)-1; 
      for b in range(8):
        s=(bi==b)&np.isfinite(C['t']); tail[b]+=[s.sum(),(C['t'][s]<1e-4).sum(),(C['t'][s]<1e-3).sum(),(C['nom'][s]<1e-4).sum(),(C['t_floor'][s]<1e-4).sum()]
json.dump(dict(cfg=[nseq,L],n=n,rej=dict(rej),fam={k:float(v/n) for k,v in fam.items()},tail=tail.tolist()),open(f'{S.__file__.rsplit("/",3)[0]}/bj_{nseq}_{L}_{off}.json','w'))
print(nseq,L,n,dict(rej))
