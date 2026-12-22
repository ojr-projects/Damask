import sys,pickle,time; from common import *
part=sys.argv[1]; contrast=part=='contrast'; reps=int(sys.argv[2])
rs=[int(x) for x in sys.argv[3].split(',')]
rng=np.random.default_rng(int(sys.argv[4])); N=100_000 if contrast else 200_000
out=[];t0=time.time()
kinds=['null','word','two','SW','WC','iso','mix','WWWW']
for rep in range(reps):
  for r in rs:
    for pal in (False,True):
      for kind in kinds:
        if kind=='WC' and r not in(2,4): continue
        if kind in('two',) and r==2 and pal: pass
        for ncp in ([0] if kind=='null' else [30,100,300,1000,3000]):
          t=mk(kind,r,pal,contrast,N,ncp,rng)
          if t is None: continue
          c=card(t); d=c.to_dict(); d.update(kind=kind,ncp=ncp,pal=pal,r=r,contrast=contrast,df_res=CAP['df_res'],rep=rep)
          k=CAP['k']
          # pre-peel top WH coordinate share (debiased)
          if k.get('pre_fisher') is not None: m,f=k['pre_m0'].expected,k['pre_fisher']
          else:
            from damask import contrasts
            m=ipf.ipf(k['obs']).expected; f=S.build_null_space_fisher(m,is_palindromic_both_strand=pal)
          z,_=D.lowdin_whiten_wh_scores(k['obs'],m,f,pal)
          rao=D.post_peel_rao_projections(k['obs'],m,f,k['mask'],strand_mode=k['strand_mode'])
          d.update(zpre=z,rao_pre={a:(b['z'],b['p_adj'],b['r2']) for a,b in rao['templates'].items()},chi2_pre=rao['chi2_score_adj'])
          out.append(d)
  if rep==0: print(part,'1 rep',time.time()-t0,flush=True)
pickle.dump(out,open(f'conf_{part}_{sys.argv[3]}_{sys.argv[4]}.pkl','wb')); print('done',time.time()-t0,len(out))
