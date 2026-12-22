from c import *
sc=lambda b:(b[:,0]==b[:,2]).astype(float); x=synth.generate_iid(800,300,seed=3000,strand_mode="single")
for ns in (None,150):
  q=[S.generate_importance_resampled_spike_in(x,M3[0],sc,e,n_seqs=ns,seed=1) for e in (0.,20.,200.,1e6)]
  print("spike n_seqs",ns,"realised",[round(z.realised_epsilon,5) for z in q],"same fg as eps=0",[np.array_equal(z.foreground.concat_bases,q[0].foreground.concat_bases) for z in q])
