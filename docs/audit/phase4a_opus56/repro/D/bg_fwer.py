from gen import *; import sys,time
kind=sys.argv[1]; reps=int(sys.argv[2]); seed=int(sys.argv[3])
cfg=dict(max_span=6,orders=(2,3))
modes={'default(none)':dict(),'block_jackknife':dict(calibration_mode='block_jackknife'),'gc_cmh':dict(calibration_mode='gc_cmh'),
 'meinshausen/none':dict(multiplicity_mode='meinshausen'),'order_holm/jk':dict(multiplicity_mode='order_holm',calibration_mode='block_jackknife'),
 'jk+delta0=1e-6':dict(calibration_mode='block_jackknife',_d=1e-6)}
k={m:0 for m in modes}; nr={m:0 for m in modes}; t=time.time()
for i in range(reps):
    rng=np.random.default_rng([seed,i]); c=corpus_from_sequences(make(kind,rng))
    for m,kw in modes.items():
        kw=dict(kw); d=kw.pop('_d',0.)
        r=pipeline.run_background_scan(c,ScanConfig(**cfg,min_effect_delta0=d),**kw)
        k[m]+=r.rejected.any(); nr[m]+=r.rejected.sum()
for m in modes: print(kind,m,'FWER',cp(int(k[m]),reps),'mean false words',nr[m]/reps,'of',len(r.words),flush=True)
print('sec',time.time()-t)
