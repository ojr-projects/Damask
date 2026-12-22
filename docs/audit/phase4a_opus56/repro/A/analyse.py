import pickle,glob,numpy as np
from collections import Counter,defaultdict
from scipy.stats import norm
R=[d for f in sorted(glob.glob('conf_*.pkl')) for d in pickle.load(open(f,'rb'))]
print('cards',len(R),Counter((d['contrast'],d['r'],d['pal']) for d in R))
truth=dict(null='null',word='focal',two='multi_motif',SW='diffuse',WC='diffuse',iso='diffuse',WWWW='diffuse',mix='hybrid')
def cur(d): return d['regime']
def fnew(d): return float(np.clip(1-max(0,d['g2_res_kmax']-d['df_res'])/max(1e-9,d['g2_init']-d['df_eff']),0,1)) if d['k_peeled'] else 0.
def cut(f,t=.5,strong=None):
    def g(d):
        if d['p_mask_cal']>.05: return 'null'
        v=f(d)
        if d['p_res_cal']>.05 or (strong and v>=strong): return 'focal' if d['k_peeled']==1 else 'multi_motif'
        return 'diffuse' if v<t else 'hybrid'
    return g
rules={'current':cur,'fk, no upper band (hybrid>=.5)':cut(lambda d:d['f_peel_star_kmax']),
 'share 1-ncp_res/ncp_0, cut .5':cut(fnew),'share cut .5, >=.9 focal/multi':cut(fnew,.5,.9),'share .4':cut(fnew,.4),'share .6':cut(fnew,.6)}
def wil(k,n): 
    z=1.96;p=k/n;c=(p+z*z/2/n)/(1+z*z/n);h=z*np.sqrt(p*(1-p)/n+z*z/4/n/n)/(1+z*z/n);return f'{p:.3f} [{c-h:.3f},{c+h:.3f}]'
L=['null','below_min_effect','focal','multi_motif','hybrid','diffuse','unresolved','compositional_domain']
for ctr in (False,True):
  Q=[d for d in R if d['contrast']==ctr]
  if not Q: continue
  print('\n#### CONTRAST' if ctr else '\n#### BACKGROUND')
  for lo,hi in ((0,0),(30,100),(300,3000)):
    print(f'-- current confusion ncp {lo}-{hi}')
    for k in truth:
      s=[d for d in Q if d['kind']==k and lo<=d['ncp']<=hi]
      if s: c=Counter(map(cur,s)); print(f'  {k:5s} n={len(s):4d} ',{l:round(c[l]/len(s),3) for l in L if c[l]})
  for r in (2,3,4,5):
    for k in ('two','mix','word'):
      s=[d for d in Q if d['kind']==k and d['r']==r and d['ncp']>=300]
      if s: c=Counter(map(cur,s)); print(f'   r={r} {k} ncp>=300 n={len(s)}',{l:round(c[l]/len(s),2) for l in L if c[l]})
  print('-- accuracy of rules (all kinds incl null; hybrids etc)')
  for lo in (0,300):
    S=[d for d in Q if d['ncp']>=lo]
    for n,f in rules.items():
      h=[f(d)==truth[d['kind']] for d in S]
      per={t:round(np.mean([f(d)==t for d in S if truth[d['kind']]==t]),3) for t in dict.fromkeys(truth.values()) if any(truth[d['kind']]==t for d in S)}
      print(f'  ncp>={lo} {n:36s} {wil(sum(h),len(h))} balanced {np.mean(list(per.values())):.3f}',per)
    a=np.array([[rules['current'](d)==truth[d['kind']],rules['share 1-ncp_res/ncp_0, cut .5'](d)==truth[d['kind']]] for d in S])
    print('   paired: current-only-right',int((a[:,0]&~a[:,1]).sum()),'new-only-right',int((~a[:,0]&a[:,1]).sum()))
# weak focal called diffuse
s=[d for d in R if d['kind']=='word' and d['p_mask_cal']<=.05 and d['k_peeled']==0]; print('\nword, omnibus sig, nothing peeled:',len(s),Counter(d['regime'] for d in s),'by ncp',Counter(d['ncp'] for d in s))
# unresolved why
s=[d for d in R if d['regime']=='unresolved'];print('unresolved',len(s),Counter(d['kind'] for d in s),'p_res sig',np.mean([d['p_res_cal']<=.05 for d in s]),'fk>=.7',np.mean([d['f_peel_star_kmax']>=.7 for d in s]))
# leaf 4 redundant conditions
s=[d for d in R if d['p_mask_cal']<=.05 and d['p_res_cal']>.05];print('leaf4: k==0:',sum(d['k_peeled']==0 for d in s),'k>=2 & f1>=.75 -> focal:',Counter(d['kind'] for d in s if d['k_peeled']>=2 and d['f_peel_star_1']>=.75),'n',len(s))
# isotropic f* bias
for k in ('iso','SW'):
  for r in (3,4,5):
    s=[d for d in R if d['kind']==k and d['r']==r and d['ncp']>=300 and not d['contrast']]
    if s: print('noise-peel',k,r,'n',len(s),'mean k',np.mean([d['k_peeled'] for d in s]).round(2),'fk trace',np.mean([d['f_peel_star_kmax'] for d in s]).round(3),'share',np.mean([fnew(d) for d in s]).round(3))
# subtype
print('\nSUBTYPE among diffuse-kind planted & called diffuse')
exp={'SW':'degenerate_iupac','WWWW':'degenerate_iupac','WC':'structured_low_rank','iso':'isotropic_cloud'}
def subcur(d): return d['diffuse_subtype']
def subnew(d):
    # one statistic: best named axis (pre-peel WH coordinate or WC/ID/stack template), debiased share
    ncp=max(1e-9,d['chi2_pre']-len(d['zpre'])); z=np.abs(d['zpre']); s=(z.max()**2-1)/ncp; p=min(1,len(z)*2*norm.sf(z.max()))
    best=('axis',s,p)
    for a,(zz,pa,r2) in d['rao_pre'].items():
        if a[:2] in('SW','RY','KM') or not np.isfinite(zz): continue
        s2=(zz*zz-1)/ncp
        if s2>best[1]: best=(a,s2,pa)
    if best[2]>.05 or best[1]<.5: return 'isotropic_cloud'
    return 'degenerate_iupac' if best[0]=='axis' else 'structured_low_rank'
for ctr in (False,True):
 for lo,hi in ((30,100),(300,3000)):
  for k in exp:
    s=[d for d in R if d['kind']==k and d['contrast']==ctr and lo<=d['ncp']<=hi and d['regime']=='diffuse']
    if not s: continue
    print('contrast' if ctr else 'bg',lo,hi,k,'n',len(s),'cur',dict(Counter(map(subcur,s))),'acc',round(np.mean([subcur(d)==exp[k] for d in s]),3),'| new',dict(Counter(map(subnew,s))),'acc',round(np.mean([subnew(d)==exp[k] for d in s]),3))
# threshold sensitivity
print('\nthreshold sensitivity: fraction cards within +-.1 of each cut');
s=[d for d in R if d['p_mask_cal']<=.05 and d['p_res_cal']<=.05]
f=np.array([d['f_peel_star_kmax'] for d in s]); print('near .5:',np.mean(abs(f-.5)<.1).round(3),'near .7:',np.mean(abs(f-.7)<.1).round(3),'mix only near .7:',np.mean([abs(d['f_peel_star_kmax']-.7)<.1 for d in s if d['kind']=='mix']).round(3))
