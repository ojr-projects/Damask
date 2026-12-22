import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open('analyse.py').read())
# investigate high-ncp nulls
s=[d for d in R if d['ncp']>=300 and d['regime']=='null']; print('high-ncp null',len(s),Counter((d['kind'],d['r'],d['pal'],d['ncp']) for d in s).most_common(12)); print([(round(d['g2_init'],1),d['df_eff'],d['ncp']) for d in s[:6]])
bad=lambda d: d['ncp']>=300 and not(.5*d['ncp']<d['g2_init']-d['df_eff']<1.6*d['ncp'])
print('ncp not attained by generator',Counter((d['kind'],d['r']) for d in R if bad(d)))
G=[d for d in R if not bad(d)]
def f1rule(t,strong=None):
    def g(d):
        if d['p_mask_cal']>.05: return 'null'
        if d['p_res_cal']>.05 or (strong and d['f_peel_star_kmax']>=strong): return 'focal' if d['k_peeled']==1 else 'multi_motif'
        return 'diffuse' if d['f_peel_star_1']<t else 'hybrid'
    return g
RR={'current':cur,'drop upper band':cut(lambda d:d['f_peel_star_kmax']),'f1<.4':f1rule(.4),'f1<.5':f1rule(.5),'f1<.6':f1rule(.6),'f1<.5 & fk>=.9':f1rule(.5,.9)}
for ctr in (False,True):
  for lo in (0,300):
    Q=[d for d in G if d['contrast']==ctr and d['ncp']>=lo]
    for n,f in RR.items():
      h=[f(d)==truth[d['kind']] for d in Q]; per={t:round(float(np.mean([f(d)==t for d in Q if truth[d['kind']]==t])),3) for t in dict.fromkeys(truth.values()) if any(truth[d['kind']]==t for d in Q)}
      print('C' if ctr else 'B',lo,f'{n:18s}',wil(sum(h),len(h)),'balanced',round(np.mean(list(per.values())),3),per)
    a=np.array([[cur(d)==truth[d['kind']],f1rule(.5)(d)==truth[d['kind']]] for d in Q]); print('  paired f1<.5: cur-only',int((a[:,0]&~a[:,1]).sum()),'new-only',int((~a[:,0]&a[:,1]).sum()))
print('N-dependence: P(label diffuse) by ncp (bg), current vs f1<.5')
for k in ('SW','WC','iso'):
  for r in (2,3,4,5):
    row=[]
    for ncp in (30,100,300,1000,3000):
      s=[d for d in G if d['kind']==k and d['r']==r and d['ncp']==ncp and not d['contrast'] and d['p_mask_cal']<=.05]
      if s: row.append((ncp,round(np.mean([cur(d)=='diffuse' for d in s]),2),round(np.mean([f1rule(.5)(d)=='diffuse' for d in s]),2),len(s)))
    if row: print(k,r,row)
s=[d for d in G if d['kind']=='mix' and not d['contrast']]
for ncp in (300,1000,3000): q=[d for d in s if d['ncp']==ncp]; print('mix',ncp,Counter(map(cur,q)),Counter(map(f1rule(.5),q)))
for ctr in(False,True):
  s=[d for d in G if d['kind'] in exp and d['contrast']==ctr and d['regime']=='diffuse']; print('subtype overall',ctr,'cur',wil(sum(subcur(d)==exp[d['kind']] for d in s),len(s)),'new',wil(sum(subnew(d)==exp[d['kind']] for d in s),len(s)))
s=[d for d in G if d['kind']=='two' and d['r']>=3 and d['ncp']>=300]; print('two r>=3',Counter(map(cur,s)),Counter(map(f1rule(.5),s)))
print('fk telescopes: max|fk-share|',max(abs(d['f_peel_star_kmax']-fnew(d)) for d in R if d['p_mask_cal']<=.05 and d['alias_flag']==False))
s=[d for d in G if d['kind']=='two' and d['r']>=3 and d['regime']=='focal' and d['k_peeled']>=2]; print('two words, k>=2, no residual, labelled focal because f1>=.75',len(s))
w=[d for d in G if d['kind']=='word' and not d['contrast'] and d['ncp']==30 and d['p_mask_cal']<=.05]
for r in(2,3,4,5): q=[d for d in w if d['r']==r]; print('word ncp30 r',r,len(q),Counter(map(cur,q)))
