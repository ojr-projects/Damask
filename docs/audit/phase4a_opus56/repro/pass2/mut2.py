import os,re,shutil,subprocess,sys
from multiprocessing import Pool
F=os.getcwd(); PY=sys.argv[1]
M=[
("N01_bjgc_uncentred","calibration.py","u_c = u_blocks - np.outer(u_tot_b, w_b)","u_c = u_blocks.copy()"),
("N02_cmh_pal_kappa1","calibration.py","    kappa_pal = 2.0 if is_pal_both else 1.0","    kappa_pal = 1.0"),
("N03_rs_no_pal_half","calibration.py","scale = (0.5 * c_w) if is_pal_both else c_w","scale = c_w"),
("N04_cbf_wrong_weight","contrasts.py","c_bf += (1.0 - f_l) * d_l","c_bf += f_l * d_l"),
("N05_word_no_cbf","contrasts.py","sqrt_cbf = math.sqrt(float(c_bf_all[col]))","sqrt_cbf = 1.0"),
("N06_mask_no_cbf","contrasts.py","u_all = g2_all / c_bf_all","u_all = g2_all.copy()"),
("N07_cbf_pal_kappa1","contrasts.py","kappa_bf = 2.0 if is_pal_both else 1.0","kappa_bf = 1.0"),
("N08_mineff_no_c","decomposition.py","n_eff = n_f / cal_f","n_eff = n_f"),
("N09_eps_no_c","decomposition.py","excess = max(0.0, g2_f - cal_f * df_f)","excess = max(0.0, g2_f - df_f)"),
("N10_mineff_gate_off","decomposition.py","(not math.isfinite(p_min_effect) or p_min_effect > alpha_m)","False"),
("N11_G8_off","decomposition.py","        if is_comp:\n            for i in rej_idxs","        if False:\n            for i in rej_idxs"),
("N12_mineff_normal","pipeline.py","            df_t=word_df_t_all,\n","            df_t=None,\n"),
("N13_no_fwer_weight","decomposition.py","w_m = 1.0 / (float(n_orders) * float(order_counts[c.order]))","w_m = 1.0"),
("N14_split_ignored","decomposition.py","eff_alpha = float(alpha) * w1","eff_alpha = float(alpha)"),
("N15_spike_ignores_eps","surrogates.py","keys = float(epsilon) * scores_fg + gumbel","keys = gumbel"),
("N16_fail_open","decomposition.py",'if admissibility_flags.get("calibrated") is not True:','if admissibility_flags.get("calibrated") is False:'),
]
def one(m):
    n,f,o,w=m; root=f"{F}/mut/{n}"; shutil.copytree(F+"/base",root,ignore=shutil.ignore_patterns("source_data","__pycache__"))
    p=f"{root}/src/damask/{f}"; s=open(p).read(); assert s.count(o)==1,(n,s.count(o)); open(p,"w").write(s.replace(o,w))
    r=subprocess.run([PY,"-m","pytest","-q","-p","no:cacheprovider","-W","ignore","--tb=no","tests"],cwd=root,env=dict(os.environ,PYTHONPATH=root+"/src"),capture_output=True,text=True).stdout
    fl=[re.sub(r".*::","",x.split(" - ")[0]) for x in r.splitlines() if x.startswith("FAILED")]
    print(n,"SURVIVES" if not fl else "killed by %d: %s"%(len(fl),fl[0]),r.strip().splitlines()[-1],flush=True)
if __name__=="__main__":
    with Pool(16) as P: P.map(one,M,chunksize=1)
