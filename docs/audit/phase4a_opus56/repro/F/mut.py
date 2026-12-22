import os,re,shutil,subprocess,sys,time
from multiprocessing import Pool
F="/tmp/claude-1000/s/011430708240/scratchpad/F"; PY=os.environ["PY"]
K="kappa = 2.0 if is_pal_both else 1.0"
# name,file,old,new,occurrence(0-based) or None=must be unique
M=[
("M01_rao_kappa1","decomposition.py",K,"kappa = 1.0",1),
("M02_whiten_kappa1","decomposition.py",K,"kappa = 1.0",0),
("M03_relational_kappa1","decomposition.py",K,"kappa = 1.0",2),
("M04_fpeel_no_debias","decomposition.py","denom = max(_MIN_DENOM, float(g2_init) - cal_f * float(df_eff))","cal_f = 0.0; denom = max(_MIN_DENOM, float(g2_init))",None),
("M05_bg_res_uses_prepeel_G2","decomposition.py","chi2.sf(max(0.0, g2_res_kmax), df=df_res)","chi2.sf(max(0.0, float(post_state.g2_init)), df=df_res)",None),
("M06_c1_res_uses_prepeel_G2","decomposition.py","chi2.sf(max(0.0, g2_res_kmax / max(cal_scale, _MIN_DENOM)), df=df_res)","chi2.sf(max(0.0, float(post_state.g2_init) / max(cal_scale, _MIN_DENOM)), df=df_res)",None),
("M07_block_res_uses_prepeel_T1","decomposition.py","                t1_res_post,\n","                t1_res,\n",None),
("M08_disable_G8","decomposition.py",'is_comp = bool(g8_res["is_compositional_domain"])',"is_comp = False",None),
("M09_G8_no_CV_branch","decomposition.py","bool(exchangeable or cumulant_match)","bool(cumulant_match)",None),
("M10_G8_no_cumulant","decomposition.py","bool(exchangeable or cumulant_match)","bool(exchangeable)",None),
("M11_no_min_effect","decomposition.py","or epsilon_rms <= delta0_mask","or False",None),
("M12_no_downsampling","decomposition.py","or downsampling_stable is False","or False",None),
("M13_no_order_fwer","decomposition.py","w_m = 1.0 / (float(n_orders) * float(order_counts[c.order]))","w_m = 1.0",None),
("M14_no_calibrated_peel_gate","decomposition.py","if c_pre > 1.0:","if False:",None),
("M15_rank1_postpeel","decomposition.py","if fk < 0.50 and pre_m0 is not None","if False and pre_m0 is not None",None),
("M16_omnibus_pres_const0","decomposition.py","        p_res_cal = max(\n            p_mask_cal,","        p_res_cal = 0.0 * max(\n            p_mask_cal,",None),
("M17_WH_drop_chat","contrasts.py","x = np.maximum(arr / safe_c, 0.0)","x = np.maximum(arr, 0.0)",None),
("M18_BF_no_studentise","contrasts.py","return np.maximum(f0 * d1 + f1 * d0, 1e-6)","return np.ones_like(d1)",None),
("M19_BF_swap_weights","contrasts.py","return np.maximum(f0 * d1 + f1 * d0, 1e-6)","return np.maximum(f1 * d1 + f0 * d0, 1e-6)",None),
("M20_BF_kappa1","contrasts.py","kappa_bf = 2.0 if is_pal_both else 1.0","kappa_bf = 1.0",None),
("M21_E4c1_kappa1","contrasts.py","sigma_cmh += (2.0 if is_pal_both else 1.0) * (p_i.T @ p_i)","sigma_cmh += p_i.T @ p_i",None),
("M22_RS_no_pal_half","calibration.py","scale = (0.5 * c_w) if is_pal_both else c_w","scale = c_w",None),
("M23_RS_unbias_factor1","calibration.py","u_factor = (nu * nu) / ((nu - 1.0) * (nu + 2.0))\n        tr_l2_raw = u_factor * (tr_m2 - (tr_m * tr_m) / nu)","tr_l2_raw = tr_m2",None),
("M24_QCMH_kappa1","calibration.py","kappa_pal = 2.0 if is_pal_both else 1.0","kappa_pal = 1.0",None),
("M25_fwer_split_ignored","decomposition.py","eff_alpha = float(alpha) * w1","eff_alpha = float(alpha)",None),
("M26_gates_ignored","decomposition.py","if f_peel_star_kmax < 0.50 and gates_ok:","if f_peel_star_kmax < 0.50:",None),
]
P4=["tests/test_p4_diffuse_oracle_fail.py","tests/test_decomposition.py","tests/test_p4_wave0_hooks.py"]
def run(root,files,extra=()):
    e=dict(os.environ,PYTHONPATH=root+"/src")
    r=subprocess.run([PY,"-m","pytest","-q","-p","no:cacheprovider","-W","ignore","--tb=line",*extra,*files],cwd=root,env=e,capture_output=True,text=True)
    return r.stdout
def one(m):
    n,f,o,w,k=m; root=f"{F}/mut/{n}"; shutil.rmtree(root,ignore_errors=True); shutil.copytree(F+"/base",root)
    p=f"{root}/src/damask/{f}"; s=open(p).read(); c=s.count(o)
    if k is None: assert c==1,(n,c); s=s.replace(o,w)
    else:
        assert c==3,(n,c); i=-1
        for _ in range(k+1): i=s.index(o,i+1)
        s=s[:i]+w+s[i+len(o):]
    open(p,"w").write(s)
    chk=subprocess.run([PY,"-c","import damask,damask._core as c;print(damask.__file__,c.__file__)"],env=dict(os.environ,PYTHONPATH=root+"/src"),capture_output=True,text=True).stdout
    assert chk.count(n)==2,chk
    a=run(root,P4); fa=[re.sub(r".*::","",x.split(" - ")[0]) for x in a.splitlines() if x.startswith("FAILED")]
    rest=""
    if not fa:
        fs=[f"tests/{x}" for x in sorted(os.listdir(root+"/tests")) if x.startswith("test_") and f"tests/{x}" not in P4]
        b=run(root,fs,["--deselect","tests/test_surrogates.py::test_lsgkm_live_planted_contrast_and_null"]); fb=[re.sub(r".*::","",x.split(" - ")[0]) for x in b.splitlines() if x.startswith("FAILED")]
        rest=("full-suite killed:"+",".join(fb)) if fb else "SURVIVES FULL SUITE | "+b.strip().splitlines()[-1]
    print(n,"| P4 killed by",len(fa),fa if fa else "NONE","|",rest,"|",a.strip().splitlines()[-1],flush=True)
if __name__=="__main__":
    with Pool(int(sys.argv[1])) as P: P.map(one,M,chunksize=1)
