"""Lever arm of the hot light from the free-lambda joint fits (joint_fit.py --free-lambda): lambda from the response
of the photocentre orbit to the epoch-to-epoch f_hot, compared with lambda from the mean photocentre shortfall
(dA / (<f_hot> a_giant), with a 10 per cent calibration error on f_hot). WD: lambda = M_tot / M_WD.

    PYTHONPATH=. python tcrb_paper/scripts/lever_arm_lambda.py
"""
import sys, numpy as np, pandas as pd
sys.path.insert(0,'tcrb_paper/scripts')
from joint_fit import load
Z=-0.055751553840295065
x=pd.read_csv('tcrb_paper/results/xp_hotfrac_bb_E0.10.csv')
tr,_,_=load(None); fh=tr[['transit_id']].merge(x[['transit_id','f_hot']],on='transit_id',how='left').f_hot
fmean=float(np.nanmean(fh)); print('mean f_hot over astrometric transits %.3f'%fmean)
q=lambda v: np.percentile(v,[16,50,84]).round(2)
import json
BASE='xpfix_badrift5_fdxp_q'
ds=json.load(open(f'tcrb_paper/results/derived_summary_{BASE}.json'))
MWD={m: ds[f'M_WD_for_M_RG_{m}'][0] for m in (0.69,0.93,1.12)}
for tag in (BASE,'xpfix_badrift3_fdxp','xpfix_badrift5_fdxp','xpfix_aldrift2_fdxp','xpfix_aldrift4_fdxp'):
    ch=np.load(f'tcrb_paper/results/chain_{tag}.npy'); lam=ch[:,1]
    d=pd.read_parquet(f'tcrb_paper/results/derived_{tag}.parquet')
    rng=np.random.default_rng(1); n=len(d)
    plx=d.plx_mas-Z; dA=d.a_giant_AU-d.alpha_mas/plx
    lam_mean=dA/(fmean*rng.normal(1,0.10,n)*d.a_giant_AU)
    s1=0.5*np.diff(np.percentile(lam,[16,84]))[0]; s2=0.5*np.diff(np.percentile(lam_mean,[16,84]))[0]
    m1,m2=np.median(lam),np.median(lam_mean); w1,w2=1/s1**2,1/s2**2; mc=(w1*m1+w2*m2)/(w1+w2); sc=(w1+w2)**-0.5
    print(f'\n{tag}: i={q(d.i_deg)} alpha={q(d.alpha_mas)}')
    print('  lambda variation', q(lam), ' P(>1.5)=%.3f P(<0)=%.3f'%((lam>1.5).mean(),(lam<0).mean()))
    print('  lambda mean-shortfall', q(lam_mean), ' combined %.2f +- %.2f'%(mc,sc))
    for Mrg,Mwd in MWD.items():
        lw=(Mrg+Mwd)/Mwd; print('   WD lambda (M_RG=%.2f) %.2f: variation %.1fsig, combined %.1fsig'%(Mrg,lw,(lw-m1)/(np.percentile(lam,84)-m1),(lw-mc)/sc))
    print('   CoM: combined %.1fsig; giant: combined %.1fsig'%((1-mc)/sc,(0-mc)/sc))
