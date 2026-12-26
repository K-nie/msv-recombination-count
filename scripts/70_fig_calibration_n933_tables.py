#!/usr/bin/env python3
"""
Tables for the figure the corrected count needs: detected signatures against
recorded events at the real sample size.

Writes three CSVs for the R figure.
  *_points.csv   one row per n = 933 replicate: recorded events, detected
                 signatures under both criteria, the rate tier
  *_curve.csv    the fitted calibration curve over a grid of K, with the 95%
                 quasi-Poisson predictive band at m = 933
  *_real.csv     the observed screen and the inverted estimate with interval
"""
import csv, importlib.util, math
from pathlib import Path
import numpy as np

HERE = Path('scripts')
def _load(n,f):
    sp=importlib.util.spec_from_file_location(n,HERE/f); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
s27=_load('s27','27_detection_correction.py')
s68=_load('s68','68_sim933_detection_correction.py')

big=s27.load_sim('results/tables/recomb_sim933_truth.csv')
real,m_used=s68.group_real('results/recombination_full/msv933_3seq_triplets.csv')
mu_f,p0,pn=s27.MODELS['dirichlet_fp']
out='results/tables/fig_calib933'

with open(out+'_points.csv','w',newline='') as fh:
    w=csv.writer(fh); w.writerow(['rho','replicate','K','m','signature_exact','bp_bin_50nt'])
    for i,r in enumerate(big):
        w.writerow([r['rho'],i,r['K'],r['m'],r['signature_exact'],r['bp_bin_50nt']])

rows=[]; realrows=[]
for crit in ('signature_exact','bp_bin_50nt'):
    K=np.array([r['K'] for r in big]); m=np.array([r['m'] for r in big]); D=np.array([r[crit] for r in big])
    keep=K>0; K,m,D=K[keep],m[keep],D[keep]
    p=s27.fit(mu_f,p0,K,m,D).x
    reg=K>=20
    mu_reg=np.maximum(mu_f(K[reg],m[reg],p),1e-9)
    phi=float(np.sum((D[reg]-mu_reg)**2/mu_reg)/(reg.sum()-len(p)))
    grid=np.unique(np.concatenate([np.arange(1,60,1.0),np.geomspace(60,1200,160)]))
    mu=mu_f(grid,np.full_like(grid,933.0),p)
    sd=np.sqrt(phi*np.maximum(mu,1e-9))
    for g,u,sdv in zip(grid,mu,sd):
        rows.append({'criterion':crit,'K':g,'mu':u,'lo':max(u-1.96*sdv,0),'hi':u+1.96*sdv})
    Dobs=float(real[crit]); khat=s27.invert(Dobs,933.0,mu_f,p)
    near=np.abs(D-Dobs)
    realrows.append({'criterion':crit,'D_obs':Dobs,'K_hat':round(khat,1),
                     'params':';'.join('%s=%.4g'%z for z in zip(pn,p)),'phi':round(phi,3),
                     'nearest_sim_D':float(D[near.argmin()]),'nearest_gap':float(near.min()),
                     'sim_D_below_max':float(D[D<Dobs].max()) if (D<Dobs).any() else '',
                     'sim_D_above_min':float(D[D>Dobs].min()) if (D>Dobs).any() else ''})
    print(crit,'D_obs',Dobs,'K_hat',round(khat,1),'phi',round(phi,2),
          'nearest sim D',D[near.argmin()],'gap',near.min())
for nm,rr in (('curve',rows),('real',realrows)):
    with open(out+'_%s.csv'%nm,'w',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=list(rr[0])); w.writeheader(); w.writerows(rr)
print('wrote',out+'_{points,curve,real}.csv')
