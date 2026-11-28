"""Primal and dual certificates for the annual linear programs."""
from pathlib import Path
import argparse,json,time
import numpy as np
from scipy.optimize import linprog
from independent_frontier import load_inputs,assemble
p=argparse.ArgumentParser();p.add_argument('--lambda-values',type=float,nargs='+',default=[.3,.41]);p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
for lam in a.lambda_values:
 d=load_inputs(a.root,lam);m=assemble(d);c=np.zeros(m['nv']);c[m['idx']['U']]=1
 if lam==.3:
  for i,name in enumerate(d['names']):
   if name!='France':m['hi'][m['idx']['U'][i]]=0
 t=time.perf_counter();r=linprog(c,A_ub=m['Q'],b_ub=m['qr'],A_eq=m['E'],b_eq=m['er'],bounds=list(zip(m['lo'],m['hi'])),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 if r.status!=0:raise RuntimeError(r.message)
 x=r.x;y=r.eqlin.marginals;z=r.ineqlin.marginals;l=r.lower.marginals;u=r.upper.marginals
 finite_lo=np.isfinite(m['lo']);finite_hi=np.isfinite(m['hi'])
 dual=float(m['er']@y+m['qr']@z+m['lo'][finite_lo]@l[finite_lo]+m['hi'][finite_hi]@u[finite_hi])
 primal=float(max(0,np.abs(m['E']@x-m['er']).max(),(m['Q']@x-m['qr']).max(),(m['lo']-x).max(),(x-m['hi']).max()))
 station=float(np.abs(c-m['E'].T@y-m['Q'].T@z-l-u).max())
 signs=float(max(0,z.max(),(-l).max(),u.max()))
 rec=dict(persistence=lam,status=int(r.status),primal_objective_Mt=float(r.fun),dual_objective_Mt=dual,absolute_gap_Mt=abs(r.fun-dual),primal_violation_Mt=primal,stationarity_max_abs=station,dual_sign_violation=signs,aggregate_lower_bound_Mt=d['L'],attainment_gap_Mt=float(r.fun-d['L']),seconds=time.perf_counter()-t,certificate_type='Floating-point primal/dual certificate of separately assembled LP; not exact rational certification or a second solver')
 if max(primal,station,signs,abs(r.fun-dual))>1e-7:raise RuntimeError(rec)
 name=f'lambda_{str(lam).replace(".","")}'
 (a.out/(name+'.json')).write_text(json.dumps(rec,indent=2));np.savez_compressed(a.out/(name+'.npz'),x=x,y=y,z=z,lower=l,upper=u);print(rec,flush=True)
