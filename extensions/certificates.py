"""Rebuild the scenario constraints and check archived policies at four modified designs."""
from pathlib import Path
import json, sys
import numpy as np
from independent_frontier import load_inputs, assemble
root,out=map(Path,sys.argv[1:3])
cases=[(.30,.05,'lp_duals_lambda_03',18.39958475),(.41,.05,'lp_duals_lambda_041',48.095771333),(.40,.025,'half_precision5_solution',35.52073175),(.40,0,'central_precision5_solution',27.48617175)]
results=[]
for lam,width,file,target in cases:
    d=load_inputs(root,lam,width)
    m=assemble(d)
    saved=np.load(root/'extensions/evidence'/(file+'.npz'))
    x=saved['x'][:m['nv']]
    if lam==.30:
        for i,country in enumerate(d['names']):
            if country!='France':m['hi'][m['idx']['U'][i]]=0
    cost=np.zeros(m['nv']);cost[m['idx']['U']]=1
    val=cost@x
    err=max(0,np.abs(m['E']@x-m['er']).max(),(m['Q']@x-m['qr']).max(),(m['lo']-x).max(),(x-m['hi']).max())
    holders=int((x[m['idx']['U']]>1e-7).sum())
    if err>1e-7 or abs(val-target)>1e-7:raise ValueError((file,val,err))
    row=dict(persistence=lam,width=width,lower_Mt=d['L'],annual_Mt=val,primal_error=err,positive_entries_in_witness=holders,terminal_min_Mt=d['b'].sum(axis=1).min())
    if 'y' in saved:
        y,z,l,u=[saved[k] for k in ['y','z','lower','upper']]
        lo=np.isfinite(m['lo']);hi=np.isfinite(m['hi'])
        dual=m['er']@y+m['qr']@z+m['lo'][lo]@l[lo]+m['hi'][hi]@u[hi]
        der=max(abs(cost-m['E'].T@y-m['Q'].T@z-l-u).max(),z.max(),(-l).max(),u.max(),abs(val-dual))
        if der>1e-7:raise ValueError(('dual',der))
        row.update(dual_Mt=dual,max_dual_error=der)
    elif holders!=4 or abs(d['L']-val)>1e-7:raise ValueError((holders,val))
    results.append(row)
out.write_text(json.dumps(results,indent=2)+'\n')
print('Four annual witnesses verified, including both primal/dual certificates.')
