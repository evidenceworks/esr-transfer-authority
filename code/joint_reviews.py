"""Cross both first-window histories with every second-window path at either precision corner."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from settlement import annual
from trace_policy import trace
parent=Path(sys.argv[1]);out=parent/'joint_information';out.mkdir(exist_ok=True,parents=True)
from numerical_inputs import prepare
from numerical_inputs import annual_ets
from numerical_inputs import scenario_paths
hist={};future={}
for c in ['central','adverse']:
    n,a,e,f,rel,ab,lab=prepare(c);sch=annual_ets(n,f);hist[c]=e[:,:5]
    future[c]=np.concatenate([scenario_paths(a,e,rel,ab,.4,'proportional'),scenario_paths(a,e,rel,ab,.4,'absolute')[1:]])[:,:,5:]
tags=['reference']+['prop_'+x for x in lab[1:]]+['abs_'+x for x in lab[1:]]
labels=[];groups=[];paths=[]
for h,v in hist.items():
    for c,p in future.items():
        for name,sub in zip(tags,p):
            labels.append(h+'__'+c+'__'+name);groups.append(h);paths.append(np.c_[v,sub])
p=np.array(paths);raw=p-a
b=-raw.sum(axis=-1)+np.minimum(f,np.maximum(raw,0).sum(axis=-1));floor=np.maximum(b,0).min(axis=0)
borrow=np.c_[.075*a[:,1:6],.05*a[:,6:],np.zeros(27)]
U=raw.cumsum(axis=2)-np.minimum(np.minimum(f[:,None],sch.cumsum(axis=1)),np.maximum(raw,0).cumsum(axis=2))-borrow
G=np.maximum(0,U.max(axis=2));lower=G.sum(axis=1)-floor.sum()
annual_bounds=[]
for j,sc in enumerate(labels):
    for i,c in enumerate(n):
        for k,y in enumerate(range(2021,2031)):
            annual_bounds.append((sc,groups[j],c,y,p[j,i,k],U[j,i,k],G[j,i],b[j,i],floor[i]))
pd.DataFrame(annual_bounds,columns='scenario observed_history country year emissions prefix_cut gross_import_bound terminal_balance protected_floor'.split()).to_csv(out/'account_cuts.csv.gz',index=False,compression={'method':'gzip','mtime':0})
df,res=annual(n,labels,a,p,np.zeros_like(a),sch,f,b,5,[],'options',options='absolute',q_limit=1,book='review_positive',first_groups=groups,transfer_route='verified_or_advance',proof_path=out/'joint_farkas.npz')
assert df is not None
err=trace(df,[],out,'joint','verified_or_advance');tol=1e-6
assert abs(lower.max()-res['optimum'])<tol
tx=pd.read_csv(out/'joint_bilateral.csv.gz')
def deviation(t,idx):
    z=t.pivot_table(index=idx,columns='scenario',values='Mt',aggfunc='sum',fill_value=0)
    return (z.max(axis=1)-z.min(axis=1)).max()
dv=deviation(tx[tx.stage=='advance'],['year','seller','buyer','vintage'])
for h in hist:
    txh=tx[(tx.year<=2025)&tx.scenario.str.startswith(h+'__')]
    dv=max(dv,deviation(txh,['year','stage','seller','buyer','vintage']))
    d=df[(df.year<=2025)&df.scenario.str.startswith(h+'__')]
    for key in ['bank_or_borrow','gross_in','gross_out','ets']:
        z=d.pivot(index=['country','year'],columns='scenario',values=key)
        dv=max(dv,(z.max(axis=1)-z.min(axis=1)).max())
assert dv<tol
pd.DataFrame([dict(policy='common absolute authority; observed first-window history',paths=len(p),histories=2,futures_per_history=26,firm_floor=floor.sum(),minimum_options=res['optimum'],analytical_lower=lower.max(),binding_path=labels[lower.argmax()],max_information_error=dv,provenance_error=err,LP_dual=res['dual_bound'])]).to_csv(out/'joint_result.csv',index=False)
print('Joint first-window information test:',res['optimum'],lower.max(),dv,flush=True)
