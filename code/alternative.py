"""Second sufficient route policy for moderately positive reviewed domestic surpluses."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from settlement import annual
from trace_policy import trace
out=Path(sys.argv[1])
from numerical_inputs import prepare
from numerical_inputs import scenario_paths
from numerical_inputs import annual_ets
rows=[]
for corner in ('central','adverse'):
    n,a,e,f,rel,ab,lab=prepare(corner);sch=annual_ets(n,f)
    p=np.concatenate([scenario_paths(a,e,rel,ab,.4,'proportional'),scenario_paths(a,e,rel,ab,.4,'absolute')[1:]])
    labels=['reference']+['prop_'+x for x in lab[1:]]+['abs_'+x for x in lab[1:]]
    for case,paths,ls,opts in [('review_threshold',p,labels,{}),('review_absolute',p,labels,dict(options='absolute',q_limit=1)),('review_protected',p,labels,dict(options=True,q_limit=1)),('review_reference',e[None],['reference'],{})]:
        tag=corner+'_'+case;raw=paths-a;b=-raw.sum(axis=-1)+np.minimum(f,np.maximum(raw,0).sum(axis=-1))
        df,res=annual(n,ls,a,paths,np.zeros_like(a),sch,f,b,5,[],'options' if opts.get('options') else 'q',book='review_positive',transfer_route='verified_or_advance',proof_path=out/(tag+'_farkas.npz'),**opts)
        if df is not None:res['trace_error']=trace(df,[],out,tag,'verified_or_advance')
        rows.append(dict(case=tag,**res));pd.DataFrame(rows).to_csv(out/'alternative_results.csv',index=False);print(tag,res.get('optimum'),flush=True)
