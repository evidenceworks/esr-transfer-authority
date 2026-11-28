"""National milestone sensitivity. Every reconstructed intermediate value stays labeled."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from settlement import annual
from trace_policy import trace
out=Path(sys.argv[1])
from numerical_inputs import prepare
from numerical_inputs import annual_ets
n,a,e,f,*_=prepare('central');sch=annual_ets(n,f)
nat=pd.read_csv(out/'national_sources.csv').set_index(['country','scenario','year']).Mt
ch=[];balances=[];rows=[]
for c in ['Poland','Croatia']:
    for k,y in enumerate(range(2026,2031),1):
        val=(1-k/5)*nat[c,'WAM',2025]+k/5*nat[c,'WAM',2030]
        ref=e[n.index(c),4+k];ch.append((c,y,val,ref,val-ref))
assert max(abs(x[-1]) for x in ch)<.05
pd.DataFrame(ch,columns='country year linear_national_WAM EC_reported WAM_linear_minus_EC'.split()).to_csv(out/'milestone_validation.csv',index=False)
for tag in ['PL_linear','PL_HR_IE_early','PL_HR_IE_linear','PL_HR_IE_late']:
    path=e.copy()
    for c in (['Poland'] if tag=='PL_linear' else ['Poland','Croatia','Ireland']):
        i=n.index(c)
        if c=='Ireland':path[i,5:]=[nat[c,'WEM',y] for y in range(2026,2031)];continue
        shape=tag.split('_')[-1]
        w={'linear':np.arange(1,6)/5,'early':np.ones(5),'late':np.array([0,0,0,0,1])}[shape]
        path[i,5:]=(1-w)*nat[c,'WEM',2025]+w*nat[c,'WEM',2030]
    raw=path-a;b=-raw.sum(axis=1)+np.minimum(f,np.maximum(raw,0).sum(axis=1));S=b.clip(min=0).sum();D=(-b).clip(min=0).sum()
    loan=np.c_[.075*a[:,1:6],.05*a[:,6:10],np.zeros(len(n))]
    U=raw.cumsum(axis=1)-np.minimum(np.minimum(f[:,None],sch.cumsum(axis=1)),np.maximum(raw,0).cumsum(axis=1))-loan
    G=np.maximum(0,U.max(axis=1))
    for i,c in enumerate(n):
        for k in range(10):balances.append((tag,c,2021+k,path[i,k],a[i,k],b[i],U[i,k],G[i],G[i]-max(0,-b[i])))
    for kind in ['gross','net']:
        key='central_'+tag+'_'+kind;df,res=annual(n,[tag],a,path[None],np.zeros_like(a),sch,f,b[None],5,[],'q',cap_kind=kind,transfer_route='verified_or_advance',book=True,proof_path=out/(key+'_farkas.npz'))
        if df is not None:res['trace_error']=trace(df,[],out,key,'verified_or_advance')
        rows.append(dict(case=key,S=S,D=D,M=S-D,deficit_states=int((b<0).sum()),purchase_cut=G.sum(),**res))
pd.DataFrame(rows).to_csv(out/'national_switch_results.csv',index=False)
pd.DataFrame(balances,columns='scenario country year emissions allocation terminal_balance prefix_cut peak peak_excess'.split()).to_csv(out/'national_switch_accounts.csv.gz',index=False,compression={'method':'gzip','mtime':0})
