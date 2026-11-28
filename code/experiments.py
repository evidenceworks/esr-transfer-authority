"""Recompute account cuts, settlement witnesses and advance-order policies in Mt."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from settlement import annual
from trace_policy import trace
out=Path(sys.argv[1])
out.mkdir(exist_ok=True,parents=True)
from numerical_inputs import prepare
from numerical_inputs import scenario_paths
from numerical_inputs import annual_ets
pos=lambda x:np.maximum(x,0)
evidence=Path(__file__).resolve().parents[1]/'data'
summary=[];prefix=[];metrics=[];optrows=[]
for corner in ('central','adverse'):
    n,a,e,f,rel,ab,lab=prepare(corner)
    sch=annual_ets(n,f);hr=n.index('Croatia');ie=n.index('Ireland')
    pair=[scenario_paths(a,e,rel,ab,.4,form) for form in ['proportional','absolute']]
    scen=np.concatenate([pair[0],pair[1][1:]])
    labels=['reference']+['prop_'+x for x in lab[1:]]+['abs_'+x for x in lab[1:]]
    cases=dict(zip(labels,scen))
    if corner=='central':
        nat=pd.read_csv(evidence/'national_transcription.csv').set_index(['country','scenario','year']).Mt
        for which in ['WEM','WAM']:
            new=e.copy();new[ie,5:]=[nat['Ireland',which,y] for y in range(2026,2031)]
            cases['IE_'+which]=new
        # Croatia national milestones, explicitly assumed paths; no generated value counts as coverage.
        for mode in ['early','linear','late']:
            new=e.copy();lo,hi=[nat['Croatia','WEM',y] for y in (2030,2025)]
            w=dict(early=[1]*5,linear=np.arange(1,6)/5,late=[0]*4+[1])[mode]
            new[hr,5:]=hi+(lo-hi)*np.array(w);cases['HR_WEM_assumed_'+mode]=new
    def positions(p):
        raw=p-a
        return -raw.sum(axis=-1)+np.minimum(f,pos(raw).sum(axis=-1))
    for name,path in cases.items():
        raw=path-a
        b=positions(path);S=pos(b).sum();D=pos(-b).sum()
        borrow=np.r_[.075*a[:,1:6].T,.05*a[:,6:10].T,np.zeros((1,len(n)))].T
        rawprefix=np.cumsum(raw,axis=1)
        U=rawprefix-np.minimum(np.minimum(f[:,None],sch.cumsum(axis=1)),pos(raw).cumsum(axis=1))-borrow
        G=pos(U.max(axis=1))
        for i,country in enumerate(n):
            for k in range(10):
                prefix.append((corner,name,country,2021+k,path[i,k],a[i,k],U[i,k],G[i],pos(-b[i]),G[i]-pos(-b[i]),b[i],2021+U[i].argmax()))
        metrics.append((corner,name,S,D,S-D,int((b<0).sum()),D/S,G.sum()/S,G[hr],pos(-b[hr]),G[hr]-pos(-b[hr]),int((G-pos(-b)>1e-7).sum())))
    def run(tag,paths,names,**kw):
        b=positions(paths)
        opts=dict(criterion='q',cap_kind='gross',common_until=5,transfer_route='verified_or_advance',book=True)
        opts.update(kw)
        df,res=annual(n,names,a,paths,np.zeros_like(a),sch,f,b,partners=[],proof_path=out/(tag+'_farkas.npz'),**opts)
        if df is not None:
            res['trace_error']=trace(df,[],out,tag,'verified_or_advance')
            if 'signed_option' in df:
                for c,g in df.groupby('country'):
                    optrows.append((tag,c,g.protected_floor.iloc[0],g.signed_option.iloc[0],g.groupby('scenario').gross_out.sum().max()))
            if 'advance_in' in df:
                first=df[df.scenario==names[0]]
                res['advance_signed_Mt']=first.advance_in.sum();res['advance_second_Mt']=first.loc[first.year>=2026,'advance_in'].sum()
        summary.append(dict(case=tag,corner=corner,**res));pd.DataFrame(summary).to_csv(out/'settlement_results.csv',index=False)
        print(tag,res.get('optimum'),res['status'],flush=True)
    ref=e[None,:,:];h=[v[10] for v in metrics if v[:2]==(corner,'reference')][0]
    for ct in ['gross','net','bridge','relax_stock','no_crossloan']:
        opts={}
        if ct=='net':opts['cap_kind']='net'
        if ct=='bridge':opts['croatia_resale']=h
        if ct=='relax_stock':opts['bank_relax']=True
        if ct=='no_crossloan':opts['crossloan']=False
        run(corner+'_ref_'+ct,ref,['reference'],**opts)
    if corner=='central':
        for tag in list(cases)[13:]:
            for kind in ['gross','net']:
                run(tag+'_'+kind,cases[tag][None,:,:],[tag],cap_kind=kind)
        for frac in [.25,.50,.75]:
            run('central_frontier_'+str(frac),ref,['reference'],croatia_resale=h*frac)
    for tag,opts in [('absolute_contract',dict(criterion='options',options='absolute',q_limit=1)),('signed_options',dict(criterion='options',options=True,q_limit=1)),('two_reviews',{}),('all_firm',dict(common_until=10,q_limit=1))]:
        run(corner+'_'+tag,scen,labels,**opts)
pd.DataFrame(prefix,columns='corner scenario country year emissions allocation prefix_cut peak terminal_deficit peak_excess terminal_balance argmax_year'.split()).to_csv(out/'national_prefix.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(metrics,columns='corner scenario S D M deficit_states q_terminal q_prefix HR_peak HR_terminal HR_gap positive_gap_states'.split()).to_csv(out/'scenario_metrics.csv',index=False)
pd.DataFrame(optrows,columns=['case','country','firm_floor','signed_option','max_gross_exercise']).to_csv(out/'absolute_authorities.csv',index=False)
