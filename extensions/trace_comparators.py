"""Regenerate instrument records for the two attaining policies.
Usage: python trace_comparators.py REPRODUCTION EXPERIMENTS OUTPUT"""
from pathlib import Path
import sys,runpy
import numpy as np
import pandas as pd
from itertools import groupby
repo,experiments,out=map(Path,sys.argv[1:4]);cp=Path(__file__).with_name('compare.py')
sys.path.insert(0,str(repo/'capacity/code'))
import volume_budget,analysis_inputs
from capacity_study import emit_policy
import importlib,json
records=[]
for mode,k in [('retention',2),('precision',4)]:
    importlib.reload(analysis_inputs)
    # Load design and matrix setup from the comparator, stopping before its solve loop.
    ctx={};sys.argv=[str(cp),str(repo),str(out/mode),mode]
    exec(compile(cp.read_text().split('for k in (list(map')[0],str(cp),'exec'),ctx)
    d=ctx['d'];m=ctx['problem'](d)
    x=np.load(experiments/mode/str(k)/'solution.npz')['solution'][:len(m['bounds'])]
    emit_policy(d,m,x,out/mode,'policy')
    ann=pd.read_csv(out/mode/'policy_annual.csv.gz');bil=pd.read_csv(out/mode/'policy_bilateral.csv.gz');uses=pd.read_csv(out/mode/'policy_uses.csv.gz')
    a=ann.set_index(['scenario','year','country'])
    counter=bil.groupby(['scenario','year','buyer']).Mt.sum().reindex(a.index,fill_value=0)
    sell=bil.groupby(['scenario','year','seller']).Mt.sum().reindex(a.index,fill_value=0)
    use=uses.groupby(['scenario','year','country']).Mt.sum().reindex(a.index,fill_value=0)
    keys=['country','year','stage','seller','buyer','issuer','vintage']
    def common(data,cols,index):
        cols=[c for c in cols if c in data]
        return float(data.pivot_table(index=cols,columns=index,values='Mt',aggfunc='sum',fill_value=0).max(axis=1).sub(data.pivot_table(index=cols,columns=index,values='Mt',aggfunc='sum',fill_value=0).min(axis=1)).max())
    pre=bil[bil.stage.str.contains('advance',case=False)]
    errors=[abs(a.gross_in-counter).max(),abs(a.gross_out-sell).max(),abs(use-a.emissions).max(),common(pre,keys,'scenario')]
    for history in ('central','adverse'):
        sub=bil[(bil.year<=2025)&bil.scenario.str.startswith(history+'__')]
        errors.append(common(sub,keys,'scenario'))
    assert bil.seller.ne(bil.buyer).all() and bil.seller.eq(bil.issuer).all() and (bil.vintage==bil.year).all()
    assert max(errors)<1e-7 and np.isfinite(errors).all(),errors
    records.append(dict(mode=mode,annual=len(ann),bilateral=len(bil),uses=len(uses),max_error_Mt=max(errors),holder_count=sum(x[m['option']]>1e-7)))
(out/'ledger_checks.json').write_text(json.dumps(records,indent=2,default=float))
