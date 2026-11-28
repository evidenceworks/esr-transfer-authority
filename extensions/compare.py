"""One-factor sensitivity of the annual mixed-integer model."""
import os,sys,json
from pathlib import Path
os.environ.update(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
repo,output=map(Path,sys.argv[1:3])
mode=sys.argv[3]
sys.path.insert(0,str(repo/'capacity/code'))
import numpy as np
import analysis_inputs as ai
import volume_budget as vb
from account_model import build_problem
baseline=ai.joint_inputs(repo/'capacity/data') if mode=='fixed_floor' else None
if mode in ('retention','fixed_floor'):
    original=ai.paths
    ai.paths=lambda e,r,d:original(e,r,d,.35)
if mode=='precision':
    prepare=ai.prepare
    def inward(path,corner):
        names,a,e,f,rate,delta,labels=prepare(path,corner)
        if corner=='adverse':
            names,a,e0,f,r0,d0,labels=prepare(path,'central')
            e=e0+.04
            import pandas as pd
            errors=pd.read_csv(path/'projection_discrepancies.csv')
            for j,(_,group) in enumerate(errors.groupby(['vintage','year']),1):
                group=group.set_index('country').loc[names]
                old=group.emissions_mt_vintage.to_numpy()-.04
                recent=group.emissions_mt_2026.to_numpy()+.04
                rate[j]=recent/old-1
                delta[j]=recent-old
        return names,a,e,f,rate,delta,labels
    ai.prepare=inward
d=ai.joint_inputs(repo/'capacity/data')
if baseline:
    d['floor']=baseline['floor']
    d['lower']=d['gross'].sum(1)-d['floor'].sum()
    d['binding']=d['lower'].argmax()
    d['L']=d['lower'].max()
def problem(data):
    m=build_problem(data['names'],data['labels'],data['a'],data['p'],np.zeros_like(data['a']),
        data['schedule'],data['f'],data['b'],5,[],'options',options='absolute',q_limit=1,
        book=True if mode=='route' else 'review_positive',bank_relax=mode=='bank',
        first_groups=data['groups'],transfer_route='verified_or_advance')
    if baseline:
        cols=m['A_ub'].tocsc()
        for i,j in enumerate(m['option']):
            rr=cols.indices[cols.indptr[j]:cols.indptr[j+1]]
            assert len(rr)==52 and np.allclose(m['b_ub'][rr],m['protected'][i])
            m['b_ub'][rr]=data['floor'][i]
    return m
vb.make_problem=problem
# Retain the complete primal vector and matrices' maximum constraint error.
# The reference ledger applies only to the original stock and transfer rules.
vb.emit_policy=lambda *a,**kw:None
output.mkdir(parents=True,exist_ok=True)
(output/'design.json').write_text(json.dumps({'mode':mode,'lower_cut':d['L'],'F':sum(d['floor']),'binding':d['labels'][d['binding']]}))
for k in (list(map(int,sys.argv[4:])) or [6,5,4]):
    print(vb.solve_budget(d,output/str(k),k),flush=True)
