"""Quantity and counterparty requirements for the 52-path allowance contract."""
from pathlib import Path
import argparse,json
import numpy as np,pandas as pd
from scipy.optimize import milp,Bounds,LinearConstraint,linprog
from scipy.sparse import hstack,vstack,csr_matrix,coo_matrix
from analysis_inputs import joint_inputs
from account_model import build_problem
from trace_policy import trace


def make_problem(d,option_countries=None):
    return build_problem(d['names'],d['labels'],d['a'],d['p'],np.zeros_like(d['a']),d['schedule'],d['f'],d['b'],5,[],'options',options='absolute',q_limit=1,book='review_positive',first_groups=d['groups'],transfer_route='verified_or_advance',option_countries=option_countries)


def bounds(d,out):
    pd.DataFrame({'country':d['names'],'floor_Mt':d['floor'],'binding_import_bound_Mt':d['gross'][d['binding']],'binding_terminal_balance_Mt':d['b'][d['binding']],'option_ceiling_at_global_cut_Mt':d['capacity']}).to_csv(out/'binding_country_capacity.csv',index=False)
    candidates=[]
    for i,c in enumerate(d['names']):
        for j in range(i+1,len(d['names'])):
            total=d['capacity'][i]+d['capacity'][j]
            if total>=d['L']-1e-8:candidates.append({'country_1':c,'country_2':d['names'][j],'capacity_sum_Mt':total})
    pd.DataFrame(candidates).to_csv(out/'two_country_candidates.csv',index=False)
    record={'paths':len(d['labels']),'floor_Mt':float(d['floor'].sum()),'minimum_volume_lower_Mt':d['L'],'binding_path':d['labels'][d['binding']],'largest_single_country_ceiling_Mt':float(d['capacity'].max()),'largest_two_country_ceiling_Mt':float(np.sort(d['capacity'])[-2:].sum()),'two_country_candidates':candidates}
    (out/'quantity_bounds.json').write_text(json.dumps(record,indent=2)+'\n');return record


def cardinality(d,out,verbose=False):
    model=make_problem(d);nv=len(model['bounds']);capacity=d['capacity'];eligible=np.flatnonzero(capacity>1e-7);nz=len(eligible)
    lo=np.array([v if v is not None else -np.inf for v,_ in model['bounds']]);hi=np.array([v if v is not None else np.inf for _,v in model['bounds']])
    hi[model['option']]=np.maximum(0,capacity)
    eq=hstack([model['A_eq'],csr_matrix((len(model['b_eq']),nz))],format='csr');ub=hstack([model['A_ub'],csr_matrix((len(model['b_ub']),nz))],format='csr')
    rr=[];cc=[];vv=[];rhs=[]
    for k,i in enumerate(eligible):
        rr.extend([k,k]);cc.extend([int(model['option'][i]),nv+k]);vv.extend([1.,-capacity[i]]);rhs.append(0.)
    row=len(rhs)
    for v in model['option']:rr.append(row);cc.append(int(v));vv.append(1.)
    rhs.append(d['L']+1e-7)
    extra=coo_matrix((vv,(rr,cc)),shape=(len(rhs),nv+nz)).tocsr();matrix=vstack([eq,ub,extra],format='csr')
    lower=np.r_[model['b_eq'],np.full(len(model['b_ub'])+len(rhs),-np.inf)];upper=np.r_[model['b_eq'],model['b_ub'],rhs]
    vl=np.r_[lo,np.zeros(nz)];vu=np.r_[hi,np.ones(nz)];objective=np.r_[np.zeros(nv),np.ones(nz)]
    res=milp(objective,integrality=np.r_[np.zeros(nv),np.ones(nz)],bounds=Bounds(vl,vu),constraints=LinearConstraint(matrix,lower,upper),options={'mip_rel_gap':0,'disp':verbose})
    assert res.success,res.message
    x=res.x;error=max(0,np.max(matrix@x-upper),np.max(lower-matrix@x),np.max(vl-x),np.max(x-vu))
    assert error<1e-7 and abs(res.fun-res.mip_dual_bound)<1e-7
    positive=x[model['option']]>1e-7
    record={'status':int(res.status),'minimum_counterparties':int(round(res.fun)),'mip_dual_bound':float(res.mip_dual_bound),'mip_gap':float(res.mip_gap),'max_constraint_violation_Mt':float(error),'total_authority_Mt':float(x[model['option']].sum()),'countries':[c for c,z in zip(d['names'],positive) if z]}
    pd.DataFrame({'country':d['names'],'authority_Mt':x[model['option']],'binding_capacity_Mt':capacity}).to_csv(out/'minimum_menu.csv',index=False)
    np.savez_compressed(out/'cardinality_solution.npz',solution=x)
    (out/'cardinality_result.json').write_text(json.dumps(record,indent=2)+'\n')
    return model,x[:nv],record


def emit_policy(d,model,x,out,prefix='six_country'):
    idx=pd.MultiIndex.from_product([d['labels'],d['names'],range(2021,2031)],names=['scenario','country','year']);df=pd.DataFrame(index=idx);shape=d['p'].shape
    for key,value in [('allocation',d['a']),('emissions',d['p']),('land_deduction',np.zeros_like(d['a'])),('ets',x[model['ets']]),('bank_or_borrow',x[model['bank']]),('gross_in',x[model['buy']]),('gross_out',x[model['sell']])]:df[key]=np.broadcast_to(value,shape).ravel()
    df['net_import']=df.gross_in-df.gross_out
    for key,value in [('signed_option',x[model['option']][None,:,None]),('protected_floor',d['floor'][None,:,None]),('advance_in',x[model['prebuy']]),('advance_out',x[model['presell']])]:df[key]=np.broadcast_to(value,shape).ravel()
    error=trace(df.reset_index(),[],out,prefix,'verified_or_advance')
    (out/'policy_provenance.json').write_text(json.dumps({'maximum_instrument_trace_error_Mt':float(error)},indent=2)+'\n')


def pair_certificate(d,out):
    model=make_problem(d,('France','Netherlands'));nv=len(model['bounds'])
    G=vstack([model['A_ub'],model['A_eq'],-model['A_eq']],format='csr');rhs=np.r_[model['b_ub'],model['b_eq'],-model['b_eq']]
    phase=hstack([G,-np.ones((G.shape[0],1))],format='csr')
    r=linprog(np.r_[np.zeros(nv),1.],A_ub=phase,b_ub=rhs,bounds=model['bounds']+[(0,None)],method='highs-ipm',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    assert r.success and r.fun>1e-8,r.message
    w=-r.ineqlin.marginals;lw=r.lower.marginals[:nv];uw=-r.upper.marginals[:nv]
    lo=np.array([v if v is not None else 0. for v,_ in model['bounds']]);hi=np.array([v if v is not None else 0. for _,v in model['bounds']])
    station=G.T@w-lw+uw;negative=rhs@w-lo@lw+hi@uw
    result={'countries':['France','Netherlands'],'phase_I_violation_Mt':float(r.fun),'certificate_rhs':float(negative/r.fun),'max_stationarity':float(np.max(np.abs(station))/r.fun),'minimum_multiplier':float(min(w.min(),lw.min(),uw.min()))}
    assert abs(result['certificate_rhs']+1)<1e-7 and result['max_stationarity']<1e-7 and result['minimum_multiplier']>=-1e-10
    np.savez_compressed(out/'pair_farkas.npz',row=np.flatnonzero(w),weights=w[w!=0]/r.fun,lower=np.flatnonzero(lw),lower_weights=lw[lw!=0]/r.fun,upper=np.flatnonzero(uw),upper_weights=uw[uw!=0]/r.fun)
    (out/'pair_certificate.json').write_text(json.dumps(result,indent=2)+'\n');return result


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--data',type=Path,default=Path(__file__).resolve().parents[1]/'data');ap.add_argument('--output',type=Path,required=True);ap.add_argument('--task',choices=['bounds','cardinality','pair','core'],default='bounds');ap.add_argument('--verbose',action='store_true');args=ap.parse_args()
    args.output.mkdir(parents=True,exist_ok=True);d=joint_inputs(args.data);print(json.dumps(bounds(d,args.output)),flush=True)
    if args.task in ('cardinality','core'):
        model,x,r=cardinality(d,args.output,args.verbose);emit_policy(d,model,x,args.output);print(json.dumps(r),flush=True)
    if args.task in ('pair','core'):print(json.dumps(pair_certificate(d,args.output)),flush=True)

if __name__=='__main__':main()
