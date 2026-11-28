"""The global volume frontier under limits on supplemental authority holders."""
from pathlib import Path
import argparse,json,time
import numpy as np,pandas as pd
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import hstack,vstack,csr_matrix,coo_matrix
from analysis_inputs import joint_inputs
from capacity_study import make_problem,emit_policy


def solve_budget(d,out,maximum,verbose=False):
    out.mkdir(parents=True,exist_ok=True);started=time.perf_counter();model=make_problem(d);nv=len(model['bounds'])
    rate=np.r_[np.full(5,.1),np.full(5,.15)]
    capacity=np.maximum(0,np.maximum(d['a'][None,:,:]*rate,d['a'][None,:,:]-d['p']).sum(axis=2).max(axis=0)-d['floor'])
    eligible=np.flatnonzero(capacity>1e-7);nz=len(eligible)
    lo=np.array([x if x is not None else -np.inf for x,_ in model['bounds']]);hi=np.array([x if x is not None else np.inf for _,x in model['bounds']]);hi[model['option']]=capacity
    eq=hstack([model['A_eq'],csr_matrix((len(model['b_eq']),nz))],format='csr');ub=hstack([model['A_ub'],csr_matrix((len(model['b_ub']),nz))],format='csr')
    rr=[];cc=[];vv=[];rhs=[]
    for k,i in enumerate(eligible):rr.extend([k,k]);cc.extend([int(model['option'][i]),nv+k]);vv.extend([1.,-capacity[i]]);rhs.append(0.)
    row=len(rhs)
    for k in range(nz):rr.append(row);cc.append(nv+k);vv.append(1.)
    rhs.append(float(maximum));extra=coo_matrix((vv,(rr,cc)),shape=(len(rhs),nv+nz)).tocsr()
    matrix=vstack([eq,ub,extra],format='csr');lower=np.r_[model['b_eq'],np.full(len(model['b_ub'])+len(rhs),-np.inf)];upper=np.r_[model['b_eq'],model['b_ub'],rhs]
    vl=np.r_[lo,np.zeros(nz)];vu=np.r_[hi,np.ones(nz)];objective=np.zeros(nv+nz);objective[model['option']]=1
    result=milp(objective,integrality=np.r_[np.zeros(nv),np.ones(nz)],bounds=Bounds(vl,vu),constraints=LinearConstraint(matrix,lower,upper),options={'mip_rel_gap':0,'disp':verbose})
    assert result.status in (0,2),result.message
    record={'maximum_option_countries':maximum,'status':int(result.status),'minimum_volume_Mt':None if result.fun is None else float(result.fun),'seconds':time.perf_counter()-started}
    if result.x is not None:
        x=result.x;error=max(0,np.max(matrix@x-upper),np.max(lower-matrix@x),np.max(vl-x),np.max(x-vu))
        assert error<1e-7 and abs(result.fun-result.mip_dual_bound)<1e-7
        record.update(mip_dual_bound=float(result.mip_dual_bound),mip_gap=float(result.mip_gap),max_constraint_violation_Mt=float(error),countries=[d['names'][i] for k,i in enumerate(eligible) if x[nv+k]>.5])
        pd.DataFrame({'country':d['names'],'authority_Mt':x[model['option']],'maximum_route_authority_Mt':capacity}).to_csv(out/'menu.csv',index=False)
        np.savez_compressed(out/'solution.npz',solution=x)
        emit_policy(d,model,x[:nv],out,prefix='budgeted')
    else:record['interpretation']='Infeasible under the stated annual constraints; all smaller country counts are also infeasible by set inclusion.'
    (out/'result.json').write_text(json.dumps(record,indent=2)+'\n');return record


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--data',type=Path,default=Path(__file__).resolve().parents[1]/'data');ap.add_argument('--output',type=Path,required=True);ap.add_argument('--maxima',type=int,nargs='+',default=[5,4]);ap.add_argument('--verbose',action='store_true');args=ap.parse_args()
    args.output.mkdir(parents=True,exist_ok=True);d=joint_inputs(args.data);records=[]
    for k in args.maxima:
        record=solve_budget(d,args.output/str(k),k,args.verbose);records.append(record);print(json.dumps(record),flush=True)
        if record['status']==2:break
    pd.DataFrame(records).to_csv(args.output/'volume_frontier.csv',index=False)

if __name__=='__main__':main()
