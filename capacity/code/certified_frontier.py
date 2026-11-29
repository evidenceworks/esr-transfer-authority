"""Exact holder bounds and annual settlement at the reported authority allocations."""
from pathlib import Path
from fractions import Fraction
import argparse,json,math,shutil,subprocess,sys,time
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.sparse import vstack
from analysis_inputs import joint_inputs
from capacity_study import make_problem,emit_policy,bounds

ROOT=Path(__file__).resolve().parents[2]
TOL=1e-7

def require(condition,message):
    if not condition: raise ValueError(message)

def check_pair(d,out):
    """Reconstruct the inequality system and check the retained Farkas multipliers."""
    m=make_problem(d,('France','Netherlands'));nv=len(m['bounds'])
    G=vstack([m['A_ub'],m['A_eq'],-m['A_eq']],format='csr')
    rhs=np.r_[m['b_ub'],m['b_eq'],-m['b_eq']]
    source=ROOT/'capacity/reference/pair_farkas.npz'
    with np.load(source,allow_pickle=False) as proof:
        w=np.zeros(G.shape[0]);lw=np.zeros(nv);uw=np.zeros(nv)
        for a,index,value in [(w,'row','weights'),(lw,'lower','lower_weights'),(uw,'upper','upper_weights')]:
            idx=proof[index];v=proof[value]
            require(idx.ndim==1 and idx.dtype.kind in 'iu' and v.ndim==1 and len(idx)==len(v) and len(np.unique(idx))==len(idx) and np.all(idx>=0) and np.all(idx<len(a)) and np.all(np.isfinite(v)),'Invalid Farkas multipliers.')
            a[idx]=v
    lo=np.array([v if v is not None else 0 for v,_ in m['bounds']]);hi=np.array([v if v is not None else 0 for _,v in m['bounds']])
    require(np.all(lw[[i for i,(l,h) in enumerate(m['bounds']) if l is None]]==0) and np.all(uw[[i for i,(l,h) in enumerate(m['bounds']) if h is None]]==0),'Multiplier on an infinite bound.')
    station=float(np.max(np.abs(G.T@w-lw+uw)))
    # Use the same ordered binary64 accumulation as the other certificate checks.
    from numerics import ordered_dot
    neg=float(ordered_dot(rhs,w)-ordered_dot(lo,lw)+ordered_dot(hi,uw))
    minimum=float(min(w.min(),lw.min(),uw.min()))
    require(math.isfinite(neg) and math.isfinite(station) and abs(neg+1)<TOL and station<TOL and minimum>=-1e-10,'France–Netherlands certificate failed.')
    rec={'countries':['France','Netherlands'],'method':'Retained multipliers checked against reconstructed constraints','certificate_rhs':neg,'max_stationarity':station,'minimum_multiplier':minimum}
    shutil.copyfile(source,out/'pair_farkas.npz')
    (out/'pair_certificate.json').write_text(json.dumps(rec,indent=2)+'\n')

def solve_witness(d,selected,cert,k,out):
    col='six_country_authority_Mt' if k==6 else 'five_country_authority_Mt'
    u=selected[col].to_numpy(); menu=[c for c,v in zip(d['names'],u) if v>TOL]
    require(np.isfinite(u).all() and (u>=0).all() and len(menu)==k and np.all(u[np.abs(u)<=TOL]==0),'Invalid authority vector.')
    if k==5: require(menu==cert['subsets']['5']['survivors'][0],'Five-country group mismatch.')
    lim=float(Fraction(cert['unrestricted_lower_fraction'] if k==6 else cert['five_lower_fraction']))
    rate=np.r_[np.full(5,.1),np.full(5,.15)]
    cap=np.maximum(0,np.maximum(d['a'][None,:,:]*rate,d['a'][None,:,:]-d['p']).sum(axis=2).max(axis=0)-d['floor'])
    ceilings=np.maximum(0,d['capacity']) if k==6 else cap
    require(abs(u.sum()-lim)<TOL and np.all(u<=ceilings+TOL),'Reported authority fails its bound.')
    m=make_problem(d,tuple(menu));obj=np.zeros(len(m['bounds']));obj[m['option']]=1;bd=list(m['bounds'])
    for i,j in enumerate(m['option']):bd[j]=(u[i],u[i])
    r=linprog(obj,A_ub=m['A_ub'],b_ub=m['b_ub'],A_eq=m['A_eq'],b_eq=m['b_eq'],bounds=bd,method='highs-ipm',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    require(r.success,r.message)
    x=r.x;lo=np.array([-np.inf if a is None else a for a,b in bd]);hi=np.array([np.inf if b is None else b for a,b in bd])
    error=float(max(0,np.abs(m['A_eq']@x-m['b_eq']).max(),np.maximum(0,m['A_ub']@x-m['b_ub']).max(),(lo-x).max(),(x-hi).max()))
    require(np.isfinite(x).all() and error<TOL and abs(r.fun-lim)<TOL and np.max(np.abs(x[m['option']]-u))<TOL,'Annual witness failed.')
    rec={'status':'optimal','method':'Exact resource bound and annual LP witness at reported authority','lp_status':int(r.status),'exact_lower_bound_Mt':lim,'max_constraint_violation_Mt':error,'countries':menu}
    if k==6:
        rec.update(minimum_counterparties=6,total_authority_Mt=float(r.fun))
        pd.DataFrame({'country':d['names'],'authority_Mt':u,'binding_capacity_Mt':d['capacity']}).to_csv(out/'minimum_menu.csv',index=False)
        (out/'cardinality_result.json').write_text(json.dumps(rec,indent=2)+'\n')
    else:
        rec.update(maximum_option_countries=5,minimum_volume_Mt=float(r.fun))
        pd.DataFrame({'country':d['names'],'authority_Mt':u,'maximum_route_authority_Mt':cap}).to_csv(out/'menu.csv',index=False)
        (out/'result.json').write_text(json.dumps(rec,indent=2)+'\n')
    np.savez_compressed(out/'annual_solution.npz',solution=x)
    emit_policy(d,m,x,out,prefix='six_country' if k==6 else 'budgeted')
    return rec

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();out=a.output.resolve()
    cap=out/'capacity';fiv=out/'frontier/5';four=out/'frontier/4'
    for p in (cap,fiv,four):p.mkdir(parents=True,exist_ok=False)
    subprocess.run([sys.executable,str(ROOT/'extensions/exact_certificate.py'),str(ROOT),str(out/'holder_certificate')],check=True,cwd=ROOT)
    cert=json.loads((out/'holder_certificate/rational_certificate.json').read_text());d=joint_inputs(ROOT/'capacity/data')
    L=Fraction(cert['unrestricted_lower_fraction']);five=Fraction(cert['five_lower_fraction'])
    require(cert['subsets']['4']['survivors']==[] and len(cert['subsets']['5']['survivors'])==1 and cert['subsets']['4']['best_upper_slack_Mt']<0,'Holder exclusions failed.')
    require(five-L==Fraction(cert['premium_fraction']) and float(five-L)>TOL and abs(float(L)-d['L'])<TOL,'Exact volume bounds failed.')
    selected=pd.read_csv(ROOT/'capacity/reference/selected_authorities.csv',float_precision='round_trip').set_index('country')
    require(selected.index.is_unique and set(selected.index)==set(d['names']),'Country vector mismatch.')
    selected=selected.loc[d['names']]
    require(np.max(np.abs(selected.floor_Mt.to_numpy()-d['floor']))<TOL and np.max(np.abs(selected.option_ceiling_at_global_cut_Mt.to_numpy()-d['capacity']))<TOL,'Reference country bounds differ.')
    bounds(d,cap)
    sixrec=solve_witness(d,selected,cert,6,cap);print('Six-holder annual settlement verified.',flush=True)
    fiverec=solve_witness(d,selected,cert,5,fiv);print('Five-holder annual settlement verified.',flush=True)
    fourrec={'maximum_option_countries':4,'status':'infeasible','minimum_volume_Mt':None,'method':'Exact resource certificate','groups_tested':math.comb(len(d['names']),4),'best_upper_slack_Mt':cert['subsets']['4']['best_upper_slack_Mt']}
    (four/'result.json').write_text(json.dumps(fourrec,indent=2)+'\n');pd.DataFrame([fiverec,fourrec]).to_csv(out/'frontier/volume_frontier.csv',index=False)
    check_pair(d,cap)
    print('Holder exclusions and volume bounds verified.',flush=True)

if __name__=='__main__':main()
