"""Additional conditional certificates for the annual transfer model."""
from pathlib import Path
import argparse,json,time
import numpy as np,pandas as pd
from scipy.optimize import linprog,brentq
from independent_frontier import load_inputs,assemble

def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
 rows=[]
 for lam in [0,.2,.3,.35,.4,.405,.41,.415,.42,.45,.5,.6,1.]:
  d=load_inputs(a.root,lam);i=int(d['b'].sum(axis=1).argmin());rows.append(dict(persistence=lam,lower_bound_Mt=d['L'],minimum_terminal_balance_Mt=float(d['b'].sum(axis=1)[i]),binding_path=d['labels'][i]))
 def margin(lam):return float(load_inputs(a.root,lam)['b'].sum(axis=1).min())
 root=brentq(margin,.41,.42,xtol=1e-13)
 pd.DataFrame(rows).to_csv(a.out/'persistence_resources.csv',index=False)
 (a.out/'aggregate_zero.json').write_text(json.dumps(dict(persistence=root,margin_Mt=margin(root),interpretation='Resource upper envelope only; annual feasibility is not implied by a nonnegative terminal balance.'),indent=2))
 # A feasible single-holder LP plus a positive aggregate lower bound proves
 # minimum cardinality one at lambda=.30. This repairs a rejected loose-tolerance MIP.
 d=load_inputs(a.root,.3);m=assemble(d);c=np.zeros(m['nv']);c[m['idx']['U']]=1
 for i,name in enumerate(d['names']):
  if name!='France':m['hi'][m['idx']['U'][i]]=0
 t=time.perf_counter();r=linprog(c,A_ub=m['Q'],b_ub=m['qr'],A_eq=m['E'],b_eq=m['er'],bounds=list(zip(m['lo'],m['hi'])),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9,'time_limit':300})
 rec=dict(status=int(r.status),message=r.message,seconds=time.perf_counter()-t,lower_bound_Mt=d['L'],objective=None if r.fun is None else float(r.fun),allowed_holder='France')
 if r.x is not None:
  x=r.x;rec['max_residual_Mt']=float(max(0,np.abs(m['E']@x-m['er']).max(),(m['Q']@x-m['qr']).max(),(m['lo']-x).max(),(x-m['hi']).max()));rec['positive_holders']=int(np.count_nonzero(x[m['idx']['U']]>1e-7));rec['lower_bound_attained']=abs(r.fun-d['L'])<1e-7 and rec['max_residual_Mt']<1e-7
  np.savez_compressed(a.out/'lambda03_one_holder_policy.npz',x=x,U=x[m['idx']['U']],bank=x[m['idx']['bank']],buy=x[m['idx']['buy']],sell=x[m['idx']['sell']],ets=x[m['idx']['ets']])
 (a.out/'lambda03_one_holder.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec),flush=True)
 # Source tables report annual emissions in Mt.
 data={'Iceland':([2876150,2802993,2729836,2656679,2583522,2510365,2437208,2364050,2290893,2217736],[2.9,2.9,2.8,2.9,2.8,2.7,2.6,2.5,2.4,2.3],1243732,.2), 'Norway':([25164459,24296764,23429068,22561373,21693677,20825982,19958287,19090591,18222896,17355200],[25.4,25.3,24.2,23.1,22.6,21.2,19.6,18.0,16.4,14.8],5785067,1.6)}
 from decimal import Decimal as D
 inputs=[];sums=[]
 for name,(aa,ee,ets,land) in data.items():
  for y,A,E in zip(range(2021,2031),aa,ee):inputs.append(dict(country=name,account_year=y,aea_tonnes=A,emissions_printed_Mt=str(E),emissions_status='inventory' if y<2025 else 'preliminary' if y==2025 else 'WAM projection submitted March 2025',precision_halfwidth_Mt='.05',allocation_source='ESA Decision 204/21/COL Annex II',emission_source='ESA Climate Progress Report 2026 Table 3 or 4'))
  base=D(sum(aa))/D(10**6)-sum(map(lambda z:D(str(z)),ee));total=base+D(ets)/D(10**6)+D(str(land));sums.append(dict(country=name,raw_printed_net_Mt=str(base),ETS_ceiling_Mt=str(D(ets)/D(10**6)),land_ceiling_Mt=str(land),central_optimistic_net_Mt=str(total),favorable_optimistic_net_Mt=str(total+D('.5'))))
 pd.DataFrame(inputs).to_csv(a.out/'ESA_NO_IS_source_cells.csv',index=False);pd.DataFrame(sums).to_csv(a.out/'ESA_NO_IS_envelope.csv',index=False)
 supply=sum(D(s['favorable_optimistic_net_Mt']) for s in sums)
 envelope=dict(external_favorable_upper_Mt=str(supply),EU_WEM_legal_enumerated_plus_external_WAM_Mt=str(D('-114.662774')+supply),EU_WEM_counterfactual_reserve_plus_external_WAM_Mt=str(D('-9.662774')+supply),design='Mixed EU27 WEM and ESA NO/IS WAM; all ETS and land ceilings granted, zero land debits, all 20 emissions cells moved down .05 Mt, timing and national availability relaxed. Upper bound, not an implementable policy or an EEA-wide WEM projection.',legal_caution='EU Regulation 2026/109 direct annual ETS restrictions are not assumed incorporated into the EEA adaptations. Positive outer bound establishes neither feasibility nor actual sale availability.')
 (a.out/'external_resource_envelope.json').write_text(json.dumps(envelope,indent=2));print(json.dumps(envelope),flush=True)
if __name__=='__main__':main()
