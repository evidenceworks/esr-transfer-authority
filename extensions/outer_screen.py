"""Independent prefix and holder screen using only source tables, no annual model imports."""
from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1] / "code"))
from numerics import retention_weights
from itertools import combinations
import xml.etree.ElementTree as ET
import numpy as np,pandas as pd
data=Path(sys.argv[1])/'data'
out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
national=pd.read_csv(data/'esr_country_year_exact_aea.csv')
names=sorted(national.country.unique());t=list(range(2021,2031))
def mat(field):
 return national.pivot(index='country',columns='year',values=field).loc[names,t].values
a=mat('allocation_tonnes')/1e6
e=mat('emissions_mt')
f=np.zeros(27)
for tr in ET.parse(data/'ets_2025_1405_actual.xhtml').getroot().findall('.//{*}tr'):
 cells=[' '.join(''.join(td.itertext()).split()) for td in tr.findall('{*}td')]
 if len(cells)==2 and cells[0] in names:f[names.index(cells[0])]=int(''.join(x for x in cells[1] if x.isdigit()))/1e6
errors=pd.read_csv(data/'projection_discrepancies.csv')
loan=np.zeros_like(a);loan[:,:5]=.075*a[:,1:6];loan[:,5:9]=.05*a[:,6:]
def paths(lam):
 allpaths=[];labels=[]
 for h in [0.,.05]:
  for delta in [0.,.05]:
   scenarios=[('reference',np.zeros_like(e[:,5:]))]
   for form in ['prop','abs']:
    for (v,y),df in errors.groupby(['vintage','year']):
     df=df.set_index('country').loc[names];old=df.emissions_mt_vintage.values-delta;obs=df.emissions_mt_2026.values+delta
     shock=(obs/old-1)[:,None]*(e[:,5:]+delta) if form=='prop' else (obs-old)[:,None]
     scenarios.append((f'{form}_{v}_{y}',shock*retention_weights(lam)))
   for tag,shock in scenarios:
    allpaths.append(np.column_stack((e[:,:5]+h,e[:,5:]+delta+shock)));labels.append(f'{h}_{delta}_{tag}')
 return np.array(allpaths),labels
rows=[];front=[];country=[]
for lam in [0,.2,.3,.35,.375,.39,.395,.4,.405,.41,.425,.45,.5,.6,1]:
 p,labels=paths(lam);short=p-a
 credits=np.minimum(short.clip(min=0).cumsum(2),f[None,:,None])
 g=short.cumsum(2)-credits-loan
 G=np.maximum.accumulate(g.clip(min=0),axis=2)
 F=np.maximum(-g[:,:,-1],0).min(0)
 bound=G[:,:,-1].sum(1)-sum(F);binding=bound.argmax();L=max(0,bound.max())
 margin=-g[:,:,-1].sum(1)
 rows.append((lam,sum(F),L,labels[binding],min(margin)))
 if lam!=.4:continue
 for i,name in enumerate(names):
  country.append((name,F[i],G[binding,i,-1],-g[binding,i,-1],G[binding,i,-1]-g[binding,i,-1]-F[i]))
 # At each prefix even a freely authorized holder cannot sell more than the sum
 # of annual route maxima. Signed volume counts once and applies across all years.
 R=np.maximum(a*np.r_[np.full(5,.1),np.full(5,.15)],a-p).cumsum(2)
 if '--free-routes' in sys.argv:R=np.full_like(R,np.inf)
 if '--terminal' in sys.argv:
  g=g[:,:,-1:];G=np.maximum(g,0);R=np.full_like(g,np.inf)
 base=np.minimum(-g,np.minimum(R,F[None,:,None])-G)
 gain=np.minimum(-g,R-G)-base
 # shape (country, scenario*time); every prefix must have nonnegative clearing slack.
 b=base.sum(1).ravel();gain=gain.transpose(1,0,2).reshape(27,-1)
 # When k=5, keep every survivor and solve a small relaxation to minimize U.
 for k in range(1,7):
  best=-np.inf;feas=0;sets=0;bestix=None
  for subset in combinations(range(27),k):
   worst=np.min(b+gain[list(subset)].sum(0));sets+=1
   if worst>=-1e-8:
    feas+=1
    if k==5 and '--terminal' not in sys.argv:
     from scipy.optimize import linprog
     from scipy.sparse import lil_matrix
     # For each path-prefix the sum of min(A_i, B_i + U_i) >= 0
     # is equivalent to the 2^k affine inequalities obtained by choosing
     # one term at each of k holders. All non-holders remain at base.
     others=[i for i in range(27) if i not in subset]
     constant=base[:,others,:].sum(axis=1)
     aa=np.minimum(-g,R-G)
     bb=F[None,:,None]-G
     matrix=[];rhs=[];provenance=[]
     for bits in range(1<<k):
      h=[j for j in range(k) if bits>>j&1]
      plus=constant.copy()
      for j,i in enumerate(subset):plus+=bb[:,i,:] if j in h else aa[:,i,:]
      row=[-float(j in h) for j in range(k)]
      pos=np.unravel_index(np.argmin(plus),plus.shape)
      matrix.append(row);rhs.append(plus[pos]);provenance.append((labels[pos[0]],int(2030 if '--terminal' in sys.argv else pos[1]+2021)))
     sol=linprog(np.ones(k),A_ub=matrix,b_ub=rhs,bounds=(0,None),method='highs')
     assert sol.success
     pd.DataFrame([{'coefficients':str(row),'rhs':r,'branch':p1,'end_year':p2,'dual':dual} for row,r,(p1,p2),dual in zip(matrix,rhs,provenance,sol.ineqlin.marginals)]).to_csv(out/'five_holder_affine_cuts.csv',index=False)
     pd.DataFrame({'country':[names[i] for i in subset],'relaxed_U':sol.x,'objective':sol.fun}).to_csv(out/'five_holder_outer_optimum.csv',index=False)
   if worst>best:best=worst;bestix=subset
  front.append((k,sets,feas,best,' | '.join(names[i] for i in bestix)))
pd.DataFrame(rows,columns=['lambda','baseline_F_Mt','volume_lower_Mt','binding','minimum_terminal_margin_Mt']).to_csv(out/'persistence_grid.csv',index=False)
pd.DataFrame(front,columns=['k','subsets','surviving_necessary_screen','largest_worst_prefix_slack_Mt','example_maximizer']).to_csv(out/'subset_screen.csv',index=False)
pd.DataFrame(country,columns=['country','floor','critical_G','critical_b','critical_c']).to_csv(out/'independent_cuts.csv',index=False)
