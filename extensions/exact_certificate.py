"""Outward-rounded exact resource screen. Only final net balances and maximum prefix
needs enter. No optimizer, route menu, policy file or imported model code."""
import csv,sys,json,math,itertools
from fractions import Fraction as Q
from pathlib import Path
from xml.etree import ElementTree as ET
import numpy as np
repo,out=map(Path,sys.argv[1:3]);out.mkdir(exist_ok=True,parents=True)
def rows(n):return list(csv.DictReader((repo/'data'/n).open()))
src=rows('esr_country_year_exact_aea.csv');err=rows('projection_discrepancies.csv')
names=sorted({r['country'] for r in src});years=range(2021,2031)
A={(r['country'],int(r['year'])):Q(r['allocation_tonnes'])/1000000 for r in src}
E={(r['country'],int(r['year'])):Q(r['emissions_mt']) for r in src}
ets={}
for tr in ET.parse(repo/'data/ets_2025_1405_actual.xhtml').getroot().findall('.//{*}tr'):
 c=[' '.join(''.join(x.itertext()).split()) for x in tr.findall('{*}td')]
 if len(c)==2 and c[0] in names:ets[c[0]]=Q(''.join(i for i in c[1] if i.isdigit()))/1000000
pairs=sorted({(r['vintage'],r['year']) for r in err})
er={(r['country'],(r['vintage'],r['year'])):(Q(r['emissions_mt_vintage']),Q(r['emissions_mt_2026'])) for r in err}
B=[];G=[];branch=[]
for h,c in itertools.product([Q(0),Q(1,20)],repeat=2):
 for form,pair in [('ref',None)]+list(itertools.product(['prop','abs'],pairs)):
  bs=[];gs=[]
  for n in names:
   gross=debit=eligible=Q(0)
   for j,y in enumerate(years):
    e=E[n,y]+(h if y<2026 else c)
    if y>=2026 and pair:
     old,obs=er[n,pair];shock=(obs+c)/(old-c)-1 if form=='prop' else obs-old+2*c
     e+=shock*Q(2,5)**(y-2026)*(e if form=='prop' else 1)
    diff=e-A[n,y];debit+=diff;eligible+=max(0,diff)
    loan=A.get((n,y+1),0)*(Q(3,40) if y<=2025 else Q(1,20))
    g=debit-min(eligible,ets.get(n,0))-loan;gross=max(gross,g)
   gs.append(gross);bs.append(-g)
  G.append(gs);B.append(bs);branch.append((str(h),str(c),form,pair))
F=[max(0,min(x)) for x in zip(*B)]
scale=10**9
# net exports <= b (holders) or min(b,F-G) (other countries). Round each upper
# bound UP, so a negative sum remains a rigorous contradiction.
T=np.array([[math.ceil(x*scale) for x in b] for b in B],dtype='int64')
base=np.array([[math.ceil(min(x,f-g)*scale) for x,f,g in zip(b,F,gs)] for b,gs in zip(B,G)],dtype='int64')
gain=(T-base).T;total=base.sum(1)
sets={}
for k in (4,5):
 keep=[];best=-10**16;largest_rejected=-10**16
 for ix in itertools.combinations(range(27),k):
  worst=int((total+gain[list(ix)].sum(0)).min())
  if worst>=0:keep.append([names[i] for i in ix])
  else:largest_rejected=max(largest_rejected,worst)
  best=max(best,worst)
 sets[k]=dict(survivors=keep,best_upper_slack_Mt=best/scale,nearest_rejected_upper_slack_Mt=largest_rejected/scale)
assert len(sets[4]['survivors'])==0 and len(sets[5]['survivors'])==1
H=set(sets[5]['survivors'][0]);bounds=[]
for split,pair in [({'Finland'},('2025','2025')),(H-{'Finland'},('2024','2025'))]:
 s=branch.index(('1/20','1/20','abs',pair))
 # selected subset carries its F+U-G constraint. Other holders use b and
 # nonholders use whichever of b and F-G is tighter.
 need=-sum((F[i]-G[s][i] if n in split else B[s][i] if n in H else min(B[s][i],F[i]-G[s][i])) for i,n in enumerate(names))
 bounds.append({'countries':sorted(split),'source_pair':pair,'bound_fraction':str(need),'Mt':float(need)})
L=max(sum(gs)-sum(F) for gs in G)
obj=sum(Q(r['bound_fraction']) for r in bounds)
record={'decimal_grid_upper_rounding_Mt':'1e-9 per country','subsets':sets,'five_holder_inequalities':bounds,'five_lower_fraction':str(obj),'five_lower_Mt':float(obj),'unrestricted_lower_fraction':str(L),'L_Mt':float(L),'premium_fraction':str(obj-L),'premium_Mt':float(obj-L)}
(out/'rational_certificate.json').write_text(json.dumps(record,indent=2))
print(json.dumps(record))
