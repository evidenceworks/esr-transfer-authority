"""Check whether the prefix bound depends on cumulative ETS availability."""
from pathlib import Path
import argparse,xml.etree.ElementTree as ET,json
import numpy as np,pandas as pd
ap=argparse.ArgumentParser();ap.add_argument('--annual',type=Path,required=True);ap.add_argument('--cuts',type=Path,required=True);ap.add_argument('--ets',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args()
a=pd.read_csv(args.annual);names=set(a.country);ceilings={}
for row in ET.parse(args.ets).getroot().findall('.//{*}tr'):
 cells=row.findall('{*}td')
 if len(cells)!=2:continue
 name=' '.join(''.join(cells[0].itertext()).split());digits=''.join(x for x in ''.join(cells[1].itertext()) if x.isdigit())
 if name in names and digits:ceilings[name]=int(digits)/1e6
rows=[]
for (sc,c),g in a.groupby(['scenario','country']):
 g=g.sort_values('year');A=g.allocation.to_numpy();E=g.emissions.to_numpy();debit=E+g.land_deduction.to_numpy()-A
 loan=np.r_[.075*A[1:6],.05*A[6:10],0.]
 # This upper bound allows the entire notified total from the first account,
 # while preserving the annual eligibility condition.
 cut=debit.cumsum()-np.minimum(ceilings.get(c,0),np.maximum(debit,0).cumsum())-loan
 rows.append((sc,c,float(max(0,cut.max())),int(g.year.iloc[cut.argmax()])))
t=pd.DataFrame(rows,columns=['scenario','country','gross_bound_without_cumulative_ETS','peak_year_relaxed'])
ref=pd.read_csv(args.cuts).query('year==2030')[['scenario','country','gross_import_bound','protected_floor']]
t=t.merge(ref,on=['scenario','country'],validate='one_to_one');t['change']=t.gross_bound_without_cumulative_ETS-t.gross_import_bound
lower=t.groupby('scenario').gross_bound_without_cumulative_ETS.sum()-t.groupby('country').protected_floor.first().sum()
assert t.change.abs().max()<1e-8
args.output.mkdir(parents=True,exist_ok=True);t.to_csv(args.output/'relaxed_ETS_bounds.csv',index=False)
record={'country_path_comparisons':len(t),'maximum_absolute_difference_Mt':float(t.change.abs().max()),'option_lower_without_schedule_Mt':float(lower.max()),'binding_path':lower.idxmax()}
(args.output/'relaxed_ETS_bound_summary.json').write_text(json.dumps(record,indent=2)+'\n');print(json.dumps(record,indent=2))
