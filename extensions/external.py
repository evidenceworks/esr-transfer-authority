"""Inputs transcribed from ESA Decision 204/21/COL Annexes I-III,
ESA Climate Progress Report 2026 Tables 2-4, and JCD 269/2019 (land ceilings)."""
from decimal import Decimal as D
from pathlib import Path
import csv,sys
rows=[
('Iceland',3109329,[2876150,2802993,2729836,2656679,2583522,2510365,2437208,2364050,2290893,2217736],1243732,'0.2',['2.9','2.9','2.8','2.9','2.8'],'19.6','-1.1'),
('Norway',28925334,[25164459,24296764,23429068,22561373,21693677,20825982,19958287,19090591,18222896,17355200],5785067,'1.6',['25.4','25.3','24.2','23.1','22.6'],'32.2','2.0')]
out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
res=[]; million=D(1000000)
for name,base,aea,ets,land,hist,cut,balance in rows:
    hist_min=sum(map(D,hist))-5*D('.05')
    end_min=D(base)/million*(1-(D(cut)+D('.05'))/100)
    total=D(sum(aea))/million
    flex=D(ets)/million+D(land)
    upper=total-hist_min-end_min+flex
    res.append(dict(country=name,AEA_tonnes=' '.join(map(str,aea)),base2005_tonnes=base,ETS_tonnes=ets,land_cap_Mt=land,history_Mt=' '.join(hist),rounded_WEM_reduction_pct=cut,reported_WAM_cumulative=balance,WEM_hist_lower=hist_min,WEM_2030_lower=end_min,WEM_external_upper_Mt=upper,WAM_generous_center_Mt=D(balance)+flex))
with (out/'external_inputs_and_bounds.csv').open('w') as h:
 w=csv.DictWriter(h,res[0]);w.writeheader();w.writerows(res)
wem=sum(r['WEM_external_upper_Mt'] for r in res)
wam=sum(r['WAM_generous_center_Mt'] for r in res)
print('WEM donor upper if intermediate emissions zero:',wem,'remaining valid-condition EU gap:',D('114.662774')-wem)
print('Mixed WAM donor maximum at displayed terminal balances:',wam,'mixed relaxed balance:',wam-D('9.662774'),'display interval:',wam-D('9.662774')-D('.1'),wam-D('9.662774')+D('.1'))
