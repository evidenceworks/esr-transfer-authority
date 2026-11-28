"""Bound external availability using the ESA history only. Input: external_inputs_and_bounds.csv."""
import csv,sys
from decimal import Decimal as D
rows=list(csv.DictReader(open(sys.argv[1])))
caps=sum(D(sum(map(int,r['AEA_tonnes'].split()))+int(r['ETS_tonnes']))/D(1000000)+D(r['land_cap_Mt']) for r in rows)
floor=sum(D(r['WEM_hist_lower']) for r in rows)
print('External original issues plus maximum ETS and land:',caps,'Mt')
print('Lower bound on 2021–25 domestic use alone:',floor,'Mt')
print('Net upper if external emissions are zero in all five future years:',caps-floor,'Mt')
print('Enlarged-pool shortage at least:',D('114.662774')-(caps-floor),'Mt')
