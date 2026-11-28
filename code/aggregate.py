"""Identify aggregate resource envelopes without imposing any geography on missing WEM years."""
import sys,itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
out=Path(sys.argv[1])
out.mkdir(parents=True,exist_ok=True)
d=Path(__file__).resolve().parents[1]/'data'
from numerical_inputs import prepare
n,a,e,f,*_=prepare('central')
agg=pd.read_csv(d/'EEA_ESR_2026.csv',thousands=',')
proj=agg[agg['Year 2'].between(2026,2030)].copy()
wem=proj.iloc[:,9].to_numpy();wam=proj.iloc[:,10].to_numpy()
hist=agg.loc[agg.Year.between(2021,2025),'Effort sharing emissions'].to_numpy()
assert list(wem)==[1907,1866,1814,1765,1714] and list(hist)==[2135,2062,2005,1999,1999]
yr=range(2021,2031)
pd.DataFrame(dict(year=yr,AEA_exact=a.sum(axis=0),EC_reference=e.sum(axis=0),EEA_WEM=np.r_[hist,wem],EEA_WAM_fallback=np.r_[hist,wam],EEA_minus_EC_reference=np.r_[hist,wam]-e.sum(axis=0))).to_csv(out/'annual_EU_reconciliation.csv',index=False)
lru=pd.read_csv(d/'own_lru_bounds.csv').query("corner=='central'").first_period_statutory_half_cap.sum()*2
bounds=[]
for hname,H,hr in [('EC_country_history',e[:,:5].sum(),27*5*.05),('EEA_EU_history',hist.sum(),5*.5)]:
    for sc,x in [('WEM',wem),('WAM_fallback',wam)]:
        margin=a.sum()+f.sum()-H-x.sum()
        r=hr+5*.5
        bounds.append((hname,sc,H,x.sum(),a.sum(),f.sum(),margin-f.sum(),margin,margin-r,margin+r,lru,105.,margin+r+262.2+105,(a.sum()+f.sum()-H-wam.sum())/(wem.sum()-wam.sum())))
pd.DataFrame(bounds,columns='history projection past_Mt future_Mt legal_AEA ETS_ceiling no_ETS full_ETS low_full high_full sum_AnnexIII_country_caps full_safety very_optimistic_Mt WEM_weight_zero_margin'.split()).to_csv(out/'EU_resource_envelopes.csv',index=False)
nat=pd.read_csv(d/'national_transcription.csv')
extra=[]
for sc,xs in [('WEM',[190.925548,169.448019]),('WAM',[184.71965,155.09046])]:
    for y,v in zip([2025,2030],xs):extra.append(('Poland',sc,y,v,'Final NECP Annex 2 Table 1.12 (WEM); Annex 1 Table 1.7 (WAM), kt / 1000'))
nat=pd.concat([nat,pd.DataFrame(extra,columns=nat.columns)],ignore_index=True)
nat.to_csv(out/'national_sources.csv',index=False)
end=pd.read_csv(d/'wem_table11_audit.csv').set_index('country')
series=[];reconcile=[]
updates={'Belgium','Denmark','Estonia','Germany','Ireland','Italy','Lithuania','Romania'}
fallback={'Denmark','Finland','Sweden','Germany'}
for i,c in enumerate(n):
    src='Polish final NECP June 2026' if c=='Poland' else ('2026 reporting cycle' if c in updates else '2025 reporting cycle')
    for k,y in enumerate(range(2026,2031),5):
        r=e[i,k]
        series.append((c,y,'EC_reference',r,r-.05,r+.05,'WEM fallback' if c in fallback else 'WAM',src,'SWD(2026)331 Table 12; printed 0.1 Mt'))
        exact=nat[(nat.country==c)&(nat.year==y)]
        row=exact[exact.scenario=='WEM']
        if c in fallback: val,lo,hi,status,loc=r,r-.05,r+.05,'EC WEM used as most recent projection','SWD Table 12 and chapter 4'
        elif len(row):
            val=row.Mt.item();lo=hi=val;status='national source; separate edition/scope';loc=row.locator.item()
        elif y==2030:
            b=end.loc[c];val=b.WEM_2030_nominal;lo=b.WEM_2030_lo;hi=b.WEM_2030_hi;status='derived rounded endpoint only';loc='SWD Table 11 / rounded Table 12 2005 base'
        else: val=lo=hi=np.nan;status='missing national WEM level';loc='catalogue DOI and acquisition.csv'
        series.append((c,y,'WEM',val,lo,hi,status,src,loc))
        for el in exact.itertuples():
            L,U=(r-.05,r+.05) if el.scenario=='WAM' else (end.loc[c].WEM_2030_lo,end.loc[c].WEM_2030_hi) if y==2030 else (np.nan,np.nan)
            reconcile.append((c,y,el.scenario,el.Mt,L,U,el.Mt-U if el.Mt>U else (el.Mt-L if el.Mt<L else 0) if np.isfinite(L) else np.nan))
pd.DataFrame(series,columns='country year series Mt lo hi evidence national_round locator'.split()).to_csv(out/'country_coverage.csv',index=False)
pd.DataFrame(reconcile,columns='country year scenario national_Mt EC_lower EC_upper distance_outside_interval'.split()).to_csv(out/'national_reconciliation.csv',index=False)
# Exact all-path Croatian result over a declared rectangular set, with observed 2030 milestone.
i=n.index('Croatia');assert f[i]==0
borrow=np.r_[.075*a[i,1:6],.05*a[i,6:],0.]
def gap(future):
    E=np.r_[e[i,:5],future];u=(E-a[i]).cumsum()-borrow;return max(0,u.max())-max(0,u[-1]),u.argmax()+2021,u[-1]
lo=nat.query("country=='Croatia' and scenario=='WEM' and year==2030").Mt.item()
hi=nat.query("country=='Croatia' and scenario=='WEM' and year==2025").Mt.item()
rr=[]
for x in itertools.product([lo,hi],repeat=4):
    vals=[*x,lo];rr.append([*vals,*gap(vals)])
pd.DataFrame(rr,columns=['E2026','E2027','E2028','E2029','E2030','HR_gap','peak_year','terminal_import']).to_csv(out/'HR_WEM_box_vertices.csv',index=False)
# Each prefix gap relative to the terminal account is an affine function of remaining emissions.
def prefix_v_terminal(z):
    E=np.r_[e[i,:5],[z]*4,lo];u=(E-a[i]).cumsum()-borrow;return max(u[:-1])-u[-1]
floor=brentq(prefix_v_terminal,0,25)
pd.DataFrame([dict(sufficient_common_floor=floor,lower_stress=lo,upper_stress=hi,box_max_gap=max(v[-3] for v in rr),minimum_terminal=min(v[-1] for v in rr),maximum_terminal=max(v[-1] for v in rr))]).to_csv(out/'HR_switch.csv',index=False)
