"""Independent arithmetic and ledger audit of dated allowance commitments.

No scientific model module is imported. Source cells, published outputs and
transaction ledgers are read directly and checked against accounting identities.
"""
from pathlib import Path
from fractions import Fraction
import argparse, json, hashlib, xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
ap=argparse.ArgumentParser();ap.add_argument('--source',type=Path,required=True);ap.add_argument('--results',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--allow-extra-authority',action='store_true');args=ap.parse_args()
out=args.out;out.mkdir(parents=True,exist_ok=True)
src=args.source;results=args.results
current=pd.read_csv(src/'esr_country_year_exact_aea.csv')
discrepancy=pd.read_csv(src/'projection_discrepancies.csv')
names=sorted(current.country.unique());years=list(range(2021,2031));n=len(names)
a=current.pivot(index='country',columns='year',values='allocation_tonnes').loc[names,years].to_numpy()/1e6
e=current.pivot(index='country',columns='year',values='emissions_mt').loc[names,years].to_numpy()
xhtml=ET.parse(src/'ets_2025_1405_actual.xhtml').getroot();f=np.zeros(n)
for row in xhtml.findall('.//{*}tr'):
    cells=row.findall('{*}td')
    if len(cells)!=2:continue
    c=' '.join(''.join(cells[0].itertext()).split())
    if c in names:
        digits=''.join(x for x in ''.join(cells[1].itertext()) if x.isdigit())
        if digits:f[names.index(c)]=int(digits)/1e6
schedule=np.tile(f[:,None]/10,(1,10))
for i,c in enumerate(names):
    if c in ('Denmark','Luxembourg'):schedule[i]=[f[i]/5]*5+[0.]*5
    if c=='Sweden':schedule[i]=[0.]*4+[f[i]/6]*6
    if c=='Malta':schedule[i]=f[i]*np.array([.02]*4+[.07]*6)/.5
borrow=np.column_stack((a[:,1:6]*.075,a[:,6:10]*.05,np.zeros(n)))
allpaths={};future={};first={}
for corner,eps in [('central',0.),('adverse',.05)]:
    base=e+eps;first[corner]=base[:,:5]
    paths={'reference':base.copy()}
    for form in ['prop','abs']:
        for (v,y),g in discrepancy.groupby(['vintage','year']):
            g=g.set_index('country').loc[names]
            old=g.emissions_mt_vintage.to_numpy()-eps;recent=g.emissions_mt_2026.to_numpy()+eps
            p=base.copy()
            for k in range(5):
                shock=(recent/old-1)*base[:,k+5] if form=='prop' else recent-old
                p[:,k+5]+=shock*(.4**k)
            paths[f'{form}_v{v}_target{y}']=p
    future[corner]={lab:p[:,5:] for lab,p in paths.items()}
    allpaths[corner]=paths
rows=[]
for h,hist in first.items():
 for c,fu in future.items():
  for label,last in fu.items():
   p=np.column_stack((hist,last));deficits=p-a
   eligible=np.maximum(deficits,0).sum(axis=1)
   balances=-deficits.sum(axis=1)+np.minimum(f,eligible)
   cuts=[]
   for k in range(10):
    kmax=np.minimum.reduce([f,schedule[:,:k+1].sum(axis=1),np.maximum(deficits[:,:k+1],0).sum(axis=1)])
    cuts.append(deficits[:,:k+1].sum(axis=1)-kmax-borrow[:,k])
   cuts=np.array(cuts).T;G=np.maximum(0,cuts.max(axis=1))
   for i,country in enumerate(names):
    for k,year in enumerate(years):rows.append((h+'__'+c+'__'+label,h,country,year,p[i,k],cuts[i,k],G[i],balances[i]))
ind=pd.DataFrame(rows,columns='scenario observed_history country year emissions prefix_cut gross_import_bound terminal_balance'.split())
record=pd.read_csv(results/'joint_information/account_cuts.csv.gz')
key=['scenario','country','year'];m=ind.merge(record,on=key,suffixes=('_independent','_recorded'),validate='one_to_one')
errors={c:float(np.max(np.abs(m[c+'_independent']-m[c+'_recorded']))) for c in ['emissions','prefix_cut','gross_import_bound','terminal_balance']}
assert max(errors.values())<1e-9,errors
terminal=ind[ind.year==2030].copy();floors=terminal.groupby('country').terminal_balance.min().clip(lower=0)
L=terminal.groupby('scenario').gross_import_bound.sum()-floors.sum();binding=L.idxmax()
ref=allpaths['central']['reference'];central_def=ref-a
b=-central_def.sum(axis=1)+np.minimum(f,np.maximum(central_def,0).sum(axis=1))
S=float(np.maximum(b,0).sum());D=float(np.maximum(-b,0).sum())
hr=names.index('Croatia');prefix=[]
for k in range(10):prefix.append(central_def[hr,:k+1].sum()-borrow[hr,k])
G=max(0,max(prefix));d=max(0,-b[hr]);gap=G-d
# Rebuild Croatia's exact cuts from printed emission decimals and integer AEAs.
hrrows=current[current.country=='Croatia'].set_index('year')
AF=[Fraction(int(hrrows.loc[y,'allocation_tonnes'])) for y in years]
EF=[Fraction(str(hrrows.loc[y,'emissions_mt']))*1000000 for y in years]
exact=[];running=Fraction(0)
for k in range(10):
 running+=EF[k]-AF[k]
 loan=AF[k+1]*(Fraction(3,40) if k<=4 else Fraction(1,20)) if k<9 else Fraction(0)
 exact.append(running-loan)
exact_G=max(exact);exact_d=exact[-1];exact_gap=exact_G-exact_d
assert abs(float(exact_gap)/1e6-gap)<1e-10
# Whole-unit loans and country caps: verify the exact discontinuity, independent
# of the mixed-integer solver's numerical return.
integer=pd.read_csv(results/'integer_thresholds.csv')
A=np.rint(a*1e6).astype('int64');E=np.rint(ref*1e6).astype('int64');F=np.rint(f*1e6).astype('int64')
bi=(A-E).sum(axis=1)+np.minimum(F,np.maximum(E-A,0).sum(axis=1));si=np.maximum(bi,0)
intchecks=[]
for row in integer.itertuples():
 q=Fraction(row.exact_q)
 at=sum((q*int(v)).__floor__() for v in si)
 below=at-sum(v>0 and (q*int(v)).denominator==1 for v in si)
 assert (at,below)==(row.capacity_at_q,row.capacity_just_below)
 assert below<row.required_units<=at
 intchecks.append({'case':row.case,'exact_q':str(q),'capacity_at_q':at,'capacity_immediately_below':below,'required':row.required_units})
# Recheck annual flow conservation, own-original eligibility and information sets.
annual=pd.read_csv(results/'joint_information/joint_annual.csv.gz');tx=pd.read_csv(results/'joint_information/joint_bilateral.csv.gz');uses=pd.read_csv(results/'joint_information/joint_uses.csv.gz')
numerrs={};checkrows=[]
ind_index=ind.set_index(['scenario','country','year'])
for field,subject,stage in [('gross_in','buyer',None),('gross_out','seller',None),('advance_in','buyer','advance'),('advance_out','seller','advance')]:
 selected=tx if stage is None else tx[tx.stage==stage]
 observed=selected.groupby(['scenario',subject,'year']).Mt.sum()
 expected=annual.set_index(['scenario','country','year'])[field]
 error=float((expected-observed.reindex(expected.index,fill_value=0)).abs().max())
 assert error<1e-7
 numerrs['bilateral_'+field]=error
for sink,field in [('emissions','emissions'),('land','land_deduction')]:
 observed=uses[uses.sink==sink].groupby(['scenario','country','year']).Mt.sum()
 expected=annual.set_index(['scenario','country','year'])[field]
 error=float((expected-observed.reindex(expected.index,fill_value=0)).abs().max())
 assert error<1e-7
 numerrs['sink_'+sink]=error
for sc,g in annual.groupby('scenario',sort=False):
 def M(c):return g.pivot(index='country',columns='year',values=c).loc[names,years].to_numpy()
 bank=M('bank_or_borrow');prev=np.column_stack((np.zeros(n),bank[:,:-1]));im=M('gross_in');ex=M('gross_out');K=M('ets');P=M('advance_in');Q=M('advance_out');phys=M('emissions');land=M('land_deduction')
 acc=bank-prev-a+phys+land-K-im+ex
 actual_original=a+np.minimum(0,prev)
 reviewmax=np.maximum(0,actual_original-phys-land-Q)
 numerical={'balance':abs(acc).max(),'trade_clearing':abs(im.sum(axis=0)-ex.sum(axis=0)).max(),'original_overexport':max(0,(ex-actual_original).max()),'reviewed_overexport':max(0,(ex-Q-reviewmax).max()),'ets_deficit':max(0,(K-np.maximum(phys+land-a,0)).max()),'ets_availability':max(0,(K.cumsum(axis=1)-np.minimum(f[:,None],schedule.cumsum(axis=1))).max()),'borrow_excess':max(0,(-bank-borrow).max()),'option_excess':max(0,(ex.sum(axis=1)-M('protected_floor')[:,0]-M('signed_option')[:,0]).max())}
 cap=.25*a.cumsum(axis=1);cap[:,0]=.75*a[:,0]
 reference_emissions=ind_index.loc[sc].emissions.reindex(pd.MultiIndex.from_product([names,years])).to_numpy().reshape(n,10)
 numerical.update(bank_excess=max(0,(bank[:,:9]-cap[:,:9]).max()),terminal_borrow=max(0,-bank[:,-1].min()),advance_bound=max(0,(Q-a*np.r_[np.full(5,.1),np.full(5,.15)]).max()),negative_flow=max(0,-min(im.min(),ex.min(),K.min(),P.min(),Q.min())),negative_reviewed_flow=max(0,(P-im).max(),(Q-ex).max()),source_emission_error=float(abs(phys-reference_emissions).max()),source_allocation_error=float(abs(M('allocation')-a).max()),protected_floor_error=float(abs(M('protected_floor')[:,0]-floors.reindex(names).to_numpy()).max()))
 for k,v in numerical.items():numerrs[k]=max(numerrs.get(k,0),float(v))
 checkrows.append({'scenario':sc,**numerical})
assert max(numerrs.values())<1e-7,numerrs
assert (tx.seller==tx.issuer).all() and (tx.year==tx.vintage).all() and (tx.seller!=tx.buyer).all()
for sc,g in uses.groupby('scenario'):
 g=g[g.instrument!='own_ETS']
 totals=g.groupby(['issuer','vintage']).Mt.sum().reindex(pd.MultiIndex.from_product([names,years]),fill_value=0).to_numpy().reshape(n,10)
 assert np.max(totals-a)<1e-7
 assert (g.vintage<=g.year+(g.instrument=='own_borrow').astype(int)).all()
info=[]
for typ,ss in [('advance',tx[tx.stage=='advance']),('first_central',tx[(tx.year<=2025)&tx.scenario.str.startswith('central__')]),('first_adverse',tx[(tx.year<=2025)&tx.scenario.str.startswith('adverse__')])]:
 pv=ss.pivot_table(index=['year','stage','seller','buyer','vintage'],columns='scenario',values='Mt',aggfunc='sum',fill_value=0)
 deviation=float((pv.max(axis=1)-pv.min(axis=1)).max())
 assert deviation<1e-7;info.append({'information_group':typ,'maximum_difference_Mt':deviation})
for h in ('central','adverse'):
 g=annual[(annual.year<=2025)&annual.scenario.str.startswith(h+'__')]
 for field in ['bank_or_borrow','ets','gross_in','gross_out']:
  pv=g.pivot(index=['country','year'],columns='scenario',values=field)
  deviation=float((pv.max(axis=1)-pv.min(axis=1)).max());assert deviation<1e-7
  info.append({'information_group':h+'_'+field,'maximum_difference_Mt':deviation})
options=annual.groupby('country').signed_option.first().sum();assert options>=L.max()-1e-7 if args.allow_extra_authority else abs(options-L.max())<1e-7
summary={'source_rows':len(current),'joint_paths':len(L),'account_cut_cells_rebuilt':len(ind),'max_output_differences_Mt':errors,'source_central_S_Mt':S,'source_central_D_Mt':D,'Croatia_G_Mt':G,'Croatia_d_Mt':d,'Croatia_gap_Mt':gap,'Croatia_exact_gap_fraction_AEAs':str(exact_gap),'Croatia_integer_gap_AEAs':int(exact_G.__ceil__()-exact_d),'q_gross':(D+gap)/S,'q_net':D/S,'joint_floor_Mt':float(floors.sum()),'joint_option_lower_Mt':float(L.max()),'joint_option_achieved_Mt':float(options),'binding_path':binding,'largest_account_errors_Mt':numerrs,'annual_rows':len(annual),'bilateral_rows':len(tx),'use_rows':len(uses),'independence':'The checks reconstruct the accounts from source data, annual ledgers and bilateral transactions.'}
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
pd.DataFrame(intchecks).to_csv(out/'whole_unit_cuts.csv',index=False)
pd.DataFrame(checkrows).to_csv(out/'annual_ledger_checks.csv',index=False)
pd.DataFrame(info).to_csv(out/'information_checks.csv',index=False)
print(json.dumps(summary,indent=2))
