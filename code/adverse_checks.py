"""Chronological projection, national recombination and residual-land experiments."""
from pathlib import Path
import argparse,json
import numpy as np,pandas as pd
from numerical_inputs import prepare,scenario_paths,annual_ets
from annual_restricted import annual,trace
DATA=Path(__file__).resolve().parents[1]/'data'


def chronological(out):
    reports=pd.read_csv(DATA/'esr_all_vintages.csv').set_index(['vintage','year','country']).sort_index()
    def get(v,y,status):
        t=reports.loc[(v,y)].sort_index();assert len(t)==27 and (t.status==status).all();return t.emissions_mt
    rows=[];by_country=[]
    for v in [2024,2025]:
        forecast=get(v,v,'projection');actual=get(v+1,v,'approximate')
        for form in ['absolute','proportional']:
            sim={'unchanged':forecast};guard={'unchanged':forecast+.05}
            for origin in range(2023,v):
                pre=get(origin,origin,'projection');post=get(origin+1,origin,'approximate')
                if form=='absolute':
                    sim[str(origin)]=forecast+post-pre;guard[str(origin)]=forecast+.05+(post+.05)-(pre-.05)
                else:
                    sim[str(origin)]=forecast*post/pre;guard[str(origin)]=(forecast+.05)*(post+.05)/(pre-.05)
            f=pd.DataFrame(sim);hi=pd.DataFrame(guard)
            rows.append(dict(forecast_vintage=v,observation_vintage=v+1,target=v,form=form,historical_joint_patterns=len(f.columns)-1,baseline_Mt=forecast.sum(),observed_Mt=actual.sum(),upper_joint_Mt=f.sum().max(),lower_joint_Mt=f.sum().min(),observed_minus_upper_Mt=actual.sum()-f.sum().max(),rounding_guarded_excess_Mt=(actual-.05).sum()-hi.sum().max(),countries_above_own_envelope=int((actual>f.max(axis=1)+1e-9).sum()),countries_below_own_envelope=int((actual<f.min(axis=1)-1e-9).sum())))
            for pattern in f:
                for country in f.index:by_country.append([v,v+1,form,pattern,country,forecast[country],f.loc[country,pattern],hi.loc[country,pattern],actual[country]])
    pd.DataFrame(rows).to_csv(out/'time_ordered_forecast.csv',index=False)
    pd.DataFrame(by_country,columns=['origin','test_report','form','training_pattern','country','current_forecast','replay','outer_high','later_approximation']).to_csv(out/'time_ordered_predictions.csv',index=False)
    return rows


def recombination(out):
    rows=[]
    for corner in ['central','adverse']:
        names,a,e,f,r,d,labels=prepare(corner)
        for form in ['proportional','absolute']:
            p=scenario_paths(a,e,r,d,.4,form);raw=p-a;b=-raw.sum(axis=-1)+np.minimum(f,np.maximum(raw,0).sum(axis=-1))
            j=labels.index('v2025_target2025');k=labels.index('v2024_target2025');country=names.index('Germany')
            mixed=b[j].copy();mixed[country]=b[k,country]
            rows.append(dict(corner=corner,form=form,base_path=labels[j],replacement_path=labels[k],country='Germany',coherent_margin_Mt=float(b[j].sum()),recombined_margin_Mt=float(mixed.sum())))
    pd.DataFrame(rows).to_csv(out/'germany_recombination.csv',index=False);return rows


def land_cases(out):
    rows=[];source=pd.read_csv(DATA/'land_source_check.csv').set_index('country').printed_mt
    contacts=pd.read_csv(DATA/'Swedish_contacts.csv');partners=contacts.loc[contacts.initial_negotiations=='yes','approached_country'].tolist()
    assert set(partners)=={'Denmark','Greece'}
    for corner in ['central','adverse']:
        names,a,e,f,r,d,labels=prepare(corner);schedule=annual_ets(names,f)
        props=scenario_paths(a,e,r,d,.4,'proportional');absol=scenario_paths(a,e,r,d,.4,'absolute');p=np.concatenate([props,absol[1:]])
        labels=['baseline']+['prop_'+v for v in labels[1:]]+['abs_'+v for v in labels[1:]]
        vol=.01*np.maximum(source.loc[names].to_numpy(),0);units=np.rint(vol*1e6).astype(int);land=np.zeros_like(a)
        land[:,:5]=(units[:,None]//5+(np.arange(5)[None,:]>=5-(units%5)[:,None]))/1e6
        raw=p+land-a;b=-raw.sum(axis=-1)+np.minimum(f,np.maximum(raw,0).sum(axis=-1));S=np.maximum(b,0).sum(axis=-1);D=np.maximum(-b,0).sum(axis=-1)
        for criterion in ['q','H']:
            df,res=annual(names,labels,a,p,land,schedule,f,b,5,partners,criterion,q_limit=1.,cap_kind='gross',proof_path=out/f'{corner}_{criterion}_farkas.npz',transfer_route='verified_or_advance')
            if df is not None:trace(df,partners,out,f'{corner}_land_{criterion}',route='verified_or_advance')
            rows.append(dict(corner=corner,criterion=criterion,land=land.sum(),min_terminal_margin=min(S-D),**res));print(corner,criterion,res,flush=True)
    pd.DataFrame(rows).to_csv(out/'land_retest.csv',index=False);return rows


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True);ap.add_argument('--arithmetic-only',action='store_true');args=ap.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    c=chronological(args.output);g=recombination(args.output);l=[] if args.arithmetic_only else land_cases(args.output)
    row=next(r for r in c if r['forecast_vintage']==2025 and r['form']=='absolute');mix=next(r for r in g if r['corner']=='central' and r['form']=='proportional')
    assert abs(row['observed_minus_upper_Mt']-57.9)<1e-8 and abs(mix['recombined_margin_Mt']+1.6198732194)<1e-8
    if l:
        land=next(r for r in l if r['corner']=='adverse' and r['criterion']=='H')
        assert abs(land['min_terminal_margin']-.195569)<1e-8 and abs(land['HR_extra_authority']-.67505475)<1e-8
        assert next(r for r in l if r['corner']=='adverse' and r['criterion']=='q')['status'].startswith('infeasible')
    summary={'chronological_revision_2025_Mt':row['observed_Mt']-row['baseline_Mt'],'chronological_excess_over_prior_absolute_envelope_Mt':row['observed_minus_upper_Mt'],'coherent_margin_Mt':mix['coherent_margin_Mt'],'Germany_recombined_margin_Mt':mix['recombined_margin_Mt'],'land_cases_solved':len(l)}
    (args.output/'adverse_summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
