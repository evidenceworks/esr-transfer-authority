"""Joint display precision and Italian WEM continuation sensitivities.
Run from the repository root: python extensions/precision_and_italy.py --out results/precision_and_italy
The annual route-B matrix is unchanged; rational resource checks use a separate reconstruction.
"""
from pathlib import Path
import argparse, csv, itertools, json, math, sys, time, copy
from fractions import Fraction as Q
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from xml.etree import ElementTree as ET

HERE=Path(__file__).resolve().parent
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--root',type=Path,default=HERE.parent)
ap.add_argument('--out',type=Path,required=True)
args=ap.parse_args(); root=args.root.resolve(); out=args.out.resolve(); out.mkdir(parents=True,exist_ok=True)
sys.path[:0]=[str(root/'extensions'),str(root/'capacity/code'),str(root/'code')]
from independent_frontier import load_inputs,refresh,assemble
from trace_policy import trace
start=time.perf_counter()

def require(condition,reason):
    if not condition: raise RuntimeError(reason)

def read(name):
    with (root/'capacity/data'/name).open(newline='') as f: return list(csv.DictReader(f))
rows=read('esr_country_year_exact_aea.csv'); errors=read('projection_discrepancies.csv')
names=sorted({r['country'] for r in rows}); years=range(2021,2031); pairs=sorted({(int(r['vintage']),int(r['year'])) for r in errors})
A={(r['country'],int(r['year'])):Q(r['allocation_tonnes'])/10**6 for r in rows}
E={(r['country'],int(r['year'])):Q(r['emissions_mt']) for r in rows}
D={(r['country'],int(r['year'])):Q(r['published_gap_mt']) for r in rows}
O={(r['country'],int(r['vintage']),int(r['year'])):Q(r['emissions_mt_vintage']) for r in errors}
q=Q(1,20); H={k:min(v+q,A[k]-D[k]+q) for k,v in E.items()}; L={k:max(v-q,A[k]-D[k]-q) for k,v in E.items()}
C={k:max(L[k],min(v,H[k])) for k,v in E.items()}; adverse={k:v+q for k,v in E.items()}
counts=dict(nonempty=sum(L[k]<=H[k] for k in E),upper_tightened=sum(H[k]<E[k]+q for k in E),center_outside=sum(not L[k]<=E[k]<=H[k] for k in E),croatia_2025_upper=float(H['Croatia',2025]),center_max_adjustment=float(max(abs(C[k]-E[k]) for k in E)),center_total_adjustment=float(sum(abs(C[k]-E[k]) for k in E)))
require((counts['nonempty'],counts['upper_tightened'],counts['center_outside'])==(270,116,45),'Source intervals')
pd.DataFrame([dict(country=n,year=y,allocation=float(A[n,y]),display_emissions=float(E[n,y]),display_gap=float(D[n,y]),lower=float(L[n,y]),upper=float(H[n,y]),compatible_center=float(C[n,y])) for n in names for y in years]).to_csv(out/'display_intervals.csv',index=False)
with (HERE/'italy_ispra.csv').open() as f: italy_rows=list(csv.DictReader(f))
IT={int(r['year']):Q(r['WEM_Mt']) for r in italy_rows}; IW={int(r['year']):Q(r['WAM_Mt']) for r in italy_rows}
require(all(IW[y]==E['Italy',y] for y in IT),'Italy WAM agreement')
counts.update(italy_wem=float(sum(IT.values())),italy_wam=float(sum(IW.values())),italy_difference=float(sum(IT.values())-sum(IW.values())))
N={n:Q(0) for n in names}
for tr in ET.parse(root/'capacity/data/ets_2025_1405_actual.xhtml').getroot().findall('.//{*}tr'):
    c=[' '.join(''.join(x.itertext()).split()) for x in tr.findall('{*}td')]
    if len(c)==2 and c[0] in N:N[c[0]]=Q(''.join(i for i in c[1] if i.isdigit()))/10**6

def paths_exact(center,upper):
    P=[]; groups=[]; labels=[]
    for h,hist in [('central',center),('adverse',upper)]:
        for c,cont,eps in [('central',center,Q(0)),('adverse',upper,q)]:
            for form,pair in [('reference',None)]+list(itertools.product(['prop','abs'],pairs)):
                rows=[]
                for n in names:
                    r=[]
                    for y in years:
                        val=hist[n,y] if y<2026 else cont[n,y]
                        if y>=2026 and pair:
                            old=O[n,*pair]-eps; obs=cont[n,pair[1]]
                            delta=(obs/old-1)*val if form=='prop' else obs-old
                            val+=delta*Q(2,5)**(y-2026)
                        r.append(val)
                    rows.append(r)
                P.append(rows);groups.append(h);labels.append(h+'__'+c+'__'+(form if not pair else f'{form}_v{pair[0]}_target{pair[1]}'))
    return P,groups,labels

def exact_bounds(P):
    B=[]; G=[]
    for path in P:
        bs=[];gs=[]
        for n,vals in zip(names,path):
            total=elig=g=Q(0)
            for y,e in zip(years,vals):
                diff=e-A[n,y];total+=diff;elig+=max(0,diff)
                loan=A.get((n,y+1),0)*(Q(3,40) if y<=2025 else Q(1,20))
                g=max(g,total-min(N[n],elig)-loan)
            bs.append(-total+min(N[n],elig));gs.append(g)
        B.append(bs);G.append(gs)
    F=[max(0,min(col)) for col in zip(*B)]
    return B,G,F

base=load_inputs(root); p0,g0,l0=paths_exact(E,adverse)
require(names==base['names'] and np.max(np.abs(np.asarray(p0,float)-base['p']))<1e-10,'Baseline scenario reconstruction')
b0,gg0,f0=exact_bounds(p0)
require(abs(float(sum(f0))-base['floor'].sum())<1e-9,'Baseline floor')
p1,g1,l1=paths_exact(E,H);pc,gc,lc=paths_exact(C,H)
p53=copy.deepcopy(p0); new=copy.deepcopy(p0[0]); new[names.index('Italy')][5:]=[IT[y] for y in range(2026,2031)];p53.append(new)
p54=copy.deepcopy(p53);new2=copy.deepcopy(new)
for i in range(len(names)):new2[i][:5]=p0[26][i][:5]
p54.append(new2)
configs=[('joint_recalculated',p1,g1,l1,None,['Croatia','France','Greece','Netherlands'],39.6383402044),('joint_fixed',p1,g1,l1,f0,['France','Greece','Netherlands','Romania'],41.7550388764),('compatible_center',pc,gc,lc,None,['Croatia','France','Greece','Netherlands'],39.6383402044),('italy_53',p53,g0+['central'],l0+['central__italy_WEM'],None,None,97.72629145),('italy_54',p54,g0+['central','adverse'],l0+['central__italy_WEM','adverse__italy_WEM'],None,None,100.55621145)]
records=[];screens=[];allocs=[]

def screen(B,G,F):
    scale=10**9
    T=np.array([[math.ceil(x*scale) for x in b] for b in B],np.int64)
    K=np.array([[math.ceil(min(x,f-g)*scale) for x,f,g in zip(b,F,gs)] for b,gs in zip(B,G)],np.int64)
    base=K.sum(1);gain=T-K
    scores=[]
    for ix in itertools.combinations(range(27),3): scores.append((int((base+gain[:,ix].sum(1)).min()),ix))
    return max(scores)[0]/scale,sum(x[0]>=0 for x in scores),scores

for tag,P,groups,labels,fixed,holders,expected in configs:
    case_time=time.perf_counter(); B,G,F=exact_bounds(P);F=F if fixed is None else fixed
    bound=max(sum(gs)-sum(F) for gs in G)
    d=copy.deepcopy(base);d.update(p=np.asarray(P,float),groups=groups,labels=labels);refresh(d)
    if fixed is not None:d['floor']=np.asarray(F,float)
    require(np.max(np.abs(np.asarray(B,float)-d['b']))<1e-8,'Terminal resource identity')
    require(np.max(np.abs(np.asarray(G,float)-d['gross']))<1e-8,'Optimistic vs scheduled prefix maxima')
    if holders:
        best,number,scores=screen(B,G,F);require(number==0,'Three-holder exclusion')
        for slack,ix in scores:screens.append(dict(case=tag,countries=';'.join(names[i] for i in ix),upper_slack_Mt=slack/1e9))
    else:best=None
    m=assemble(d);lo=m['lo'].copy();hi=m['hi'].copy();idx=m['idx'];u=idx['U'];c=np.zeros(m['nv']);c[u]=1
    if holders:
        for i,n in enumerate(names):
            if n not in holders:hi[u[i]]=0
    r=linprog(c,A_ub=m['Q'],b_ub=m['qr'],A_eq=m['E'],b_eq=m['er'],bounds=list(zip(lo,hi)),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9,'time_limit':180})
    require(r.success,tag+' '+r.message);x=r.x;finite=np.isfinite(hi)
    dual=r.eqlin.marginals@m['er']+r.ineqlin.marginals@m['qr']+r.lower.marginals@lo+r.upper.marginals[finite]@hi[finite]
    station=c-m['E'].T@r.eqlin.marginals-m['Q'].T@r.ineqlin.marginals-r.lower.marginals-r.upper.marginals
    primal=max(np.abs(m['E']@x-m['er']).max(),np.maximum(m['Q']@x-m['qr'],0).max(),np.maximum(lo-x,0).max(),np.maximum(x-hi,0).max())
    require(max(abs(r.fun-expected),abs(dual-r.fun),primal,np.abs(station).max())<1e-7,'Primal and dual certificate')
    require(r.ineqlin.marginals.max()<1e-8 and r.lower.marginals.min()>-1e-8 and r.upper.marginals.max()<1e-8,'Dual sign')
    shape=d['p'].shape; S,nn,T=shape;ix=pd.MultiIndex.from_product([labels,names,years],names=['scenario','country','year']);df=pd.DataFrame(index=ix)
    prebuy=np.column_stack([x[m['pre'][k,0][0]] for k in range(T)]);presell=np.column_stack([x[m['pre'][k,0][1]] for k in range(T)])
    for key,val in [('allocation',d['a']),('emissions',d['p']),('land_deduction',0),('ets',x[idx['ets']]),('bank_or_borrow',x[idx['bank']]),('gross_in',x[idx['buy']]),('gross_out',x[idx['sell']]),('advance_in',prebuy),('advance_out',presell),('signed_option',x[u][None,:,None]),('protected_floor',np.asarray(F,float)[None,:,None])]:df[key]=np.broadcast_to(val,shape).ravel()
    df['net_import']=df.gross_in-df.gross_out
    folder=out/tag;folder.mkdir(exist_ok=True)
    trace_error=trace(df.reset_index(),[],folder,'policy','verified_or_advance')
    bil=pd.read_csv(folder/'policy_bilateral.csv.gz'); uses=pd.read_csv(folder/'policy_uses.csv.gz');ann=df
    aidx=ann.index
    b_in=bil.groupby(['scenario','buyer','year']).Mt.sum().reindex(aidx,fill_value=0); b_out=bil.groupby(['scenario','seller','year']).Mt.sum().reindex(aidx,fill_value=0)
    use=uses.groupby(['scenario','country','year']).Mt.sum().reindex(aidx,fill_value=0)
    errs=[float(abs(ann.gross_in-b_in).max()),float(abs(ann.gross_out-b_out).max()),float(abs(ann.emissions-use).max()),float(trace_error)]
    lot=uses[uses.instrument!='own_ETS'].groupby(['scenario','issuer','vintage']).Mt.sum()
    limits=np.array([float(A[n,int(y)]) for _,n,y in lot.index]);errs.append(float(np.maximum(lot.to_numpy()-limits,0).max()))
    require(bil.seller.ne(bil.buyer).all() and bil.seller.eq(bil.issuer).all() and bil.vintage.eq(bil.year).all(),'Bilateral eligibility')
    require((uses.loc[uses.instrument=='AEA','vintage']<=uses.loc[uses.instrument=='AEA','year']).all(),'Vintage eligibility')
    def common(sub,ls):
        pivot=sub.pivot_table(index=['year','stage','seller','buyer','issuer','vintage'],columns='scenario',values='Mt',aggfunc='sum',fill_value=0).reindex(columns=ls,fill_value=0)
        return float((pivot.max(axis=1)-pivot.min(axis=1)).max()) if len(pivot) else 0.
    errs.append(common(bil[bil.stage=='advance'],labels))
    for g in set(groups):
        ls=[l for l,h in zip(labels,groups) if h==g];errs.append(common(bil[(bil.year<=2025)&bil.scenario.isin(ls)],ls))
        aa=x[idx['bank']][np.array(groups)==g,:,:5];errs.append(float(np.max(aa.max(0)-aa.min(0))))
    require(max(errs)<1e-6,'Independent trace and information checks '+str(errs))
    np.savez_compressed(folder/'certificate.npz',x=x,equality=r.eqlin.marginals,inequality=r.ineqlin.marginals,lower=r.lower.marginals,upper=r.upper.marginals)
    for n,v in zip(names,x[u]):allocs.append(dict(case=tag,country=n,authority_Mt=v))
    rec=dict(case=tag,paths=len(P),floor_Mt=float(sum(F)),aggregate_bound_Mt=float(bound),annual_minimum_Mt=float(r.fun),dual_Mt=float(dual),max_primal_residual_Mt=float(primal),max_dual_stationarity=float(np.abs(station).max()),max_ledger_error_Mt=max(errs),best_three_upper_slack_Mt=best,minimum_holders=4 if holders else None,illustrative_holders=int(np.count_nonzero(x[u]>1e-7)),minimum_terminal_margin_Mt=float(min(map(sum,B))),new_path_terminal_margin_Mt=float(sum(B[-1])) if tag.startswith('italy') else None,annual_rows=len(ann),bilateral_rows=len(bil),use_rows=len(uses),seconds=time.perf_counter()-case_time)
    if tag.startswith('italy'):
        for lab,hs in [('original_five',['Finland','France','Greece','Netherlands','Romania']),('original_six',['Croatia','Finland','France','Greece','Netherlands','Romania'])]:
            rec[lab+'_worst_slack_Mt']=float(min(sum(b[i] if n in hs else min(b[i],F[i]-gg[i]) for i,n in enumerate(names)) for b,gg in zip(B,G)))
    records.append(rec);print(json.dumps(rec),flush=True)
    (out/'results.json').write_text(json.dumps({'sources':counts,'cases':records,'elapsed_seconds':time.perf_counter()-start},indent=2)+'\n')
    pd.DataFrame(records).to_csv(out/'results.csv',index=False);pd.DataFrame(allocs).to_csv(out/'authority_allocations.csv',index=False);pd.DataFrame(screens).to_csv(out/'three_holder_screen.csv',index=False)
