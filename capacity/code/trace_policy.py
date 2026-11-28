"""Independent staged bilateral and vintage reconstruction from country-level gross flows."""
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

def match(supply,demand):
    s=np.flatnonzero(supply>1e-8);d=np.flatnonzero(demand>1e-8)
    if not len(s):assert demand.max()<2e-7;return []
    edges=[(i,j) for i in s for j in d if i!=j]
    A=np.zeros((len(s)+len(d),len(edges)))
    for z,(i,j) in enumerate(edges):A[list(s).index(i),z]=1;A[len(s)+list(d).index(j),z]=1
    r=linprog(np.arange(len(edges))%13,A_eq=A,b_eq=np.r_[supply[s],demand[d]],bounds=(0,None),method='highs')
    assert r.success, r.message
    return [(i,j,v) for (i,j),v in zip(edges,r.x) if v>1e-9]

def trace(df,partners,out,tag,route):
    trades=[];uses=[];actions=[];err=0
    for sc,grp in df.groupby('scenario',sort=False):
        countries=sorted(grp.country.unique());n=len(countries);stock=[[] for _ in countries];loan=np.zeros(n)
        for year,g in grp.groupby('year'):
            g=g.set_index('country').loc[countries]
            A,E,L,K,B,I,O,P,Q=[g[c].to_numpy() for c in ['allocation','emissions','land_deduction','ets','bank_or_borrow','gross_in','gross_out','advance_in','advance_out']]
            original=A-loan
            reviewed=np.maximum(0.,original-E-L)
            assert max(O-original)<2e-7 and max(Q-(.1 if year<2026 else .15)*A)<2e-7
            assert max(O-Q-np.maximum(0,reviewed-Q))<2e-7
            for i in range(n):
                stock[i].append([countries[i],year,max(0,original[i]-O[i])])
                actions.append((sc,year,countries[i],loan[i],Q[i],O[i]-Q[i],reviewed[i],B[i]))
            for stage,outs,ins in [('advance',Q,P),('reviewed',O-Q,I-P)]:
                for i,j,v in match(outs,ins):
                    stock[j].append([countries[i],year,v]);trades.append((sc,year,stage,countries[i],countries[j],countries[i],year,v))
            loan=np.maximum(0,-B)
            for i in range(n):
                stock[i].sort(key=lambda r:(r[1],r[0]))
                for sink,amount in [('emissions',E[i]-K[i]-loan[i]),('land',L[i])]:
                    assert amount>=-2e-7
                    for lot in stock[i]:
                        used=min(lot[2],amount)
                        if used<=1e-10:continue
                        uses.append((sc,year,countries[i],sink,'AEA',lot[0],lot[1],used));lot[2]-=used;amount-=used
                    err=max(err,abs(amount))
                for inst,vin,v in [('own_ETS',year,K[i]),('own_borrow',year+1,loan[i])]:
                    if v>1e-9:uses.append((sc,year,countries[i],'emissions',inst,countries[i],vin,v))
                err=max(err,abs(sum(l[2] for l in stock[i])-max(0,B[i])))
        assert loan.max()<1e-8
    assert err<1e-6,(tag,err)
    t=pd.DataFrame(trades,columns='scenario year stage seller buyer issuer vintage Mt'.split())
    u=pd.DataFrame(uses,columns='scenario year country sink instrument issuer vintage Mt'.split())
    a=pd.DataFrame(actions,columns='scenario year country previous_loan advance_sales reviewed_sales reviewed_own_ceiling closing_balance'.split())
    for typ,d in [('annual',df),('bilateral',t),('uses',u),('routes',a)]:d.to_csv(out/f'{tag}_{typ}.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    return err
