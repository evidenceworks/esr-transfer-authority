"""Annual national settlement and observable-counterparty procurement experiments."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from numerics import ordered_dot
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


class Rows:
    def __init__(self):
        self.row, self.col, self.value, self.rhs = [], [], [], []

    def add(self, pairs, rhs):
        for col, value in pairs:
            self.row.append(len(self.rhs))
            self.col.append(col)
            self.value.append(value)
        self.rhs.append(rhs)

    def matrix(self, n):
        return coo_matrix((self.value, (self.row, self.col)), shape=(len(self.rhs), n)).tocsr()


def annual(names, labels, a, physical, land, schedule, ceiling, budgets, common_until,
           partners, criterion, q_limit=None, cap_kind='gross', croatia_resale=0., proof_path=None, transfer_route=None):
    """Minimize q or R. Net positions are positive for an importer. No bought land credits."""
    s,n,t = physical.shape
    block = s*n*t
    bank, buy, sell, ets = np.arange(4*block).reshape(4,s,n,t)
    delta = np.arange(4*block,4*block+s*n).reshape(s,n)
    iq, ir = 4*block+s*n,4*block+s*n+1
    hr_id, se_id = ir+1, ir+2
    nv = ir+3
    equal, less = Rows(), Rows()
    bounds = [(0,None)]*nv
    debit = physical + land[None,:,:]
    year_caps = np.maximum(debit-a,0)
    max_bank = .25*a.cumsum(axis=1)
    max_bank[:,0] = .75*a[:,0]
    borrow = np.zeros_like(a)
    borrow[:,:5] = .075*a[:,1:6]
    borrow[:,5:9] = .05*a[:,6:10]
    se = names.index('Sweden')
    for j in range(s):
        for k in range(t):
            equal.add([(buy[j,i,k],1) for i in range(n)]+[(sell[j,i,k],-1) for i in range(n)],0)
            if partners:
                less.add([(buy[j,se,k],1)]+[(sell[j,names.index(name),k],-1) for name in partners],0)
        for i in range(n):
            supply = max(budgets[j,i],0.)
            sale_constraint=[(v,1) for v in sell[j,i]]
            if cap_kind=='net':
                sale_constraint += [(v,-1) for v in buy[j,i]]
            if criterion=='H' and names[i] in ('Croatia','Sweden'):
                sale_constraint.append((hr_id if names[i]=='Croatia' else se_id,-1))
            less.add(sale_constraint+[(iq,-supply)],croatia_resale if names[i]=="Croatia" else 0)
            for k in range(t):
                bounds[bank[j,i,k]] = (-borrow[i,k],max_bank[i,k] if k<9 else None)
                if transfer_route:
                    prior_loan_cap = borrow[i,k-1] if k else 0.
                    reviewed = max(a[i,k]-prior_loan_cap-debit[j,i,k], 0.)
                    upfront = (.10 if k < 5 else .15)*a[i,k]
                    cap = reviewed if transfer_route == 'original_surplus' else max(upfront,reviewed)
                    if transfer_route=='unencumbered_outer':
                        cap=max(upfront,a[i,k]-debit[j,i,k])
                    if transfer_route=='verified_or_advance':
                        nominal = a[i,k]-debit[j,i,k]
                        cap = max(upfront,nominal)
                        if nominal>upfront and k:
                            less.add([(sell[j,i,k],1),(bank[j,i,k-1],-1)],nominal)
                    bounds[sell[j,i,k]] = (0,cap)
                bounds[ets[j,i,k]] = (0, min(physical[j,i,k],year_caps[j,i,k]))
                balance = [(bank[j,i,k],1),(buy[j,i,k],-1),(sell[j,i,k],1),(ets[j,i,k],-1)]
                if k: balance.append((bank[j,i,k-1],-1))
                equal.add(balance,a[i,k]-debit[j,i,k])
                less.add([(v,1) for v in ets[j,i,:k+1]], min(ceiling[i],schedule[i,:k+1].sum()))
                if j and k<common_until:
                    for v in (buy,sell):
                        equal.add([(v[j,i,k],1),(v[0,i,k],-1)],0)
                if j and k<5:
                    equal.add([(ets[j,i,k],1),(ets[0,i,k],-1)],0)
            if criterion=='R':
                # Positive part suffices for zero-sum positions.
                moves=[(v,1) for v in buy[j,i]]+[(v,-1) for v in sell[j,i]]
                moves += [(v,-1) for v in buy[0,i]]+[(v,1) for v in sell[0,i]]
                less.add(moves+[(delta[j,i],-1)],0)
        if criterion=='R':less.add([(v,1) for v in delta[j]]+[(ir,-1)],0)
    if q_limit is not None:bounds[iq]=(0,q_limit)
    obj=np.zeros(nv)
    target=iq if criterion=='q' else ir
    if criterion=='H':
        obj[[hr_id,se_id]]=1
    else:obj[target]=1
    mat_e,mat_l=equal.matrix(nv),less.matrix(nv)
    def solve(c):
        return linprog(c,A_ub=mat_l,b_ub=less.rhs,A_eq=mat_e,b_eq=equal.rhs,bounds=bounds,
                       method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
    res=solve(obj)
    if not res.success:
        if res.status!=2:raise RuntimeError(res.message)
        # Direct alternative theorem. For Gx<=h (including equalities twice
        # and every finite bound), w>=0, G' w=0, h'w=-1 rules out a solution.
        from scipy.sparse import vstack, eye
        hi_i=[i for i,(_,v) in enumerate(bounds) if v is not None]
        lo_i=[i for i,(v,_) in enumerate(bounds) if v is not None]
        ident=eye(nv,format='csr')
        G=vstack([mat_l,mat_e,-mat_e,ident[hi_i],-ident[lo_i]],format='csr')
        h=np.r_[less.rhs,equal.rhs,-np.array(equal.rhs),[bounds[i][1] for i in hi_i],[-bounds[i][0] for i in lo_i]]
        factor=linprog(np.ones(len(h)),A_eq=vstack([G.T,h.reshape(1,-1)]),b_eq=np.r_[np.zeros(nv),-1.],bounds=(0,None),method='highs')
        assert factor.success, factor.message
        weights=factor.x
        residual=abs(G.T@weights).max()
        assert residual<1e-7 and abs(ordered_dot(h,weights)+1)<1e-7 and weights.min()>=-1e-8
        keep=np.flatnonzero(weights>0)
        np.savez_compressed(proof_path,row=keep,multiplier=weights[keep],row_count=len(h),h_dot_w=ordered_dot(h,weights),max_stationarity=residual)
        return None,dict(status='infeasible in stated LP; checked Farkas certificate',farkas_rhs=ordered_dot(h,weights),farkas_residual=residual)
    opt=res.fun
    lo=np.array([v if v is not None else 0 for v,_ in bounds])
    hi=np.array([v if v is not None else 0 for _,v in bounds])
    dual= ordered_dot(equal.rhs,res.eqlin.marginals)+ordered_dot(less.rhs,res.ineqlin.marginals)+ordered_dot(lo,res.lower.marginals)+ordered_dot(hi,res.upper.marginals)
    assert abs(opt-dual)<1e-6
    if criterion=='H':
        # A secondary solve with the two separate capacities fixed to a primary optimum.
        for v in [hr_id,se_id]:bounds[v]=(res.x[v],res.x[v])
    else:bounds[target]=(0,opt+2e-9)
    obj[:]=0
    obj[sell.ravel()]=1
    res=solve(obj)
    assert res.success,res.message
    x=res.x
    flow=x[buy]-x[sell]
    assert np.minimum(x[buy],x[sell]).max()<1e-7
    assert np.abs(flow.sum(axis=1)).max()<1e-7
    assert np.abs(flow[:,:,:common_until]-flow[0:1,:,:common_until]).max()<1e-7
    assert np.abs(np.diff(x[bank],axis=2,prepend=0)-flow-a+debit-x[ets]).max()<1e-7
    assert (x[ets].cumsum(axis=2)-schedule.cumsum(axis=1)).max()<1e-7
    actual_cap=np.maximum(-flow,0).sum(axis=2) if cap_kind=='gross' else -flow.sum(axis=2)
    allowance = croatia_resale*(np.array(names)=='Croatia')
    if criterion=='H':
        allowance=allowance+(np.array(names)=='Croatia')*x[hr_id]+(np.array(names)=='Sweden')*x[se_id]
    assert (actual_cap-x[iq]*np.maximum(budgets,0)-allowance).max()<2e-7
    rev=.5*np.abs(flow.sum(axis=2)-flow[0].sum(axis=1)).sum(axis=1)
    if criterion=='R':assert rev.max()<=opt+1e-7
    idx=pd.MultiIndex.from_product([labels,names,range(2021,2031)],names=['scenario','country','year'])
    df=pd.DataFrame(index=idx)
    for name,data in [('allocation',a),('emissions',physical),('land_deduction',land),('ets',x[ets]),('bank_or_borrow',x[bank]),('net_import',flow)]:
        df[name]=np.broadcast_to(data,(s,n,t)).ravel()
    return df.reset_index(),dict(status='optimal',optimum=opt,dual_bound=dual,HR_extra_authority=x[hr_id],SE_extra_authority=x[se_id],
             achieved_R=rev.max(),max_primal_residual=max(np.max(np.abs(mat_e@x-equal.rhs)),np.max(mat_l@x-less.rhs)),
             maximum_scenario_gross_sales=np.maximum(-flow,0).sum(axis=(1,2)).max())


def trace(df,partners,out,case,route=None):
    """Rebuild original-issuer stocks, allocate separate sinks and verify named counterparties."""
    trades=[]; uses=[]; max_error=0.
    for sc,sub in df.groupby('scenario',sort=False):
        names=sorted(sub.country.unique())
        stock={i:[] for i in names}
        debt=dict.fromkeys(names,0.)
        def take(i,amount):
            taken=[]
            stock[i].sort(key=lambda x:(x[1],x[0]))
            while amount>2e-8:
                origin,vintage,qty=stock[i].pop(0)
                used=min(amount,qty)
                taken.append((origin,vintage,used))
                if qty-used>1e-11:stock[i].insert(0,(origin,vintage,qty-used))
                amount-=used
            return taken
        for year,grp in sub.groupby('year'):
            rows=grp.set_index('country')
            sellers={}; buyers={}
            for i,r in rows.iterrows():
                current=r.allocation-debt[i]
                assert current>=0
                if route:
                    prior_cap = 0. if year==2021 else (.075 if year<=2026 else .05)*r.allocation
                    reservation = debt[i] if route=='verified_or_advance' else prior_cap
                    reviewed = max(0., r.allocation-reservation-r.emissions-r.land_deduction)
                    advance = -r.net_import if -r.net_import > reviewed+1e-8 else 0.
                    if advance:
                        assert route in ('original_or_advance','verified_or_advance')
                        assert advance<=r.allocation*(.10 if year<=2025 else .15)+1e-7
                    documented_sale = max(0.,-r.net_import)
                    assert documented_sale <= current + 1e-7
                    # Reserve current, domestic original units for the documented transaction.
                    current -= documented_sale
                    if documented_sale > 2e-8:sellers[i]=[(i,year,documented_sale)]
                stock[i].append((i,year,current))
                debt[i]=max(-r.bank_or_borrow,0.)
                own=r.emissions-r.ets-debt[i]
                assert own>=-1e-7
                for typ,qty,vin in [('own_ETS',r.ets,year),('own_borrow',debt[i],year+1)]:
                    if qty>1e-10:uses.append((sc,year,i,'emissions',typ,i,vin,qty))
                if r.net_import>2e-8:buyers[i]=r.net_import
                if r.net_import< -2e-8:
                    for sink,qty in [('emissions',own),('land',r.land_deduction)]:
                        for origin,vin,amt in take(i,qty):uses.append((sc,year,i,sink,'AEA',origin,vin,amt))
                    if not route:sellers[i]=take(i,-r.net_import)
            for i in sorted(buyers,key=lambda name:(name!='Sweden',name)):
                remaining=buyers[i]
                for seller,cohorts in sellers.items():
                    if partners and i=='Sweden' and seller not in partners:continue
                    for m,(origin,vin,qty) in enumerate(cohorts):
                        amt=min(qty,remaining)
                        if amt<=1e-10:continue
                        assert vin<=year
                        stock[i].append((origin,vin,amt));cohorts[m]=(origin,vin,qty-amt)
                        trades.append((sc,year,seller,i,origin,vin,amt));remaining-=amt
                assert remaining<2e-7
            for i,r in rows.iterrows():
                if i not in sellers:
                    for sink,qty in [('emissions',r.emissions-r.ets-debt[i]),('land',r.land_deduction)]:
                        for origin,vin,amt in take(i,qty):uses.append((sc,year,i,sink,'AEA',origin,vin,amt))
                max_error=max(max_error,abs(sum(v for _,_,v in stock[i])-max(r.bank_or_borrow,0)))
        assert max(debt.values())<1e-8
    t=pd.DataFrame(trades,columns=['scenario','year','seller','buyer','issuer','vintage','Mt'])
    u=pd.DataFrame(uses,columns=['scenario','year','country','sink','instrument','issuer','vintage','Mt'])
    for col,typ in [('emissions','emissions'),('land_deduction','land')]:
        idx=['scenario','year','country']
        ref=df.set_index(idx)[col]
        obs=u[u.sink==typ].groupby(idx).Mt.sum().reindex(ref.index,fill_value=0)
        max_error=max(max_error,(ref-obs).abs().max())
    assert max_error<1e-6
    for desc,frame in [('annual',df),('bilateral',t),('uses',u)]:
        frame.to_csv(out/f'{case}_{desc}.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    return max_error
