"""Annual national settlement and observable-counterparty procurement experiments."""
from pathlib import Path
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


def build_problem(names, labels, a, physical, land, schedule, ceiling, budgets, common_until,
           partners, criterion, q_limit=None, cap_kind='gross', croatia_resale=0., proof_path=None, transfer_route=None,
           firm=None, options=False, book=False, bank_relax=False, crossloan=True, first_groups=None, option_countries=None):
    """Construct the dated-account constraint matrices and variable indices."""
    s,n,t = physical.shape
    anchors=[0]*s if first_groups is None else [first_groups.index(g) for g in first_groups]
    block = s*n*t
    bank, buy, sell, ets = np.arange(4*block).reshape(4,s,n,t)
    delta = np.arange(4*block,4*block+s*n).reshape(s,n)
    iq, ir = 4*block+s*n,4*block+s*n+1
    hr_id, se_id = ir+1, ir+2
    start = ir+3
    option = np.arange(start,start+n)
    prebuy, presell = np.arange(start+n,start+n+2*n*t).reshape(2,n,t)
    nv = start+n+2*n*t
    firm = np.zeros(n) if firm is None else np.asarray(firm)
    protected = np.maximum(budgets,0).min(axis=0)
    equal, less = Rows(), Rows()
    bounds = [(0,None)]*nv
    debit = physical + land[None,:,:]
    year_caps = np.maximum(debit-a,0)
    max_bank = .25*a.cumsum(axis=1)
    max_bank[:,0] = .75*a[:,0]
    borrow = np.zeros_like(a)
    borrow[:,:5] = .075*a[:,1:6]
    borrow[:,5:9] = .05*a[:,6:10]
    if not crossloan: borrow[:,4]=0
    if book:
        for k in range(t):
            equal.add([(v,1) for v in prebuy[:,k]]+[(v,-1) for v in presell[:,k]],0)
            for i in range(n):
                bounds[presell[i,k]]=(0,(.10 if k<5 else .15)*a[i,k])
                less.add([(prebuy[i,k],1),(presell[i,k],1)]+[(v,-1) for v in presell[:,k]],0)
    if options:
        for i in range(n):
            bounds[option[i]]=(0,(0 if option_countries is not None and names[i] not in option_countries else (None if options=='absolute' else np.maximum(budgets[:,i],0).max()-protected[i])))
    se = names.index('Sweden')
    for j in range(s):
        for k in range(t):
            equal.add([(buy[j,i,k],1) for i in range(n)]+[(sell[j,i,k],-1) for i in range(n)],0)
            if partners:
                less.add([(buy[j,se,k],1)]+[(sell[j,names.index(name),k],-1) for name in partners],0)
            if book:
                for i in range(n):
                    # Hall cut on the complete bilateral graph with its diagonal removed.
                    less.add([(buy[j,i,k],1),(sell[j,i,k],1),(prebuy[i,k],-1),(presell[i,k],-1)]+[(v,-1) for v in sell[j,:,k]]+[(v,1) for v in presell[:,k]],0)
        for i in range(n):
            supply = max(budgets[j,i],0.)
            sale_constraint=[(v,1) for v in sell[j,i]]
            if cap_kind=='net':
                sale_constraint += [(v,-1) for v in buy[j,i]]
            if criterion=='H' and names[i] in ('Croatia','Sweden'):
                sale_constraint.append((hr_id if names[i]=='Croatia' else se_id,-1))
            extra=croatia_resale if names[i]=='Croatia' else 0.
            if options!='absolute':less.add(sale_constraint+[(iq,-supply)],firm[i]+extra)
            if options:
                # All branches face the same signed menu; exercise also obeys each branch's surplus.
                less.add(sale_constraint+[(option[i],-1)],protected[i]+extra)
                if options!='absolute':less.add([(v,1) for v in sell[j,i,:5]],protected[i]+extra)
            for k in range(t):
                bounds[bank[j,i,k]] = (-borrow[i,k],max_bank[i,k] if k<9 and not bank_relax else None)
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
                    if book:
                        # Orders are paired across counterparties before the second-window signal.
                        less.add([(prebuy[i,k],1),(buy[j,i,k],-1)],0)
                        less.add([(presell[i,k],1),(sell[j,i,k],-1)],0)
                        # When domestic reviewed supply cannot exceed the advance ceiling,
                        # conservatively route the whole sale through its prebooked order.
                        threshold=prior_loan_cap if book=='review_positive' else upfront
                        if nominal<=threshold:
                            equal.add([(sell[j,i,k],1),(presell[i,k],-1)],0)
                        else:
                            # Remaining reviewed sale after deducting advance and prior borrowing.
                            # Together with the nominal cap above this reserves each original unit once.
                            if nominal<=upfront:
                                less.add([(sell[j,i,k],1)],nominal)
                                if k: less.add([(sell[j,i,k],1),(bank[j,i,k-1],-1)],nominal)
                bounds[ets[j,i,k]] = (0, min(physical[j,i,k],year_caps[j,i,k]))
                balance = [(bank[j,i,k],1),(buy[j,i,k],-1),(sell[j,i,k],1),(ets[j,i,k],-1)]
                if k: balance.append((bank[j,i,k-1],-1))
                equal.add(balance,a[i,k]-debit[j,i,k])
                less.add([(v,1) for v in ets[j,i,:k+1]], min(ceiling[i],schedule[i,:k+1].sum()))
                if j!=anchors[j] and k<common_until:
                    for v in (buy,sell):
                        equal.add([(v[j,i,k],1),(v[anchors[j],i,k],-1)],0)
                if j!=anchors[j] and k<5:
                    equal.add([(ets[j,i,k],1),(ets[anchors[j],i,k],-1)],0)
            if criterion=='R':
                # Positive part suffices for zero-sum positions.
                moves=[(v,1) for v in buy[j,i]]+[(v,-1) for v in sell[j,i]]
                moves += [(v,-1) for v in buy[0,i]]+[(v,1) for v in sell[0,i]]
                less.add(moves+[(delta[j,i],-1)],0)
        if criterion=='R':less.add([(v,1) for v in delta[j]]+[(ir,-1)],0)
    if q_limit is not None:bounds[iq]=(0,q_limit)
    obj=np.zeros(nv)
    target=iq if criterion=='q' else ir
    if options: obj[option]=1
    elif criterion=='H':
        obj[[hr_id,se_id]]=1
    else:obj[target]=1
    mat_e,mat_l=equal.matrix(nv),less.matrix(nv)
    def solve(c):
        return linprog(c,A_ub=mat_l,b_ub=less.rhs,A_eq=mat_e,b_eq=equal.rhs,bounds=bounds,
                       method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
    return dict(names=names,labels=labels,a=a,physical=physical,land=land,bank=bank,buy=buy,sell=sell,ets=ets,option=option,prebuy=prebuy,presell=presell,bounds=bounds,A_eq=mat_e,b_eq=np.array(equal.rhs),A_ub=mat_l,b_ub=np.array(less.rhs),protected=protected)
