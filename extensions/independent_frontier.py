"""Independent sparse assembly of the annual menu-B problem.

Uses the archived scenario loader for inputs, NOT its constraint builder.
Comparators change one restriction at a time. Removed bank ceilings are an
outer relaxation, not a claim that every resulting bank is legally admissible.
Outputs are conditional optimization results, not observed AEA transactions.
"""
from pathlib import Path
import argparse, sys, json, time, hashlib
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix, vstack, hstack, csr_matrix
from scipy.optimize import milp, linprog, Bounds, LinearConstraint

class MatrixRows:
    def __init__(self): self.i=[];self.j=[];self.v=[];self.rhs=[]
    def add(self, pairs, rhs):
        r=len(self.rhs)
        for c,v in pairs:
            if v: self.i.append(r);self.j.append(int(c));self.v.append(float(v))
        self.rhs.append(float(rhs))
    def matrix(self,n): return coo_matrix((self.v,(self.i,self.j)),shape=(len(self.rhs),n)).tocsr()

def refresh(d):
    """Recalculate bounds after a deliberately changed scenario array."""
    a,p,f,sch=d['a'],d['p'],d['f'],d['schedule']
    raw=p-a; b=-raw.sum(axis=2)+np.minimum(f,np.maximum(raw,0).sum(axis=2))
    floor=np.maximum(b,0).min(axis=0)
    loan=np.zeros_like(a);loan[:,:5]=.075*a[:,1:6];loan[:,5:9]=.05*a[:,6:10]
    cuts=raw.cumsum(axis=2)-np.minimum(np.minimum(f[:,None],sch.cumsum(axis=1)),np.maximum(raw,0).cumsum(axis=2))-loan
    gross=np.maximum(0,cuts.max(axis=2));lower=gross.sum(axis=1)-floor.sum();binding=int(lower.argmax())
    d.update(b=b,floor=floor,cuts=cuts,gross=gross,lower=lower,L=float(lower[binding]),binding=binding,capacity=gross[binding]+b[binding]-floor)
    return d

def assemble(d,bank_mode='baseline',order_mode='baseline'):
    a,p,sch,f=d['a'],d['p'],d['schedule'],d['f']; S,N,T=p.shape
    # Different allocation order and no dummy q/recourse variables.
    current=0;idx={}
    for key in ('buy','sell','bank','ets'):
        idx[key]=np.arange(current,current+S*N*T).reshape(S,N,T);current+=S*N*T
    idx['U']=np.arange(current,current+N);current+=N
    histories=list(dict.fromkeys(d['groups']));gids=np.array([histories.index(g) for g in d['groups']])
    # First-window advance orders always remain common. In the comparator,
    # second-window orders may depend on the first review's observed history.
    keys=[(k,g) for k in range(T) for g in (range(len(histories)) if order_mode=='history' and k>=5 else [0])]
    pre={}
    for k,g in keys:
        pre[k,g]=(np.arange(current,current+N),np.arange(current+N,current+2*N));current+=2*N
    nv=current; lo=np.zeros(nv);hi=np.full(nv,np.inf)
    E,Q=MatrixRows(),MatrixRows()
    loan=np.zeros_like(a);loan[:,:5]=.075*a[:,1:6];loan[:,5:9]=.05*a[:,6:10]
    banklimit=.25*np.cumsum(a,axis=1);banklimit[:,0]=.75*a[:,0]
    for k,g in keys:
        pb,ps=pre[k,g];hi[ps]=(.1 if k<5 else .15)*a[:,k]
        E.add([(v,1) for v in pb]+[(v,-1) for v in ps],0)
        for i in range(N):Q.add([(pb[i],1),(ps[i],1)]+[(v,-1) for v in ps],0)
    buy,sell,bank,ets=(idx[k] for k in ('buy','sell','bank','ets'))
    for s in range(S):
        anchor=int(np.flatnonzero(gids==gids[s])[0])
        for i in range(N):
            Q.add([(v,1) for v in sell[s,i]]+[(idx['U'][i],-1)],d['floor'][i])
        for k in range(T):
            pb,ps=pre[k,int(gids[s]) if order_mode=='history' and k>=5 else 0]
            E.add([(v,1) for v in buy[s,:,k]]+[(v,-1) for v in sell[s,:,k]],0)
            for i in range(N):
                b,I,O,K=bank[s,i,k],buy[s,i,k],sell[s,i,k],ets[s,i,k]
                lo[b]=-loan[i,k]
                if bank_mode=='baseline' and k<9:hi[b]=banklimit[i,k]
                nominal=a[i,k]-p[s,i,k];upfront=(.1 if k<5 else .15)*a[i,k]
                hi[O]=max(upfront,nominal)
                prior=loan[i,k-1] if k else 0.
                if nominal>upfront and k:Q.add([(O,1),(bank[s,i,k-1],-1)],nominal)
                Q.add([(pb[i],1),(I,-1)],0);Q.add([(ps[i],1),(O,-1)],0)
                if nominal<=prior:E.add([(O,1),(ps[i],-1)],0)
                elif nominal<=upfront:
                    Q.add([(O,1)],nominal)
                    if k:Q.add([(O,1),(bank[s,i,k-1],-1)],nominal)
                # Separate off-diagonal feasibility for advance and review trades.
                Q.add([(I,1),(O,1),(pb[i],-1),(ps[i],-1)]+[(v,-1) for v in sell[s,:,k]]+[(v,1) for v in ps],0)
                hi[K]=min(p[s,i,k],max(p[s,i,k]-a[i,k],0.))
                Q.add([(v,1) for v in ets[s,i,:k+1]],min(f[i],sch[i,:k+1].sum()))
                pairs=[(b,1),(I,-1),(O,1),(K,-1)]
                if k:pairs.append((bank[s,i,k-1],-1))
                E.add(pairs,a[i,k]-p[s,i,k])
                if s!=anchor and k<5:
                    for X in (buy,sell,ets):E.add([(X[s,i,k],1),(X[anchor,i,k],-1)],0)
    M=np.maximum(0,np.maximum(a[None,:,:]*np.r_[np.full(5,.1),np.full(5,.15)],a[None,:,:]-p).sum(axis=2).max(axis=0)-d['floor'])
    hi[idx['U']]=M
    return dict(E=E.matrix(nv),er=np.array(E.rhs),Q=Q.matrix(nv),qr=np.array(Q.rhs),lo=lo,hi=hi,idx=idx,M=M,pre=pre,nv=nv)

def solve(d,out,bank='baseline',orders='baseline',k=None,cardinality=False,time_limit=600):
    t=time.perf_counter();m=assemble(d,bank,orders);N=len(d['names']);nv=m['nv'];idx=m['idx'];E,Q,er,qr=m['E'],m['Q'],m['er'],m['qr']
    objective=np.zeros(nv);objective[idx['U']]=1
    lo,hi=m['lo'],m['hi'];integral=None
    if cardinality:
        # Necessary country ceilings at the global lower bound, allowing the
        # explicitly retained 1e-7 Mt aggregate numerical slack.
        m['M']=np.minimum(m['M'],np.maximum(0,d['capacity']+1e-7))
        hi[idx['U']]=m['M']
    if cardinality or k is not None:
        eligible=np.flatnonzero(m['M']>1e-10);nz=len(eligible)
        E=hstack([E,csr_matrix((E.shape[0],nz))],format='csr');Q=hstack([Q,csr_matrix((Q.shape[0],nz))],format='csr')
        extra=MatrixRows()
        for j,i in enumerate(eligible):extra.add([(idx['U'][i],1),(nv+j,-m['M'][i])],0)
        if k is not None:extra.add([(nv+j,1) for j in range(nz)],k)
        if cardinality:extra.add([(v,1) for v in idx['U']],d['L']+1e-7)
        Q=vstack([Q,extra.matrix(nv+nz)],format='csr');qr=np.r_[qr,extra.rhs]
        lo=np.r_[lo,np.zeros(nz)];hi=np.r_[hi,np.ones(nz)];integral=np.r_[np.zeros(nv),np.ones(nz)]
        objective=np.r_[np.zeros(nv),np.ones(nz)] if cardinality else np.r_[objective,np.zeros(nz)]
    M=vstack([E,Q],format='csr');lb=np.r_[er,np.full(len(qr),-np.inf)];ub=np.r_[er,qr]
    if integral is None:
        r=linprog(objective,A_ub=Q,b_ub=qr,A_eq=E,b_eq=er,bounds=list(zip(lo,hi)),method='highs',options={'time_limit':time_limit,'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    else:
        r=milp(objective,integrality=integral,bounds=Bounds(lo,hi),constraints=LinearConstraint(M,lb,ub),options={'time_limit':time_limit,'mip_rel_gap':0.})
    record=dict(persistence=d.get('lambda',.4), precision_halfwidth_Mt=d.get('precision',.05), bank=bank,orders=orders,maximum_holders=k,cardinality_at_L=cardinality,paths=len(d['labels']),lower_bound_Mt=d['L'],floor_Mt=float(d['floor'].sum()),status=int(r.status),message=r.message,objective=None if r.fun is None else float(r.fun),seconds=time.perf_counter()-t,variables=len(lo),constraints=M.shape[0],nonzeros=M.nnz)
    if r.x is not None:
        x=r.x;violation=max(0.,np.max(lb-M@x),np.max(M@x-ub),np.max(lo-x),np.max(x-hi))
        record.update(total_authority_Mt=float(x[idx['U']].sum()),max_constraint_violation_Mt=float(violation),positive_holders=int(np.count_nonzero(x[idx['U']]>1e-7)),countries=[d['names'][i] for i,v in enumerate(x[idx['U']]) if v>1e-7])
        if integral is not None:record.update(dual_bound=float(r.mip_dual_bound),mip_gap=float(r.mip_gap),nodes=int(r.mip_node_count),max_integrality_error=float(np.max(np.abs(x[nv:]-np.rint(x[nv:])))))
        pd.DataFrame({'country':d['names'],'authority_Mt':x[idx['U']],'M_Mt':m['M']}).to_csv(out/'menu.csv',index=False)
        np.savez_compressed(out/'solution.npz',x=x,U=x[idx['U']],bank=x[idx['bank']],buy=x[idx['buy']],sell=x[idx['sell']],ets=x[idx['ets']])
        if violation>1e-7:record['validation_failure']='Primal residual exceeds 1e-7 Mt'
    (out/'result.json').write_text(json.dumps(record,indent=2)+'\n');print(json.dumps(record),flush=True)
    return record

def load_inputs(root,lam=.4,precision=.05):
    if not (0 <= lam <= 1 and 0 <= precision <= .05):
        raise ValueError('Persistence must be in [0,1] and precision halfwidth in [0,.05].')
    sys.path.insert(0,str(root/'capacity/code'))
    from analysis_inputs import joint_inputs, prepare, paths
    d=joint_inputs(root/'capacity/data')
    if lam != .4 or precision != .05:
        names,a,e0,f,r0,delta0,labs=prepare(root/'capacity/data','central')
        errors=pd.read_csv(root/'capacity/data/projection_discrepancies.csv')
        futures={}
        for corner,eps in [('central',0.),('adverse',precision)]:
            r=[np.zeros(len(names))];delta=[np.zeros(len(names))]
            for _,g in errors.groupby(['vintage','year']):
                g=g.set_index('country').loc[names]
                old=g.emissions_mt_vintage.to_numpy()-eps
                recent=g.emissions_mt_2026.to_numpy()+eps
                r.append(recent/old-1);delta.append(recent-old)
            futures[corner]=paths(e0+eps,np.array(r),np.array(delta),lam)
        arrays=[]
        for h,eps in [('central',0.),('adverse',precision)]:
            for c in ('central','adverse'):
                arrays.extend([np.column_stack(((e0+eps)[:,:5],p[:,5:])) for p in futures[c]])
        d['p']=np.array(arrays);refresh(d)
    d.update({'lambda':lam,'precision':precision})
    return d

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--bank',choices=['baseline','unbounded'],default='baseline');ap.add_argument('--orders',choices=['baseline','history'],default='baseline');ap.add_argument('--k',type=int);ap.add_argument('--cardinality',action='store_true');ap.add_argument('--lambda-value',type=float,default=.4);ap.add_argument('--precision',type=float,default=.05);ap.add_argument('--time-limit',type=float,default=600)
    a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=True);d=load_inputs(a.root,a.lambda_value,a.precision);solve(d,a.out,a.bank,a.orders,a.k,a.cardinality,a.time_limit)
