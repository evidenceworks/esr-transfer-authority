"""Exact rational country-cap cutoff and whole-allowance feasibility on the reference path."""
from fractions import Fraction
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import coo_matrix
from trace_policy import trace
out=Path(sys.argv[1])
from numerical_inputs import prepare
from numerical_inputs import annual_ets
n,a,e,f,*_=prepare('central');sch=annual_ets(n,f)
A,E,F=[np.rint(x*1e6).astype('int64') for x in (a,e,f)]
raw=E-A;b=-raw.sum(axis=1)+np.minimum(F,raw.clip(min=0).sum(axis=1));D=(-b).clip(min=0).sum();S=b.clip(min=0)
loan=np.c_[A[:,1:6]*75//1000,A[:,6:]*5//100,np.zeros(len(n),dtype='int64')]
K=np.floor(np.minimum(f[:,None],sch.cumsum(axis=1))*1e6+1e-6).astype('int64')
U=raw.cumsum(axis=1)-np.minimum(K,raw.clip(min=0).cumsum(axis=1))-loan
h=int(max(U[n.index('Croatia')])-(-b[n.index('Croatia')]))
res=[]
for tag,net,bridge in [('gross',False,0),('bridge',False,h),('net',True,0)]:
    req=int(D+(0 if net else h-bridge));q0=Fraction(req,int(S.sum()))
    def volume(q):return sum((q*int(v)).__floor__() for v in S)
    # At most 27 unit discontinuities beyond the continuous cut are needed.
    points=sorted({Fraction((q0*int(v)).__floor__()+j,int(v)) for v in S if v for j in range(29)}|{q0})
    q=next(z for z in points if z>=q0 and volume(z)>=req)
    below=[z for z in points if z<q]
    # At q minus an arbitrarily small epsilon each binding rational cap drops one.
    prev=volume(q)-sum(1 for v in S if v and (q*int(v)).denominator==1)
    assert prev<req<=volume(q)
    bank,buy,sell,ets=np.arange(4*A.size).reshape(4,*A.shape);nv=4*A.size
    lo=np.zeros(nv);hi=np.full(nv,np.inf)
    lo[bank]=-loan;hi[bank[:,:-1]]=np.c_[A[:,0]*75//100,(A.cumsum(axis=1)[:,1:9]//4)]
    hi[ets]=raw.clip(min=0)
    rr=[];cc=[];vv=[];L=[];H=[]
    def add(entries,l,h):
        for v,x in entries:rr.append(len(L));cc.append(v);vv.append(x)
        L.append(l);H.append(h)
    for i in range(27):
        cap=(q*int(S[i])).__floor__()+(bridge if n[i]=='Croatia' else 0)
        add([(v,1) for v in sell[i]]+([(v,-1) for v in buy[i]] if net else []),-np.inf,cap)
        for k in range(10):
            eq=[(bank[i,k],1),(buy[i,k],-1),(sell[i,k],1),(ets[i,k],-1)]
            if k:eq.append((bank[i,k-1],-1))
            add(eq,-raw[i,k],-raw[i,k]);add([(v,1) for v in ets[i,:k+1]],-np.inf,K[i,k])
            advance=A[i,k]*(10 if k<5 else 15)//100
            r=-raw[i,k];hi[sell[i,k]]=max(advance,r)
            if k and r>advance:add([(sell[i,k],1),(bank[i,k-1],-1)],-np.inf,r)
    for k in range(10):add([(v,1) for v in buy[:,k]]+[(v,-1) for v in sell[:,k]],0,0)
    mat=coo_matrix((vv,(rr,cc)),shape=(len(L),nv)).tocsr()
    obj=np.zeros(nv);obj[sell]=1
    z=milp(obj,integrality=np.ones(nv),bounds=Bounds(lo,hi),constraints=LinearConstraint(mat,L,H),options={'mip_rel_gap':0})
    assert z.success,z.message
    x=np.rint(z.x).astype('int64')
    assert (mat@x>=L).all() and (mat@x<=H).all() and (x>=lo).all() and (x<=hi).all()
    I,O=x[buy],x[sell];B=x[bank];prevB=np.c_[np.zeros(27,dtype='int64'),B[:,:-1]]
    Q=np.where(O>np.maximum(0,A+np.minimum(0,prevB)-E),O,0)
    P=np.zeros_like(Q)
    for k in range(10):
        need=Q[:,k].sum()
        for i in range(27):
            v=min(need,I[i,k]);P[i,k]=v;need-=v
        assert need==0
    df=pd.DataFrame(index=pd.MultiIndex.from_product([['reference'],n,range(2021,2031)],names=['scenario','country','year'])).reset_index()
    for key,v in dict(allocation=A,emissions=E,land_deduction=np.zeros_like(A),ets=x[ets],bank_or_borrow=B,net_import=I-O,gross_in=I,gross_out=O,advance_in=P,advance_out=Q).items():df[key]=v.ravel()/1e6
    key='central_integer_'+tag;err=trace(df,[],out,key,'verified_or_advance')
    res.append((key,str(q),float(q),req,prev,volume(q),h,bridge,int(np.maximum(U.max(axis=1),0).sum()),err))
pd.DataFrame(res,columns='case exact_q fraction_q required_units capacity_just_below capacity_at_q HR_extra_units HR_authority_units total_purchase_cut_units trace_max_Mt'.split()).to_csv(out/'integer_thresholds.csv',index=False)
