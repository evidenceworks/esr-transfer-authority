"""Allowance data, historical discrepancy paths and dated purchase bounds."""
from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[2] / "code"))
from numerics import retention_weights
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd

def prepare(data, corner='central'):
    data=Path(data);current=pd.read_csv(data/'esr_country_year_exact_aea.csv');errors=pd.read_csv(data/'projection_discrepancies.csv')
    names=sorted(current.country.unique());years=list(range(2021,2031))
    a=current.pivot(index='country',columns='year',values='allocation_tonnes').loc[names,years].to_numpy()/1e6
    e=current.pivot(index='country',columns='year',values='emissions_mt').loc[names,years].to_numpy()
    f=np.zeros(len(names))
    for row in ET.parse(data/'ets_2025_1405_actual.xhtml').getroot().findall('.//{*}tr'):
        cells=row.findall('{*}td')
        if len(cells)!=2:continue
        name=' '.join(''.join(cells[0].itertext()).split());digits=''.join(x for x in ''.join(cells[1].itertext()) if x.isdigit())
        if name in names and digits:f[names.index(name)]=int(digits)/1e6
    eps=0 if corner=='central' else .05 if corner=='adverse' else -.05
    e=e+eps;r=[np.zeros(len(names))];d=[np.zeros(len(names))];labels=['reference']
    for (v,y),g in errors.groupby(['vintage','year']):
        g=g.set_index('country').loc[names];old=g.emissions_mt_vintage.to_numpy()-eps;recent=g.emissions_mt_2026.to_numpy()+eps
        r.append(recent/old-1);d.append(recent-old);labels.append(f'v{v}_target{y}')
    return names,a,e,f,np.array(r),np.array(d),labels

def annual_ets(names,f):
    schedule=np.tile(f[:,None]/10,(1,10))
    for i,name in enumerate(names):
        if name in ('Denmark','Luxembourg'):schedule[i]=[f[i]/5]*5+[0.]*5
        elif name=='Sweden':schedule[i]=[0.]*4+[f[i]/6]*6
        elif name=='Malta':schedule[i]=f[i]*np.array([.02]*4+[.07]*6)/.5
    return schedule

def paths(e,r,d,lam=.4):
    decay=retention_weights(lam);out=[e.copy()]
    for form,shocks in [('prop',r[1:]),('abs',d[1:])]:
        for shock in shocks:
            p=e.copy();p[:,5:]+=shock[:,None]*decay[None,:]*(e[:,5:] if form=='prop' else 1.);out.append(p)
    return np.array(out)

def joint_inputs(data):
    histories={};futures={}
    for corner in ('central','adverse'):
        names,a,e,f,r,d,labs=prepare(data,corner)
        histories[corner]=e[:,:5];futures[corner]=paths(e,r,d)[:,:,5:]
    tags=['reference']+['prop_'+x for x in labs[1:]]+['abs_'+x for x in labs[1:]]
    p=[];labels=[];groups=[]
    for h,first in histories.items():
        for c,future in futures.items():
            for name,last in zip(tags,future):
                p.append(np.column_stack((first,last)));labels.append(h+'__'+c+'__'+name);groups.append(h)
    p=np.array(p);schedule=annual_ets(names,f);raw=p-a
    b=-raw.sum(axis=2)+np.minimum(f,np.maximum(raw,0).sum(axis=2));floor=np.maximum(b,0).min(axis=0)
    borrow=np.column_stack((.075*a[:,1:6],.05*a[:,6:10],np.zeros(len(names))))
    cuts=raw.cumsum(axis=2)-np.minimum(np.minimum(f[:,None],schedule.cumsum(axis=1)),np.maximum(raw,0).cumsum(axis=2))-borrow
    gross=np.maximum(0,cuts.max(axis=2));lower=gross.sum(axis=1)-floor.sum();binding=int(lower.argmax())
    capacity=gross[binding]+b[binding]-floor
    return dict(names=names,a=a,p=p,f=f,schedule=schedule,b=b,floor=floor,labels=labels,groups=groups,cuts=cuts,gross=gross,lower=lower,L=float(lower[binding]),binding=binding,capacity=capacity)
