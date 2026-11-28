"""National source cells and historical discrepancy trajectories."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from numerics import retention_weights
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parents[1]/'data'
DATA=HERE

def inputs():
    current=pd.read_csv(DATA/'esr_country_year.csv')
    err=pd.read_csv(DATA/'projection_discrepancies.csv')
    meta=pd.read_csv(DATA/'esr_country_metadata.csv').set_index('country')
    names=sorted(current.country.unique());years=list(range(2021,2031))
    a=current.pivot(index='country',columns='year',values='allocation_mt').loc[names,years].to_numpy()
    e=current.pivot(index='country',columns='year',values='emissions_mt').loc[names,years].to_numpy()
    notified=meta.loc[names,'ets_flex_total_mt'].to_numpy()
    vectors=[np.zeros(len(names))];absolute=[np.zeros(len(names))];labels=['baseline']
    for (v,y),f in err.groupby(['vintage','year'],sort=True):
        f=f.set_index('country').loc[names]
        assert len(f)==27 and (f.status_vintage=='projection').all()
        # Recalculate, rather than reuse the precomputed relative_difference.
        r=f.emissions_mt_2026.to_numpy()/f.emissions_mt_vintage.to_numpy()-1
        d=f.emissions_mt_2026.to_numpy()-f.emissions_mt_vintage.to_numpy()
        vectors.append(r);absolute.append(d);labels.append(f'v{v}_target{y}')
    return names,years,a,e,notified,np.array(vectors),np.array(absolute),labels

def scenario_paths(a,e,relative,absolute,lam,form='proportional'):
    z=np.repeat(e[None,:,:],len(relative),axis=0)
    decay=retention_weights(lam)
    if form=='proportional':
        z[:,:,5:]+=relative[:,:,None]*e[None,:,5:]*decay[None,None,:]
    else:
        z[:,:,5:]+=absolute[:,:,None]*decay[None,None,:]
    assert (z>=0).all()
    return z

def exact_ets_totals(names):
    root=ET.parse(HERE/'ets_2025_1405_actual.xhtml').getroot()
    totals={}
    for row in root.findall('.//{*}tr'):
        cells=row.findall('{*}td')
        if len(cells)!=2:continue
        name=' '.join(''.join(cells[0].itertext()).split())
        if name not in names:continue
        digits=''.join(ch for ch in ''.join(cells[1].itertext()) if ch.isdigit())
        if digits:totals[name]=int(digits)
    assert len(totals)==9,totals
    return totals

def annual_ets(names,totals):
    """Cancellation schedule from exact statutory total notification ceilings.

    Denmark and Luxembourg cancel only 2021-25 after their 2024 downward
    revisions. Sweden's new notification applies 2025-30. Malta's 2%/7%
    profile gives weights .02 for four years and .07 for six years.
    """
    annual=np.repeat(totals[:,None]/10,10,axis=1)
    for i,name in enumerate(names):
        if name in ['Denmark','Luxembourg']:
            annual[i]=np.r_[np.full(5,totals[i]/5),np.zeros(5)]
        elif name=='Sweden':
            annual[i]=np.r_[np.zeros(4),np.full(6,totals[i]/6)]
        elif name=='Malta':
            w=np.r_[np.full(4,.02),np.full(6,.07)]
            annual[i]=totals[i]*w/w.sum()
    assert np.max(np.abs(annual.sum(axis=1)-totals))<1e-10
    return annual

def prepare(corner='central'):
    names,years,a,e,f,r,d,labels=inputs()
    source=pd.read_csv(DATA/'esr_country_year_exact_aea.csv')
    a=source.pivot(index='country',columns='year',values='allocation_mt').loc[names,years].to_numpy()
    totals=exact_ets_totals(names);f=np.array([totals.get(name,0)/1e6 for name in names])
    if corner!='central':
        sign=1 if corner=='adverse' else -1;e=e+sign*.05
        errors=pd.read_csv(DATA/'projection_discrepancies.csv')
        r=[np.zeros(len(names))];d=[np.zeros(len(names))]
        for key,g in errors.groupby(['vintage','year'],sort=True):
            g=g.set_index('country').loc[names]
            current=g.emissions_mt_2026.to_numpy()+sign*.05
            old=g.emissions_mt_vintage.to_numpy()-sign*.05
            r.append(current/old-1);d.append(current-old)
        r=np.array(r);d=np.array(d)
    return names,a,e,f,r,d,labels
