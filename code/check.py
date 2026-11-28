"""Check annual transfer policies and derive regret-free volume certificates from separate tables."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
out=Path(sys.argv[1])
from numerical_inputs import prepare
from numerical_inputs import annual_ets
errs=[];cert=[];account=[];allfirm=[]
P=pd.read_csv(out/'national_prefix.csv.gz')
def peak(x):return np.abs(np.asarray(x)).max(initial=0.)
for corner in ['central','adverse']:
    n,A,E,F,*_=prepare(corner);schedule=annual_ets(n,F)
    pp=P[(P.corner==corner)&(P.scenario.str.startswith(('reference','prop_','abs_')))]
    unique=pp[pp.year==2030]
    for k,g in unique.groupby('country'):
        allfirm.append((corner,k,-g.terminal_balance.min(),g.loc[g.terminal_balance.idxmin(),'scenario']))
    gm=unique.groupby('scenario')
    floors=unique.assign(positive=unique.terminal_balance.clip(lower=0)).groupby('country').positive.min().sum()
    for sc,g in gm:
        G=g.peak.sum()
        cert.append((corner,sc,floors,g.terminal_deficit.sum(),G,G-floors))
    for folder in sorted(out.glob('*_annual.csv.gz')):
        tag=folder.name.removesuffix('_annual.csv.gz')
        if (tag.startswith('adverse'))!=(corner=='adverse'):continue
        a=pd.read_csv(folder);t=pd.read_csv(out/(tag+'_bilateral.csv.gz'));u=pd.read_csv(out/(tag+'_uses.csv.gz'))
        v=pd.read_csv(out/(tag+'_routes.csv.gz'));assert (t.seller==t.issuer).all() and (t.year==t.vintage).all() and (t.seller!=t.buyer).all()
        residue=0.
        for key in ['gross_in','gross_out','advance_in','advance_out']:
            subj='buyer' if key.endswith('in') else 'seller'
            g=t[t.stage=='advance'] if key.startswith('advance') else t
            sums=g.groupby(['scenario',subj,'year']).Mt.sum()
            ai=a.set_index(['scenario','country','year'])[key];residue=max(residue,peak(ai-sums.reindex(ai.index,fill_value=0)))
        for sc,g in a.groupby('scenario'):
            def mat(key):return g.pivot(index='country',columns='year',values=key).loc[n].to_numpy()
            b=mat('bank_or_borrow');prior=np.c_[np.zeros(len(n)),b[:,:-1]]
            k=mat('ets');im=mat('gross_in');ex=mat('gross_out');x=mat('emissions');l=mat('land_deduction');ad=mat('advance_out')
            residue=max(residue,peak(b-prior-A+x+l-k-im+ex),peak(mat('allocation')-A),peak(mat('net_import')-im+ex))
            assert (k.cumsum(axis=1)-np.minimum(F[:,None],schedule.cumsum(axis=1))).max()<1e-7
            assert np.max(ex-(A+np.minimum(0,prior)))<1e-7
            reviewed=np.maximum(0,A+np.minimum(0,prior)-x-l)
            assert np.max(ex-ad-np.maximum(0,reviewed-ad))<1e-7
            for typ,ref in [('emissions',x),('land',l)]:
                z=u[(u.scenario==sc)&(u.sink==typ)].groupby(['country','year']).Mt.sum()
                residue=max(residue,peak(ref-z.reindex(pd.MultiIndex.from_product([n,range(2021,2031)]),fill_value=0).to_numpy().reshape(27,10)))
            ug=u[(u.scenario==sc)&(u.instrument!='own_ETS')]
            used=ug.groupby(['issuer','vintage']).Mt.sum().reindex(pd.MultiIndex.from_product([n,range(2021,2031)]),fill_value=0).to_numpy().reshape(27,10)
            assert np.max(used-A)<1e-7 and (ug.vintage<=ug.year+(ug.instrument=='own_borrow').astype(int)).all()
            if tag.endswith(('_absolute_contract','_review_absolute')):
                assert np.max(ex.sum(axis=1)-mat('signed_option')[:,0]-mat('protected_floor')[:,0])<1e-7
        na=0.
        for subs in [t[t.stage=='advance'],t[t.year<=2025]]:
            z=subs.pivot_table(index=['year','stage','seller','buyer','issuer','vintage'],columns='scenario',values='Mt',aggfunc='sum',fill_value=0).reindex(columns=a.scenario.unique(),fill_value=0)
            na=max(na,(z.max(axis=1)-z.min(axis=1)).max())
        for key in ['ets','bank_or_borrow','gross_in','gross_out']:
            z=a[a.year<=2025].pivot(index=['country','year'],columns='scenario',values=key)
            na=max(na,(z.max(axis=1)-z.min(axis=1)).max())
        assert max(na,residue)<1e-6,(tag,na,residue)
        errs.append((tag,a.scenario.nunique(),len(a),len(t),na,residue))
        if tag.endswith(('_ref_bridge','_absolute_contract')):
            for sc,g in a[a.year==2025].groupby('scenario'):
                account.append((tag,sc,g.bank_or_borrow.clip(lower=0).sum(),(-g.bank_or_borrow.clip(upper=0)).sum(),len(g[g.bank_or_borrow>1e-7])))
c=pd.DataFrame(cert,columns='corner scenario firm_floor_pool terminal_demand gross_prefix_required additional_absolute_lower_bound'.split())
for corner,g in c.groupby('corner'):
    lower=g.additional_absolute_lower_bound.max()
    name=corner+'_absolute_contract'
    a=pd.read_csv(out/(name+'_annual.csv.gz'))
    optimum=a.groupby('country').signed_option.first().sum();assert abs(optimum-lower)<1e-6
c.to_csv(out/'contract_volume_certificate.csv',index=False)
pd.DataFrame(allfirm,columns=['corner','country','minimum_common_net_import','binding_path']).to_csv(out/'firm_plan_cut.csv',index=False)
pd.DataFrame(errs,columns=['case','scenarios','accounts','bilateral_rows','max_information_error','max_account_error']).to_csv(out/'policy_audit.csv',index=False)
pd.DataFrame(account,columns=['case','scenario','positive_2025_carry','loan_from_2026','states_carrying']).to_csv(out/'cross_window.csv',index=False)
print('audited',len(errs),'policies; absolute optima match independent gross-purchase cuts')
