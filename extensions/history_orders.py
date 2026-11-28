"""Allow only second-window advance orders to depend on the first review history.
Use two history blocks with equal U and equal first-window advance marginals.
Identical marginals admit the same deterministic bilateral matching."""
import json,sys,os
from pathlib import Path
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
import numpy as np
from scipy.sparse import block_diag,coo_matrix,vstack
repo,out=map(Path,sys.argv[1:3])
sys.path.insert(0,str(repo/'capacity/code'))
import volume_budget as vb
from analysis_inputs import joint_inputs
from capacity_study import make_problem
d=joint_inputs(repo/'capacity/data')
def grouped(data):
    models=[]
    for start in [0,26]:
        sub=dict(data)
        for ky in ['labels','p','groups','b']:sub[ky]=data[ky][start:start+26]
        m=make_problem(sub)
        # Each block was built with its own floors. Replace only the RHS of its 27*26 cap rows.
        idmap={int(v):i for i,v in enumerate(m['option'])}
        c=m['A_ub'].tocsc()
        for j,i in idmap.items():
            rows=c.indices[c.indptr[j]:c.indptr[j+1]]
            assert len(rows)==26
            assert np.allclose(m['b_ub'][rows],m['protected'][i])
            m['b_ub'][rows]=data['floor'][i]
        models.append(m)
    a,b=models
    n=len(a['bounds'])
    eq=block_diag([a['A_eq'],b['A_eq']],format='csr')
    shared=np.r_[a['option'],a['prebuy'][:,:5].ravel(),a['presell'][:,:5].ravel()]
    rr=np.arange(len(shared))
    link=coo_matrix((np.r_[np.ones(len(rr)),-np.ones(len(rr))],(np.r_[rr,rr],np.r_[shared,n+shared])),shape=(len(rr),2*n))
    return dict(option=a['option'],bounds=a['bounds']+b['bounds'],A_eq=vstack([eq,link]),b_eq=np.r_[a['b_eq'],b['b_eq'],np.zeros(len(rr))],A_ub=block_diag([a['A_ub'],b['A_ub']],format='csr'),b_ub=np.r_[a['b_ub'],b['b_ub']])
vb.make_problem=grouped
vb.emit_policy=lambda *args,**kw:None
for k in [5,4]:
    print(vb.solve_budget(d,out/str(k),k),flush=True)
