"""Recalculate the national accounts and contractual policy experiments offline."""
from pathlib import Path
import argparse,csv,hashlib,json,os,subprocess,sys,time
BASE=Path(__file__).resolve().parents[1]
STAGES=['national','aggregate','experiments','alternative','policy_switch','whole_units','check','joint_reviews']

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    out=args.output.resolve()
    if out.exists() and any(out.iterdir()):raise SystemExit('Choose an empty or new output directory.')
    out.mkdir(parents=True,exist_ok=True)
    env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','PYTHONDONTWRITEBYTECODE':'1'}
    started=time.perf_counter();timing=[]
    for name in STAGES:
        t=time.perf_counter();subprocess.run([sys.executable,str(BASE/'code'/(name+'.py')),str(out)],check=True,env=env)
        timing.append({'stage':name,'seconds':time.perf_counter()-t})
    comparison=[]
    with (BASE/'manifests/expected_results.csv').open(newline='') as stream:
        for row in csv.DictReader(stream):
            path=out/row['path'];digest=hashlib.sha256(path.read_bytes()).hexdigest()
            comparison.append({'path':row['path'],'byte_identical':digest==row['sha256'],'sha256':digest})
    mismatches = [r['path'] for r in comparison if not r['byte_identical']]
    if len(comparison) != 212 or mismatches:
        raise ValueError(f'Baseline verification failed ({len(comparison)} files): {mismatches}')
    result={'outputs_compared':len(comparison),'byte_identical':sum(r['byte_identical'] for r in comparison),'seconds':time.perf_counter()-started,'stages':timing}
    (out.parent/(out.name+'_verification.json')).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
