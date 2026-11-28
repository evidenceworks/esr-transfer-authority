"""Reproduce national compliance accounts, contracts and resource bounds."""
from pathlib import Path
import argparse,csv,hashlib,json,os,subprocess,sys,time

ROOT=Path(__file__).resolve().parent

def source_check():
    rows=list(csv.DictReader((ROOT/'input_manifest.csv').open(newline='')))
    for row in rows:
        path=ROOT/row['path']
        if not (hashlib.sha256(path.read_bytes()).hexdigest()==row['sha256']):
            raise AssertionError(row['path'])
    return len(rows)

def elapsed(seconds):
    minutes, seconds = divmod(int(seconds), 60)
    return f'{minutes}:{seconds:02d}'


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',choices=['quick','core'],default='quick')
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();output=a.output.resolve()
    if output.exists() and any(output.iterdir()):raise SystemExit('Use a new or empty output directory.')
    output.mkdir(parents=True,exist_ok=True);logs=output/'logs';logs.mkdir()
    started=time.perf_counter();inputs=source_check();stages=[]
    env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','PYTHONDONTWRITEBYTECODE':'1','PYTHONOPTIMIZE':'0'}
    titles = {
        'baseline': 'National accounts and contract models',
        'capacity': 'Minimum authority and holder count',
        'holder_frontier': 'Four- and five-holder contracts',
        'six_country_checks': 'Annual settlement and policy checks',
        'adverse': 'Forecast revisions and land debits',
        'resources': 'Resource bounds and sensitivity certificates',
    }
    if a.mode == 'quick':
        print('Checking source data, resource bounds and certificates', flush=True)

    def run(label, args):
        before = time.perf_counter()
        title = titles.get(label) if a.mode == 'core' else None
        if title:
            print(f'{elapsed(before - started)}  {title}', flush=True)
        log = logs / (label + '.log')
        with log.open('w') as stream:
            with subprocess.Popen([sys.executable, *map(str, args)], cwd=ROOT, env=env,
                                  stdout=stream, stderr=subprocess.STDOUT) as process:
                while True:
                    try:
                        status = process.wait(timeout=60)
                        break
                    except subprocess.TimeoutExpired:
                        now = time.perf_counter()
                        print(f'{elapsed(now - started)}  {title or "Numerical checks"}'
                              f' ({elapsed(now - before)} in this stage)', flush=True)
            if status:
                stream.flush()
                detail = '\n'.join(log.read_text(errors='replace').splitlines()[-10:])
                raise SystemExit(f'{title or label} failed.\n{detail}')
        stages.append({'stage': label, 'seconds': time.perf_counter() - before})
    if a.mode=='core':
        run('baseline',['reproduce_baseline.py','--output',output/'baseline'])
        run('capacity',['capacity/code/capacity_study.py','--output',output/'capacity','--task','core'])
        run('holder_frontier',['capacity/code/volume_budget.py','--output',output/'frontier','--maxima','5','4'])
        run('six_country_checks',['capacity/code/audit_policy.py','--policy',output/'capacity','--output',output/'six_country_checks'])
        run('five_country_checks',['capacity/code/audit_policy.py','--policy',output/'frontier/5','--prefix','budgeted','--output',output/'five_country_checks','--allow-extra-authority'])
        run('adverse',['code/adverse_checks.py','--output',output/'adverse'])
    else:
        quick=output/'source_cells';quick.mkdir()
        run('national_source_cells',['code/national.py',quick])
        run('capacity_bounds',['capacity/code/capacity_study.py','--output',output/'capacity','--task','bounds'])
        run('adverse_arithmetic',['code/adverse_checks.py','--output',output/'adverse','--arithmetic-only'])
    run('resources',['resources/code/resource_envelope.py','--output',output/'resources'])
    # This uses the selected reference policy in Quick and the newly solved policy in Core.
    annual=output/'capacity/six_country_annual.csv.gz' if a.mode=='core' else ROOT/'capacity/reference/six_country/six_country_annual.csv.gz'
    run('relaxed_ETS_bound',['code/relaxed_ets_bound.py','--annual',annual,'--cuts','capacity/reference/account_cuts.csv.gz','--ets','data/ets_2025_1405_actual.xhtml','--output',output/'relaxed_ETS'])
    run('holder_certificate', ['extensions/exact_certificate.py', ROOT, output/'holder_certificate'])
    run('external_resource_bound', ['extensions/external.py', output/'external_resources'])
    run('history_only', ['extensions/history_only_external_bound.py', output/'external_resources/external_inputs_and_bounds.csv'])
    run('sensitivity_certificates',['extensions/certificates.py',ROOT,output/'certified_sensitivities.json'])
    q=json.loads((output/'capacity/quantity_bounds.json').read_text())
    r=json.loads((output/'resources/resource_envelope_checks.json').read_text())
    if not (abs(q['minimum_volume_lower_Mt']-43.76888475)<1e-7):
        raise AssertionError("Reproduction validation failed: abs(q['minimum_volume_lower_Mt']-43.76888475)<1e-7")
    if not (abs(float(r['main_WEM']['with_revised_ETS_full_LRU_legal_safety_Mt'])+114.662774)<1e-7):
        raise AssertionError("Reproduction validation failed: abs(float(r['main_WEM']['with_revised_ETS_full_LRU_legal_safety_Mt'])+114.662774)<1e-7")
    claims={'joint_authority_lower_Mt':q['minimum_volume_lower_Mt'],
            'WEM_favorable_balance_Mt':float(r['main_WEM']['favorable_margin_Mt']),
            'WEM_revised_ETS_and_land_balance_Mt':float(r['main_WEM']['with_revised_ETS_full_LRU_legal_safety_Mt']),
            'WEM_also_granting_safety_balance_Mt':float(r['main_WEM']['with_revised_ETS_full_LRU_and_safety_Mt'])}
    if a.mode=='core':
        b=json.loads((output/'baseline_verification.json').read_text())
        six=json.loads((output/'capacity/cardinality_result.json').read_text())
        five=json.loads((output/'frontier/5/result.json').read_text())
        four=json.loads((output/'frontier/4/result.json').read_text())
        if not (b['byte_identical']==212):
            raise AssertionError("Reproduction validation failed: b['byte_identical']==212")
        if not (six['minimum_counterparties']==6 and six['mip_gap']==0):
            raise AssertionError("Reproduction validation failed: six['minimum_counterparties']==6 and six['mip_gap']==0")
        if not (abs(five['minimum_volume_Mt']-43.97312950)<1e-7 and five['mip_gap']==0):
            raise AssertionError("Reproduction validation failed: abs(five['minimum_volume_Mt']-43.97312950)<1e-7 and five['mip_gap']==0")
        if not (four['status']==2):
            raise AssertionError("Reproduction validation failed: four['status']==2")
        claims.update(baseline_outputs_identical=212,holders_at_volume_minimum=6,five_holder_volume_Mt=five['minimum_volume_Mt'],four_holder_model_status='infeasible')
    report={'mode':a.mode,'seconds':time.perf_counter()-started,'frozen_inputs_verified':inputs,'stages':stages,'claims':claims}
    (output/'run_summary.json').write_text(json.dumps(report,indent=2)+'\n')
    print(f'{a.mode.capitalize()} complete in {elapsed(report["seconds"])}.', flush=True)

if __name__ == '__main__':
    if not __debug__:
        # Several numerical auditors use assertions. Run them with checks active.
        env = os.environ.copy()
        env.pop('PYTHONOPTIMIZE', None)
        sys.exit(subprocess.call([sys.executable, str(Path(__file__).resolve()), *sys.argv[1:]], env=env))
    main()
