"""Reproduce national compliance accounts, contracts and resource bounds."""
from pathlib import Path
import argparse,csv,hashlib,json,os,signal,subprocess,sys,time

ROOT=Path(__file__).resolve().parents[1]

def source_check():
    rows=list(csv.DictReader((ROOT/'manifests/input_manifest.csv').open(newline='')))
    for row in rows:
        path=ROOT/row['path']
        if not (hashlib.sha256(path.read_bytes()).hexdigest()==row['sha256']):
            raise AssertionError(row['path'])
    return len(rows)

def elapsed(seconds):
    minutes, seconds = divmod(int(seconds), 60)
    return f'{minutes}:{seconds:02d}'


def can_run_two(proc=Path('/proc')):
    """Check the CPU allowance and free memory visible to this Linux process."""
    if sys.platform != 'linux':
        return False
    try:
        if len(os.sched_getaffinity(0)) < 2:
            return False
        available = next(int(line.split()[1]) * 1024 for line in
                         (proc / 'meminfo').read_text().splitlines() if line.startswith('MemAvailable:'))
        groups = {}
        for line in (proc / 'self/cgroup').read_text().splitlines():
            _, controllers, location = line.split(':', 2)
            for controller in controllers.split(','):
                groups[controller] = Path(location)
        mounted = set()
        for line in (proc / 'self/mountinfo').read_text().splitlines():
            mount, system = line.split(' - ', 1)
            kind, _, options = system.split()[:3]
            if kind not in {'cgroup', 'cgroup2'}:
                continue
            root, mountpoint = map(Path, mount.split()[3:5])
            controllers = [''] if kind == 'cgroup2' else ['cpu', 'memory']
            for controller in controllers:
                if controller not in groups or (controller and controller not in options.split(',')):
                    continue
                mounted.add(controller)
                location = groups[controller]
                if '..' in location.parts:
                    return False
                if location.is_relative_to(root):
                    folder = mountpoint / location.relative_to(root)
                elif location == Path('/'):
                    folder = mountpoint
                else:
                    return False
                if not folder.is_dir():
                    return False
                while True:
                    cpu = folder / 'cpu.max'
                    if not controller and cpu.exists():
                        quota, period = cpu.read_text().split()
                        if quota != 'max' and int(quota) < 2 * int(period):
                            return False
                    if controller == 'cpu':
                        quota = int((folder / 'cpu.cfs_quota_us').read_text())
                        if quota >= 0 and quota < 2 * int((folder / 'cpu.cfs_period_us').read_text()):
                            return False
                    limit = folder / ('memory.max' if not controller else 'memory.limit_in_bytes')
                    if controller != 'cpu' and limit.exists():
                        cap = limit.read_text().strip()
                        if cap != 'max':
                            usage = folder / ('memory.current' if not controller else 'memory.usage_in_bytes')
                            available = min(available, int(cap) - int(usage.read_text()))
                    if folder == mountpoint:
                        break
                    folder = folder.parent
        if any(groups[key] != Path('/') and key not in mounted for key in ('', 'cpu', 'memory') if key in groups):
            return False
        return available >= 3 * 1024**3
    except (OSError, ValueError, StopIteration):
        return False


def run_independent(jobs, logs, env, titles, started):
    """Overlap at most two independent stages. Each owns its process group."""
    pending = list(jobs)
    running = {}
    durations = {}
    last_message = time.monotonic()

    interrupted = None

    def request_stop(signum, frame):
        nonlocal interrupted
        interrupted = signum

    previous = {sig: signal.signal(sig, request_stop) for sig in (signal.SIGTERM, signal.SIGINT)}
    try:
        while pending or running:
            if interrupted:
                raise SystemExit(128 + interrupted)
            for child, (name, before) in list(running.items()):
                status = child.poll()
                if status is None:
                    continue
                if status:
                    lines = (logs / (name + '.log')).read_text(errors='replace').splitlines()
                    raise SystemExit(f'{titles[name]} failed.\n' + '\n'.join(lines[-10:]))
                durations[name] = time.perf_counter() - before
                del running[child]
            while pending and len(running) < 2:
                name, args = pending.pop(0)
                before = time.perf_counter()
                print(f'{elapsed(before - started)}  {titles[name]}', flush=True)
                with (logs / (name + '.log')).open('w') as stream:
                    child = subprocess.Popen([sys.executable, *map(str, args)], cwd=ROOT, env=env,
                                             stdout=stream, stderr=subprocess.STDOUT, start_new_session=True)
                running[child] = (name, before)
                last_message = time.monotonic()
            if running:
                if time.monotonic() - last_message >= 60:
                    active = ' / '.join(titles[name] for name, _ in running.values())
                    print(f'{elapsed(time.perf_counter() - started)}  {active}', flush=True)
                    last_message = time.monotonic()
                time.sleep(0.2)
    finally:
        for child in running:
            try:
                os.killpg(child.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
        for child in running:
            child.wait()
        for sig, handler in previous.items():
            signal.signal(sig, handler)
    return durations


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',choices=['quick','core'],default='quick')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--exhaustive-holders',action='store_true',help='Repeat the global mixed-integer holder searches.')
    a=p.parse_args();output=a.output.resolve()
    if output.exists() and any(output.iterdir()):raise SystemExit('Use a new or empty output directory.')
    output.mkdir(parents=True,exist_ok=True);logs=output/'logs';logs.mkdir()
    started=time.perf_counter();inputs=source_check();stages=[]
    env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','PYTHONDONTWRITEBYTECODE':'1','PYTHONOPTIMIZE':'0'}
    titles = {
        'baseline': 'National accounts and contract models',
        'capacity': 'Minimum authority and holder count',
        'holder_frontier': 'Four- and five-holder contracts',
        'certified_frontier': 'Exact holder bounds and annual settlement',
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
        baseline = ('baseline', ['code/reproduce_baseline.py', '--output', output / 'baseline'])
        capacity = ('capacity', ['capacity/code/capacity_study.py', '--output', output / 'capacity', '--task', 'core'])
        frontier = ('holder_frontier', ['capacity/code/volume_budget.py', '--output', output / 'frontier', '--maxima', '5', '4'])
        jobs = [baseline, frontier, capacity] if a.exhaustive_holders else [baseline, ('certified_frontier', ['capacity/code/certified_frontier.py', '--output', output])]
        if can_run_two():
            times = run_independent(jobs, logs, env, titles, started)
            stages.extend({'stage': name, 'seconds': times[name]} for name, _ in jobs)
        else:
            for name, args in jobs:
                run(name, args)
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
    if a.mode != 'core' or a.exhaustive_holders:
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
        if a.exhaustive_holders:
            if not (six['minimum_counterparties']==6 and six['mip_gap']==0 and abs(five['minimum_volume_Mt']-43.97312950)<1e-7 and five['mip_gap']==0 and four['status']==2):
                raise ValueError('Mixed-integer frontier verification failed.')
        else:
            if not (six['minimum_counterparties']==6 and six['status']==five['status']=='optimal' and abs(six['total_authority_Mt']-q['minimum_volume_lower_Mt'])<1e-7 and abs(five['minimum_volume_Mt']-43.97312950)<1e-7 and four['status']=='infeasible'):
                raise ValueError('Certified frontier verification failed.')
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
