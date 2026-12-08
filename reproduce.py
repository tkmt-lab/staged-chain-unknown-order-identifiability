#!/usr/bin/env python3
"""Offline, standard-library reproduction of bounded algebra checks.

Run from any directory. Copied source programs run in private output folders;
source, input snapshots and baselines are never modified. No proof certification.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import resource
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
NAMES = ('darboux', 'equilibrium', 'boundary', 'weighted', 'recovery')
VOLATILE = {'elapsed_seconds', 'maxrss_bytes', 'peak_rss_bytes', 'ru_maxrss_platform_units'}


def scientific(value):
    if isinstance(value, dict):
        return {k: scientific(v) for k, v in value.items() if k not in VOLATILE}
    if isinstance(value, list):
        return [scientific(v) for v in value]
    return value


OUTPUT_MARK = '.baseline-output'
OUTPUT_FORMAT = b'five baseline checks, format 1\n'


def baseline_outputs():
    names = {OUTPUT_MARK, 'summary.json', 'darboux/independent-results.json'}
    for job in NAMES:
        for filename in (job + '.py', 'stdout.txt', 'stderr.txt', 'result.json'):
            names.add(job + '/' + filename)
    return names


def integrity(root):
    manifest = root / 'MANIFEST.sha256'
    if manifest.is_symlink() or not manifest.is_file():
        raise ValueError('missing or linked manifest: MANIFEST.sha256')
    entries = {}
    errors = []
    for line in manifest.read_text(encoding='utf-8').splitlines():
        digest, sep, name = line.partition('  ')
        if not sep or not re.fullmatch('[0-9a-f]{64}', digest) or not name:
            errors.append('invalid manifest line: ' + line)
        elif name == manifest.name or name.split('/')[0] in ('build', '.git'):
            errors.append('reserved manifest entry: ' + name)
        elif name in entries:
            errors.append('duplicate: ' + name)
        else:
            entries[name] = digest

    payload = set()
    generated = set()
    def scan(directory):
        if directory == root/'build' or root/'build' in directory.parents:
            marker = directory / OUTPUT_MARK
            if (not marker.is_symlink() and marker.is_file()
                    and marker.stat().st_size == len(OUTPUT_FORMAT)
                    and marker.read_bytes() == OUTPUT_FORMAT):
                generated.update(directory / name for name in baseline_outputs())
        for path in directory.iterdir():
            name = path.relative_to(root).as_posix()
            if path == manifest:
                continue
            if path.is_symlink():
                errors.append('linked entry: ' + name)
            elif (name == '.git' and shutil.which('git') and
                  subprocess.run(['git', 'rev-parse', '--resolve-git-dir', str(path)],
                                 stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode == 0):
                continue
            elif path.is_dir():
                scan(path)
            elif not path.is_file():
                errors.append('nonregular entry: ' + name)
            elif path not in generated:
                payload.add(name)

    scan(root)
    errors.extend('missing: ' + name for name in sorted(entries.keys() - payload))
    errors.extend('unregistered: ' + name for name in sorted(payload - entries.keys()))
    for name in sorted(entries.keys() & payload):
        if hashlib.sha256((root/name).read_bytes()).hexdigest() != entries[name]:
            errors.append('hash mismatch: ' + name)
    if errors:
        raise ValueError('\n'.join(errors))
    return len(entries)


def limits():
    resource.setrlimit(resource.RLIMIT_CPU, (60, 60))


def run(output):
    if sys.flags.optimize:
        raise ValueError('assertions must be enabled; do not use -O')
    count = integrity(ROOT)
    output.mkdir(parents=True, exist_ok=True)
    if output == ROOT/'build' or ROOT/'build' in output.parents:
        (output/OUTPUT_MARK).write_bytes(OUTPUT_FORMAT)
    start = time.perf_counter()
    records = []
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', PYTHONNOUSERSITE='1')
    env.pop('PYTHONPATH', None)
    env.pop('PYTHONOPTIMIZE', None)
    for name in NAMES:
        work = output/name
        work.mkdir(exist_ok=True)
        copied = work/(name+'.py')
        shutil.copyfile(ROOT/'checks'/(name+'.py'), copied)
        r = subprocess.run([sys.executable, '-I', '-B', str(copied)],
                           cwd=work, env=env, capture_output=True, text=True,
                           timeout=60, preexec_fn=limits)
        (work/'stdout.txt').write_text(r.stdout)
        (work/'stderr.txt').write_text(r.stderr)
        if r.returncode:
            raise RuntimeError(name+' failed: '+r.stderr[-2000:])
        if name == 'darboux':
            actual = json.loads((work/'independent-results.json').read_text())
        else:
            actual = json.loads(r.stdout)
        expected = json.loads((ROOT/'baseline'/(name+'.json')).read_text())
        if scientific(actual) != scientific(expected):
            raise AssertionError(name+': scientific output differs from baseline')
        (work/'result.json').write_text(json.dumps(actual, indent=2)+'\n')
        rss = next((actual[k] for k in ('peak_rss_bytes','maxrss_bytes','ru_maxrss_platform_units') if k in actual), None)
        if rss is not None and 'peak_rss_bytes' not in actual and sys.platform != 'darwin':
            rss *= 1024
        records.append({'check':name, 'baseline_match':True,
                        'elapsed_seconds':actual.get('elapsed_seconds'),
                        'peak_rss_bytes':rss})
    result = {'status':'PASS', 'manifest_entries':count, 'checks':records,
              'elapsed_seconds':time.perf_counter()-start,
              'cpu_limit_seconds_per_child':60, 'wall_limit_seconds_per_child':60,
              'rss_limit_enforced':False, 'cost_usd':0,
              'network_required':False, 'formal_proof_certification':False}
    (output/'summary.json').write_text(json.dumps(result, indent=2)+'\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--extensions', action='store_true')
    args = parser.parse_args()
    dest = args.output.resolve()
    # Avoid accidental replacement of shipped files or protected directories.
    if dest == ROOT or any(dest == ROOT/name or ROOT/name in dest.parents
                           for name in ('checks','baseline','inputs','validation')):
        parser.error('choose a separate output directory, e.g. build/checks')
    try:
        print(json.dumps(run(dest), indent=2))
        if args.extensions:
            sys.stdout.flush(); os.execv(sys.executable, [sys.executable, '-B', str(ROOT/'extensions/reproduce.py'), '--output', str(dest/'extensions')])
    except (ValueError, AssertionError, RuntimeError, subprocess.TimeoutExpired) as exc:
        print('FAIL:', exc, file=sys.stderr)
        raise SystemExit(1)
