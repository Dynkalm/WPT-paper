"""Fast consistency checks for the R4.1 release. Standard library only."""
import argparse
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_release(folder):
    def read(name):
        with (folder / (name + '.csv')).open(encoding='utf-8-sig', newline='') as stream:
            return list(csv.DictReader(stream))

    audit = json.loads((folder / 'independent.json').read_text(encoding='utf-8'))
    require(audit['status'] == 'PASS', 'Run verify.py before checking this release')
    for name, digest in audit['sha256_LF'].items():
        data = (folder / name).read_bytes().replace(b'\r\n', b'\n')
        require(hashlib.sha256(data).hexdigest() == digest, f'Stale independent check for {name}')

    cases = {row['id']: row for row in read('cases')}
    theory = {row['id']: row for row in read('theory')}
    pilot = {key for key, case in cases.items() if case['pilot'] == '1'}
    require(len(cases) == 498 and len(pilot) == 76 and cases.keys() == theory.keys(), 'Case keys')
    outcomes, witness, summary = read('endpoints'), read('witness'), read('case_summary')
    require(len(summary) == 76 and {row['id'] for row in summary} == pilot, 'Pilot subset')
    require(len(witness) == 9 and {row['id'] for row in witness} == {'92'} and '92' not in pilot,
            'W13 follow-ups must be outside the pilot')
    reference = read('rf_reference')
    keys = [(row['id'], row['run']) for row in outcomes + witness]
    require(len(keys) == len(set(keys)) and keys == [(r['id'], r['run']) for r in reference],
            'RF reference keys do not match the saved returns')
    for row, rf in zip(outcomes + witness, reference):
        require(abs(float(row['L']) - float(rf['L800'])) < 1e-10 and
                abs(float(row['rf_W']) - float(rf['energy_W'])) < 1e-13 and
                (float(row['pg']) <= 1e-6) == (float(rf['pg800']) <= 1e-6), 'RF cross-check')

    grouped = defaultdict(list)
    for row in outcomes:
        grouped[row['id']].append(row)
    require(grouped.keys() == pilot, 'Unexpected case in endpoint ledger')
    methods = {'SCP', 'PGA', 'SQP'}
    for case in summary:
        key = case['id']
        block = grouped[key]
        primary = [r for r in block if r['phase'] == 'primary']
        starts = {r['start'] for r in primary}
        require(len(starts) == 8 and len(primary) == 24, f'Primary count for {key}')
        for start in starts:
            same = [r for r in primary if r['start'] == start]
            vectors = {tuple(r[f'x{i}'] for i in range(1, 17)) for r in same}
            require({r['solver'] for r in same} == methods and len(vectors) == 1, f'Unpaired {key}')
        reps = {}
        for r in primary:
            if int(r['class']) > 0:
                reps.setdefault(r['class'], r['run'])
        expected = Counter((rep, s) for rep in reps.values() for s in methods)
        actual = Counter((r['parent'], r['solver']) for r in block if r['phase'] == 'replay')
        require(expected == actual and len(reps) == int(case['clusters']), f'Missing replay for {key}')
        best = max(float(r['L']) for r in block if r['stationary'] == '1')
        require(abs(best - float(case['bestL'])) < 1e-9, f'Unexpected best L for {key}')
        for r in block:
            passed = float(r['pg']) <= 1e-6 and float(r['feas']) <= 1e-8
            matched = passed and abs(float(r['L']) - best) <= 1e-6 * max(1., abs(best))
            require(passed == (r['stationary'] == '1') and matched == (r['matched'] == '1'),
                    f'Status changed for {key} run {r["run"]}')
        v = math.sqrt(1600 * float(case['MRTdc_W']))
        require(abs(v / .027153 + math.log1p(v / .008) - float(theory[key]['Lmrt'])) < 1e-10,
                f'Raw MRT DC mismatch for {key}')
    probes = read('probes')
    require(len(probes) == 996 and all(r['agrees'] == '1' for r in probes), 'Stability probes')
    print(f'PASS. {len(pilot)} paired cases, {len(outcomes)} returns and {len(witness)} W13 checks.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=Path(__file__).resolve().parents[1] / 'results')
    check_release(parser.parse_args().results)
