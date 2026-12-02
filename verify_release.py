#!/usr/bin/env python3
"""Run the frozen-record mathematical and numerical checks for the public release.

This wrapper is repository-specific; the mathematical verifiers under
numerics/reference and numerics/verify_* remain byte-for-byte unchanged.
"""
from pathlib import Path
import subprocess, sys, json, hashlib
ROOT=Path(__file__).resolve().parent
jobs=[
 ('phase8_exact_certificates', ['numerics/reference/phase8/verify_phase8.py']),
 ('phase9_matched_records', ['numerics/reference/phase9/verify_phase9.py']),
 ('harmonic_exact_scan', ['numerics/verify_additional.py','harmonic']),
 ('refined_block_length', ['numerics/verify_additional.py','refined_static']),
 ('synthetic_chronology', ['numerics/verify_chronology.py']),
 ('state_preparation', ['checks/phase1/check_reference_model.py']),
 ('GEAT_channels', ['checks/phase2/check_geat_channels.py']),
 ('min_tradeoff', ['checks/phase3/check_min_tradeoff.py']),
 ('decoy_model', ['checks/phase4/check_decoy_model.py']),
 ('physical_reduction_example', ['checks/phase7/check_physical_reduction.py']),
]
logs=ROOT/'verification_logs';logs.mkdir(exist_ok=True)
status=[]
for name,argv in jobs:
    p=subprocess.run([sys.executable,str(ROOT/argv[0]),*argv[1:]],cwd=ROOT,capture_output=True,text=True)
    (logs/(name+'.log')).write_text(p.stdout+p.stderr,encoding='utf-8')
    print(name, 'PASS' if p.returncode==0 else 'FAIL',flush=True)
    status.append(dict(test=name,passed=p.returncode==0,returncode=p.returncode))
    if p.returncode:break
(logs/'summary.json').write_text(json.dumps(status,indent=2)+'\n')
if not status or not all(s['passed'] for s in status):
    sys.exit(1)
print('ALL TESTS PASS: only the declared reference model was verified; no hardware certification.')
