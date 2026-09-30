"""Workstation-specific real fitting test; run in Windows mermake_w_drift."""
import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import pickle
import re
import subprocess
import sys
import tomllib

ROOT = Path('D:/mermake_pipeline')
OUT = ROOT / 'results/mermake_test'
SOURCE = ROOT / 'tests/interop/test_mermake.toml'
CONFIG = ROOT / 'tests/interop/test_mermake_set1.toml'
MANIFEST = ROOT / 'tests/interop/mermake_manifest.json'
FOV = 'Conv_zscan1_074'

def prepare():
    text = SOURCE.read_text()
    replacements = {
        'hyb_range': "'R0_*_set1:R15_*_set1'",
        'output_folder': "'D:/mermake_pipeline/results/mermake_test'",
        'fov_range': "'74:74'",
        'drift_save': "'trick.pkl'",
        'redo': 'false',
    }
    for key, value in replacements.items():
        text, count = re.subn(r'^' + key + r'\s*=.*$', key + ' = ' + value, text, flags=re.M)
        if count != 1:
            raise ValueError(f'Expected exactly one {key}')
    cfg = tomllib.loads(text)
    from mermake.io import FolderFilter, read_im
    p = cfg['paths']
    matches = FolderFilter(p['hyb_range'], p['regex'], 74, 74).get_matches(p['hyb_folders'])
    images = matches.get((1, 74), [])
    images.sort(key=lambda s: int(re.match(r'R(\d+)', Path(s).parent.name)[1]))
    rounds = [int(re.match(r'R(\d+)', Path(s).parent.name)[1]) for s in images]
    if rounds != list(range(16)) or any(Path(s).stem != FOV for s in images):
        raise ValueError(f'Expected exactly R0-R15 for {FOV}; found {images}')
    if not Path(p['psf_file']).is_file():
        raise FileNotFoundError(p['psf_file'])
    outputs = []
    shapes = []
    for s in images:
        shape = list(read_im(s).shape)
        if len(shape) != 4 or shape[0] < 2:
            raise ValueError(f'Invalid shape: {s}: {shape}')
        shapes.append(shape)
        tag = Path(s).parent.name
        outputs.append(p['dapi_save'].format(fov=FOV, tag=tag))
        outputs.extend(p['hyb_save'].format(fov=FOV, tag=tag, icol=c) for c in range(shape[0]-1))
    if any(s != shapes[0] for s in shapes):
        raise ValueError('Inconsistent image shapes')
    CONFIG.write_text(text)
    MANIFEST.write_text(json.dumps(dict(images=images, shape=shapes[0], outputs=outputs,
        reference=images[len(images)//2], config_sha256=hashlib.sha256(text.encode()).hexdigest()), indent=2))
    print(MANIFEST.read_text())

def run():
    if importlib.metadata.version('mermake') != '0.0.72':
        raise RuntimeError('Expected MERMAKE 0.0.72')
    manifest = json.loads(MANIFEST.read_text())
    if hashlib.sha256(CONFIG.read_text().encode()).hexdigest() != manifest['config_sha256']:
        raise RuntimeError('Test config changed; prepare again')
    OUT.mkdir(parents=True, exist_ok=True)
    # A real four-item pickle is required by MERMAKE 0.0.72's input loader.
    # This sentinel is private to fitting, NEVER used by compute_drift/decoding.
    sentinel = OUT / 'trick.pkl'
    payload = [[], [], 'SKIP_INTERNAL_DRIFT', 'NOT_A_DRIFT_RESULT']
    if not sentinel.exists():
        with sentinel.open('xb') as handle:
            pickle.dump(payload, handle)
    elif sentinel.read_bytes() != pickle.dumps(payload):
        raise RuntimeError('Unexpected trick.pkl; preserve it and inspect before running')
    with (OUT / 'mermake.log').open('w') as log:
        subprocess.run([sys.executable, '-u', '-m', 'mermake', '--gpu', '0', str(CONFIG)],
                       cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, check=True)
    # Fresh process loads the validator independently of the fitting launcher.
    subprocess.run([sys.executable, str(Path(__file__).resolve()), 'validate'], check=True)

def validate():
    import numpy as np
    manifest = json.loads(MANIFEST.read_text())
    counts = {}
    for name in manifest['outputs']:
        path = OUT / name
        if name.endswith('.npz'):
            with np.load(path, allow_pickle=False) as data:
                keys = ['Xh_plus', 'Xh_minus'] if 'dapiFeatures' in name else ['Xh']
                for key in keys:
                    arr = data[key]
                    if arr.ndim != 2 or arr.shape[1] != 8 or not np.isfinite(arr).all():
                        raise ValueError(f'Invalid array {path}: {key}: {arr.shape}')
                    counts[name + ':' + key] = len(arr)
    (OUT / 'validated.json').write_text(json.dumps(dict(status='passed', counts=counts,
        reference=manifest['reference'], config_sha256=manifest['config_sha256']), indent=2))
    print('Validated', len(manifest['outputs']), 'MERMAKE outputs')

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('mode', choices=['prepare', 'run', 'validate'])
    mode = parser.parse_args().mode
    if sys.platform != 'win32':
        raise RuntimeError('Windows Python required')
    {'prepare': prepare, 'run': run, 'validate': validate}[mode]()
