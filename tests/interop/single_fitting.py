"""Isolated R1/FOV074 fitting test in the Windows MERMAKE 0.0.73 environment."""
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

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results/mermake_single_0072'
CONFIG = OUT / 'settings.toml'
FOV = 'Conv_zscan1_074'
HYBE = 'R1_MER_s0__P2_B5__P2_B6_set1'
FILES = [f'{FOV}--{HYBE}--dapiFeatures.npz'] + [
    f'{FOV}--{HYBE}--col{c}__Xhfits.npz' for c in (0, 1)]
SENTINEL = [[], [], 'SKIP_INTERNAL_DRIFT', 'NOT_A_DRIFT_RESULT']
EXPECTED_VERSION = '0.0.73'

def prepare():
    if OUT.exists():
        raise RuntimeError(f'Fresh output directory required: {OUT}')
    text = (ROOT / 'tests/interop/test_mermake_set1.toml').read_text()
    for key, value in {'hyb_range': repr(f'{HYBE}:{HYBE}'),
                       'output_folder': repr(OUT.as_posix()),
                       'fov_range': "'74:74'", 'drift_save': "'trick.pkl'"}.items():
        text, n = re.subn('^' + key + r'\s*=.*$', key + ' = ' + value, text, flags=re.M)
        if n != 1:
            raise ValueError(key)
    cfg = tomllib.loads(text)
    from mermake.io import FolderFilter, read_im
    import cupy as cp
    p = cfg['paths']
    matches = FolderFilter(p['hyb_range'], p['regex'], 74, 74).get_matches(p['hyb_folders'])
    images = matches.get((1, 74), [])
    if len(images) != 1 or Path(images[0]).stem != FOV:
        raise RuntimeError(f'Expected one image: {images}')
    shape = list(read_im(images[0]).shape)
    if shape[0] != 3:
        raise RuntimeError(f'Expected 2 colors + DAPI: {shape}')
    OUT.mkdir(parents=True)
    CONFIG.write_text(text)
    with (OUT / 'trick.pkl').open('wb') as f:
        pickle.dump(SENTINEL, f)
    # Exercise the exact deserializer used by ImageQueue without loading pixels.
    loaded = cp.load(str(OUT / 'trick.pkl'), allow_pickle=True)
    if loaded != SENTINEL:
        raise RuntimeError('Sentinel deserialization mismatch')
    from mermake.align import drift
    class Block:
        def fov(self): return FOV
        def iset(self): return 1
        def __len__(self):
            raise RuntimeError('Internal drift attempted instead of skipping')
    if drift(Block(), **p) is not None:
        raise RuntimeError('Internal drift was not skipped')
    (OUT / 'preflight.json').write_text(json.dumps(dict(version=importlib.metadata.version('mermake'),
        image=images[0], shape=shape, sentinel_load='passed', drift_skip='passed',
        config_sha256=hashlib.sha256(text.encode()).hexdigest()), indent=2))
    print((OUT / 'preflight.json').read_text(), flush=True)

def validate():
    import numpy as np
    counts = {}
    for name in FILES:
        with np.load(OUT / name, allow_pickle=False) as data:
            if str(data['version'].item()) != EXPECTED_VERSION:
                raise RuntimeError(f'Unexpected output version: {name}')
            for key in (['Xh_plus', 'Xh_minus'] if 'dapiFeatures' in name else ['Xh']):
                arr = data[key]
                if arr.ndim != 2 or arr.shape[1] != 8 or not np.isfinite(arr).all():
                    raise RuntimeError(f'Invalid {name}:{key}: {arr.shape}')
                counts[name + ':' + key] = len(arr)
    if (OUT / 'trick.pkl').read_bytes() != pickle.dumps(SENTINEL):
        raise RuntimeError('Dummy drift file changed')
    (OUT / 'validated.json').write_text(json.dumps(dict(status='passed', version=EXPECTED_VERSION,
        counts=counts, config_sha256=hashlib.sha256(CONFIG.read_text().encode()).hexdigest()), indent=2))
    print(f'VALIDATED: three fitting files, MERMAKE {EXPECTED_VERSION}; internal drift skipped', flush=True)

def run():
    expected = json.loads((OUT / 'preflight.json').read_text())['config_sha256']
    if expected != hashlib.sha256(CONFIG.read_text().encode()).hexdigest():
        raise RuntimeError('Config changed: use a fresh test output directory')
    with (OUT / 'mermake.log').open('a') as log:
        subprocess.run([sys.executable, '-u', '-m', 'mermake', '--gpu', '0', str(CONFIG)],
            cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, check=True)
    validate()

if __name__ == '__main__':
    os.environ['CUDA_VISIBLE_DEVICES'] = '0'
    if sys.platform != 'win32' or importlib.metadata.version('mermake') != EXPECTED_VERSION:
        raise RuntimeError(f'Requires Windows MERMAKE {EXPECTED_VERSION}')
    {'prepare': prepare, 'run': run, 'validate': validate}[sys.argv[1]]()
