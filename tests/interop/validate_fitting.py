"""Read-only fitting inspection; writes a report, never a workflow success marker."""
import hashlib
import json
from pathlib import Path
import tomllib
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
config_path = ROOT / 'tests/interop/test_mermake_set1.toml'
cfg = tomllib.loads(config_path.read_text())
manifest = json.loads((ROOT / 'tests/interop/mermake_manifest.json').read_text())
out = Path(cfg['paths']['output_folder'])
fov = 'Conv_zscan1_074'
records, errors = [], []
# Round inventory previously checked against the NAS; no GPU or NAS access here.
for image in manifest['images']:
    tag = Path(image).parent.name
    names = [(cfg['paths']['dapi_save'].format(fov=fov, tag=tag), ['Xh_plus', 'Xh_minus'])]
    names += [(cfg['paths']['hyb_save'].format(fov=fov, tag=tag, icol=c), ['Xh'])
              for c in range(manifest['shape'][0] - 1)]
    for name, keys in names:
        record = {'file': name, 'arrays': {}, 'metadata_differences': []}
        try:
            with np.load(out / name, allow_pickle=False) as data:
                record['version'] = str(data['version'].item())
                for key in keys:
                    arr = data[key]
                    if arr.ndim != 2 or arr.shape[1] != 8 or not np.isfinite(arr).all():
                        raise ValueError(f'{key}: invalid shape or nonfinite data')
                    record['arrays'][key] = {'shape': list(arr.shape), 'dtype': str(arr.dtype),
                        'coordinate_min': arr[:, :3].min(0).tolist() if len(arr) else None,
                        'coordinate_max': arr[:, :3].max(0).tolist() if len(arr) else None}
                saved = {(section, key): value for section, key, value in data['args']}
                for section, values in cfg.items():
                    for key, value in values.items():
                        if saved.get((section, key)) != str(value):
                            record['metadata_differences'].append({'section': section, 'key': key,
                                'saved': saved.get((section, key)), 'provided': str(value)})
        except Exception as exc:
            errors.append({'file': name, 'error': str(exc)})
        records.append(record)
report = {'scope': 'existing fitting file completeness and integrity only',
          'status': 'failed' if errors else 'passed', 'expected_files': len(records),
          'config_sha256': hashlib.sha256(config_path.read_bytes()).hexdigest(),
          'errors': errors, 'files': records,
          'limitations': ['Not evidence of a completed Snakemake fitting run.',
                         'No raw-image overlay or scientific quality assessment.',
                         'Dummy and real drift files are excluded.']}
target = out / 'fitting_validation_report.json'
target.write_text(json.dumps(report, indent=2))
print(json.dumps({'status': report['status'], 'files': len(records), 'errors': errors,
    'versions': sorted({r.get('version', 'unknown') for r in records}),
    'metadata_difference_keys': sorted({d['section']+'.'+d['key'] for r in records for d in r['metadata_differences']}),
    'report': str(target)}, indent=2))
raise SystemExit(bool(errors))
