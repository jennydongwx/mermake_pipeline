import json

with open('tests/interop/mermake_manifest.json') as handle:
    manifest = json.load(handle)

rule all:
    input:
        'results/mermake_test/validated.json'

rule mermake_windows:
    input:
        config='tests/interop/test_mermake_set1.toml',
        manifest='tests/interop/mermake_manifest.json',
        launcher='tests/interop/mermake_probe.py'
    output:
        products=['results/mermake_test/' + name for name in manifest['outputs']],
        validation='results/mermake_test/validated.json'
    threads: 1
    resources:
        gpu=1
    shell:
        '"/mnt/c/Users/RenLabUser/anaconda3/Scripts/conda.exe" run '
        '-n mermake_w_drift --no-capture-output python '
        '"D:/mermake_pipeline/tests/interop/mermake_probe.py" run'
