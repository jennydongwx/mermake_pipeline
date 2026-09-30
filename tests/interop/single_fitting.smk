OUT = 'results/mermake_single_0072/'
PREFIX = OUT + 'Conv_zscan1_074--R1_MER_s0__P2_B5__P2_B6_set1--'

rule all:
    input:
        OUT + 'validated.json'

rule fit_single_windows:
    input:
        config=OUT + 'settings.toml',
        preflight=OUT + 'preflight.json',
        script='tests/interop/single_fitting.py',
        launcher='workflow/scripts/run_mermake.cmd'
    output:
        dapi=PREFIX + 'dapiFeatures.npz',
        col0=PREFIX + 'col0__Xhfits.npz',
        col1=PREFIX + 'col1__Xhfits.npz',
        validation=OUT + 'validated.json'
    resources:
        gpu=1
    shell:
        '"/mnt/c/Windows/System32/cmd.exe" /d /c '
        'D:/mermake_pipeline/workflow/scripts/run_mermake.cmd '
        'D:/mermake_pipeline/results/mermake_single_0072/settings.toml && '
        '"/mnt/c/Users/RenLabUser/anaconda3/Scripts/conda.exe" run '
        '-n mermake_H0 --no-capture-output python '
        '"D:/mermake_pipeline/tests/interop/single_fitting.py" validate'
