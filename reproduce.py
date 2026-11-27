"""Run the independent checks and exact analyses for the paper.

Use the built-in model and grids. Write the table records and Figure 1
source to the selected output directory.
"""

import argparse
import os
from pathlib import Path
import subprocess
import sys


REPOSITORY = Path(__file__).resolve().parent
CALCULATIONS = (
    'certify_abc',
    'check_abc_certificate',
    'certify_ab',
    'threshold_and_onset',
    'pair_comparators',
    'terminal_grid',
    'switch_path_risk',
    'calibrate_pair_controllers',
    'pooled_counts',
    'matched_comparison',
    'endpoint_diagnostics',
    'plot_campaign_risk',
    'compare_stopping',
    'decision_ablation',
    'emission_sensitivity',
    'parameter_sensitivity',
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=REPOSITORY / 'results',
                        help='destination for generated data and figure source')
    args = parser.parse_args()
    output = args.output.expanduser().resolve()
    output.mkdir(parents=True, exist_ok=True)
    environment = dict(os.environ)
    environment['SENSOR_RESULTS_DIR'] = str(output)
    environment['PYTHONPATH'] = os.pathsep.join(
        str(REPOSITORY / part) for part in ('src', 'tests')
    )

    subprocess.run([sys.executable, '-B', '-m', 'unittest', 'test_pair_comparators'],
                   cwd=REPOSITORY, env=environment, check=True)
    for calculation in CALCULATIONS:
        print(f'Running {calculation}', flush=True)
        subprocess.run([sys.executable, '-B', '-X', 'utf8', '-m', calculation],
                       cwd=REPOSITORY, env=environment, check=True)
    print(f'Paper results written to {output}', flush=True)


if __name__ == '__main__':
    main()
