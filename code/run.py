#!/usr/bin/env python3
"""Run the scGATention pipeline end to end.

The work lives in the two notebooks; this is the command-line way to execute them, so a full run
can be started from a shell or a job script without opening Jupyter. Every stage writes to the
cache directory it owns, and a stage whose cache is already complete is skipped, so an interrupted
run can simply be started again.

    python run.py --quick                 # code check on a 20,000-cell subsample, a few minutes
    python run.py                         # the real run: algorithm, then benchmark
    python run.py --seeds 8               # eight donor seeds, the repeat the decision rule needs
    python run.py --stage benchmark       # score an existing cache again
    python run.py --t2p                   # also fit the T2Pdecoder family

Outputs land next to this file: `sgb_*.tsv` tables and `figures/*.png`.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ALGORITHM = ROOT/'scGATention.ipynb'
BENCHMARK = ROOT/'scGATention_benchmark.ipynb'
HEADLINE_SEED = 20261215
SEED_SEQUENCE = [HEADLINE_SEED, 20261216, 20261217, 20261218, 20261219, 20261220, 20261221, 20261222]


def cache_dir(seed: int, quick: bool) -> Path:
    """Where one seed's run leaves its metacells, splits and predictions."""
    name = 'scgat_benchmark_cache_quick' if quick else 'scgat_benchmark_cache'
    return ROOT/(name if seed == HEADLINE_SEED else f'{name}_s{seed}')


def is_finished(seed: int, quick: bool) -> bool:
    """A seed is done when its cache holds the splits and all six GATention predictions."""
    directory = cache_dir(seed, quick)
    return (directory/'splits.json').exists() and len(list(directory.glob('gatention_pred__*.npy'))) == 6


def run_notebook(notebook: Path, environment: dict[str, str], timeout: int, keep_going: bool) -> int:
    """Execute one notebook in place, writing it back after every cell."""
    command = [sys.executable, str(ROOT/'run_notebook.py'), str(notebook), '--timeout', str(timeout)]
    print(f"\n=== {notebook.name} "
          + ' '.join(f'{k}={v}' for k, v in sorted(environment.items()) if k.startswith('SCGAT'))
          + ' ===', flush=True)
    began = time.time()
    completed = subprocess.run(command, cwd=ROOT, env={**os.environ, **environment})
    print(f'=== {notebook.name} exit {completed.returncode} in {time.time()-began:.0f}s ===', flush=True)
    if completed.returncode and not keep_going:
        sys.exit(completed.returncode)
    return completed.returncode


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--stage', choices=('all', 'algorithm', 'benchmark'), default='all',
                        help='which half to run (default: both)')
    parser.add_argument('--quick', action='store_true',
                        help='20,000-cell subsample and short training: a code check, never a result')
    parser.add_argument('--seeds', type=int, default=1, metavar='N',
                        help='how many donor seeds to run, 1-8 (default: 1, the headline seed). '
                             'A seed changes the metacell grouping and the splits, so each one is a '
                             'full rerun into its own cache.')
    parser.add_argument('--t2p', action='store_true',
                        help='also fit the T2Pdecoder family in the benchmark (needs GATENTION_CPTAC_ROOT)')
    parser.add_argument('--celltype-nets', action='store_true',
                        help='also run the per-cell-type network experiment (section 9)')
    parser.add_argument('--force', action='store_true', help='rerun seeds whose cache is already complete')
    parser.add_argument('--timeout', type=int, default=36000, help='per-cell timeout in seconds')
    parser.add_argument('--keep-going', action='store_true', help='carry on after a notebook fails')
    arguments = parser.parse_args()

    if not (1 <= arguments.seeds <= len(SEED_SEQUENCE)):
        parser.error(f'--seeds must be between 1 and {len(SEED_SEQUENCE)}')
    for notebook in (ALGORITHM, BENCHMARK):
        if not notebook.exists():
            parser.error(f'missing notebook: {notebook}')

    seeds = SEED_SEQUENCE[:arguments.seeds]
    base = {'SCGAT_QUICK': '1'} if arguments.quick else {}
    began = time.time()

    if arguments.stage in ('all', 'algorithm'):
        for seed in seeds:
            if is_finished(seed, arguments.quick) and not arguments.force:
                print(f'seed {seed}: cache already complete, skipping '
                      f'(--force to rerun)', flush=True)
                continue
            environment = {**base, 'SCGAT_SEED': str(seed)}
            if arguments.celltype_nets:
                environment['SCGAT_CELLTYPE_NET'] = '1'
            run_notebook(ALGORITHM, environment, arguments.timeout, arguments.keep_going)

    if arguments.stage in ('all', 'benchmark'):
        environment = dict(base)
        if arguments.t2p:
            environment['SCGAT_T2P'] = '1'
            if len(seeds) > 1:
                environment['SCGAT_T2P_SEEDS'] = 'all'
        run_notebook(BENCHMARK, environment, arguments.timeout, arguments.keep_going)

    done = [s for s in seeds if is_finished(s, arguments.quick)]
    print(f'\nfinished in {time.time()-began:.0f}s; seeds with a complete cache: {done}')
    if arguments.stage != 'algorithm':
        print(f'tables: {ROOT}/sgb_*.tsv   figures: {ROOT}/figures/')
    if len(done) < 8 and not arguments.quick:
        print('the decision rule in the benchmark asks for 8 donor seeds; run with --seeds 8 for a verdict.')


if __name__ == '__main__':
    main()
