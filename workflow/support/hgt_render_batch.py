"""Dispatch a bounded group of private HGT plot requests to one R process."""
import argparse
import json
import os
import subprocess
import sys
from pathlib import Path


def render(directories):
    jobs = []
    for directory in directories:
        family = directory.parent.name
        arguments = (directory / 'args').read_bytes().split(b'\0')
        if arguments.pop() != b'':
            raise ValueError(f'Incomplete HGT plot arguments for {family}')
        # R publishes only in this worker's scratch. The core records each
        # family's provenance after its receipt and both outputs are available.
        jobs.append(dict(id=family, cwd=str(directory), args=list(map(os.fsdecode, arguments)),
                         output=str(directory / 'batch.pdf'), check_ggimage=False))
    plan = directories[0] / 'batch.json'
    plan.write_text(json.dumps(jobs))
    result = subprocess.run(['Rscript', str(Path(__file__).with_name('tree_plot_batch.r')), str(plan)])
    report = json.loads(Path(str(plan) + '.results.json').read_bytes())
    rows = report['results']
    if (report.get('schema') != 'genegalleon-plot-batch-result-v1'
            or [(row['id'], row['output']) for row in rows] != [(job['id'], job['output']) for job in jobs]
            or result.returncode != int(any(row['exit_code'] != 0 for row in rows))):
        raise ValueError('Invalid HGT plot batch receipt')
    for directory, row in zip(directories, rows, strict=True):
        if row['exit_code'] == 0:
            output = directory / 'batch.pdf'
            if not output.is_file() or output.stat().st_size != row['size_bytes'] or not row['size_bytes']:
                raise ValueError(f'Incomplete HGT plot for {row["id"]}')
            output.rename(directory / 'stat_branch2tree_plot.pdf')
        else:
            print(f'HGT plot failed for {row["id"]}: {row.get("detail", row["exit_code"])}', file=sys.stderr)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directories', metavar='DIRECTORY', nargs='+', type=Path,
                        help='Scratch directory containing a plot request')
    render([directory.absolute() for directory in parser.parse_args().directories])
