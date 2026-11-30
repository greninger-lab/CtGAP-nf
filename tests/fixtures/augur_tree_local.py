#!/usr/bin/env python3
"""Run the real local IQ-TREE 2 binary through the tested Augur CLI subset."""

import argparse
import shlex
import shutil
import subprocess
import sys

parser = argparse.ArgumentParser()
parser.add_argument('command')
parser.add_argument('--alignment', required=True)
parser.add_argument('--output', required=True)
parser.add_argument('--override-default-args', action='store_true')
parser.add_argument('--tree-builder-args', required=True)
parser.add_argument('--nthreads', required=True)
args = parser.parse_args()
result = subprocess.run(['iqtree2', '--threads-max', args.nthreads,
                         '-s', args.alignment, '-m', 'GTR'] + shlex.split(args.tree_builder_args))
if result.returncode == 0:
    shutil.copyfile(f'{args.alignment}.treefile', args.output)
sys.exit(result.returncode)
