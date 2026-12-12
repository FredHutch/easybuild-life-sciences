#!/usr/bin/env python3

"""
Compare the module inventories of two hosts (a one-way diff).

Goal: for supporting multiple architectures, ensure that module lists match
      between hosts.

Lists the modules installed on <from> that are missing on <to>, finds an
easyconfig for each one, and prints a bash script of `eb` commands to build
them on <to>. Easyconfigs are looked up in:

  1. upstream EasyBuild: /app/software/EasyBuild/5.4.2/easybuild/easyconfigs
     (or $EBROOTEASYBUILD/easybuild/easyconfigs if an EasyBuild module is loaded)
  2. this repo: easyconfigs/  (both <x>/<file>.eb and <x>/<Name>/<file>.eb)

Modules with no easyconfig in either place are listed as comments.

Inputs are the per-host files in scripts/inventory/, written by
create_module_list.sh. A host is named by its file name without .json
(zen4-ubuntu_24.04), or just by arch (zen4) when only one OS matches.

usage: spiderDiff.py [--ec-path DIR] <from> <to> > build_missing.sh
"""

import argparse
import glob
import os
import sys

from merge_inventory import INVENTORY_DIR, load_host

__author__ = "John Dey"
__date__ = "Dec 2026"
__version__ = "2.0.0"

SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_EC_PATH = os.path.normpath(os.path.join(SCRIPTS_DIR, '..', 'easyconfigs'))
UPSTREAM_EC_PATH = '/app/software/EasyBuild/5.4.2/easybuild/easyconfigs'


def inventory_file(host):
    """'zen4' or 'zen4-ubuntu_24.04' -> path of the matching inventory file."""
    exact = os.path.join(INVENTORY_DIR, f'{host}.json')
    if os.path.isfile(exact):
        return exact
    matches = sorted(glob.glob(os.path.join(INVENTORY_DIR, f'{host}-*.json')))
    if len(matches) == 1:
        return matches[0]
    names = [os.path.basename(m)[:-len('.json')] for m in matches]
    if names:
        sys.exit(f'"{host}" matches several hosts, pick one: {", ".join(names)}')
    available = sorted(os.path.basename(m)[:-len('.json')]
                       for m in glob.glob(os.path.join(INVENTORY_DIR, '*.json')))
    sys.exit(f'No inventory for "{host}" in {INVENTORY_DIR}. Available: {", ".join(available)}')


def module_set(path):
    """Set of easyconfig file names (<name>-<version>.eb) for a host's modules."""
    return {f"{m['name']}-{m['version']}.eb" for m in load_host(path)}


def index_easyconfigs(top):
    """Map easyconfig file name -> full path, for every .eb file under top."""
    index = {}
    if not os.path.isdir(top):
        print(f'warning: easyconfig directory not found: {top}', file=sys.stderr)
        return index
    for dirpath, _, files in os.walk(top):
        for f in files:
            if f.endswith('.eb'):
                index.setdefault(f, os.path.join(dirpath, f))
    return index


def default_upstream():
    root = os.environ.get('EBROOTEASYBUILD')
    if root and os.path.isdir(os.path.join(root, 'easybuild', 'easyconfigs')):
        return os.path.join(root, 'easybuild', 'easyconfigs')
    return UPSTREAM_EC_PATH


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('source', metavar='from', help='host that has the modules, e.g. zen4')
    parser.add_argument('target', metavar='to', help='host to build them on, e.g. zen3')
    parser.add_argument('--ec-path', default=default_upstream(),
                        help='upstream easyconfigs directory (default: %(default)s)')
    args = parser.parse_args()

    src_file, dst_file = inventory_file(args.source), inventory_file(args.target)
    missing = sorted(module_set(src_file) - module_set(dst_file), key=str.lower)

    upstream = index_easyconfigs(args.ec_path)
    local = index_easyconfigs(REPO_EC_PATH)

    from_upstream, from_repo, not_found = [], [], []
    for ec in missing:
        if ec in upstream:
            from_upstream.append(ec)
        elif ec in local:
            from_repo.append(local[ec])
        else:
            not_found.append(ec)

    src, dst = (os.path.basename(f)[:-len('.json')] for f in (src_file, dst_file))
    print('#!/bin/bash\n')
    print(f'# Modules on {src} that are missing on {dst}: {len(missing)}')
    print(f'#   upstream EasyBuild ({args.ec_path}): {len(from_upstream)}')
    print(f'#   this repo ({REPO_EC_PATH}): {len(from_repo)}')
    print(f'#   no easyconfig found: {len(not_found)}\n')

    def build(target, label):
        print(f"echo 'Building: {label}'")
        print(f'eb {target} --robot >/dev/null 2>&1')
        print(f"if [[ $? == 0 ]]; then echo 'Good: {label}'; else echo 'Failed: {label}'; fi")

    if from_upstream:
        print('# --- upstream EasyBuild ---')
        for ec in from_upstream:
            build(ec, ec)
    if from_repo:
        print('\n# --- easybuild-life-sciences repo ---')
        for path in from_repo:
            build(path, os.path.basename(path))
    if not_found:
        print('\n# --- no easyconfig found; not built ---')
        for ec in not_found:
            print(f'# {ec}')
    print(f'{len(missing)} missing: {len(from_upstream)} upstream, {len(from_repo)} repo, '
          f'{len(not_found)} not found', file=sys.stderr)


if __name__ == '__main__':
    main()
