#!/usr/bin/env python3

"""Merge per-host Lmod spider inventories into one Software Inventory.

Two steps:

  collect  run on each host: reduce `spider -o spider-json` output to a small
           JSON file named <arch>-<os>.json in scripts/inventory/
  build    (the default) run anywhere: read every scripts/inventory/*.json and write
             docs/sw_inventory/index.html            (all packages, cards)
             docs/sw_inventory/software/<pkg>.html   (one page per package)

Platform tags (CPU vendor, micro-architecture, OS) come from each module's
add_property() tags (cpu_type, micro_arch, host_os) when spider reports them,
otherwise from the inventory file name:

  zen4-ubuntu_24.04.json  ->  AMD / Zen4 / Ubuntu 24.04
  skylake-24.04.json      ->  Intel / Skylake / Ubuntu 24.04  (bare version = Ubuntu)

Usage:
  spider -o spider-json $MODULEPATH | merge_inventory.py collect zen4 ubuntu_24.04
  merge_inventory.py            # same as: merge_inventory.py build
"""

import argparse
import datetime
import glob
import hashlib
import html
import json
import os
import re
import shutil
import sys
import textwrap

__author__ = "John Dey"
__date__ = "Dec 2026"
__version__ = "2.0.0"

PERMALINK = '/sw_inventory/'
SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = os.path.dirname(SCRIPTS_DIR)
INVENTORY_DIR = os.path.join(SCRIPTS_DIR, 'inventory')
DOCS_DIR = os.path.join(BASE_DIR, 'docs', 'sw_inventory')
CSS_FILE = "sw_inventory.css"
CSS_PATH = os.path.join(DOCS_DIR, CSS_FILE)
CSS_LINK = os.path.join(PERMALINK, CSS_FILE)
FILTER_JS = os.path.join(DOCS_DIR, 'sw_filter.js')
PKG_DIR = os.path.join(DOCS_DIR, 'software')

# Legacy host/cluster labels -> micro-architecture. Add entries here when a
# host label is not itself an architecture name.
LABEL_ALIASES = {
    'canto': 'skylake',
}

# micro-architecture -> (display name, CPU vendor)
ARCHES = {
    'broadwell': ('Broadwell', 'Intel'),
    'haswell': ('Haswell', 'Intel'),
    'skylake': ('Skylake', 'Intel'),
    'cascadelake': ('Cascade Lake', 'Intel'),
    'icelake': ('Ice Lake', 'Intel'),
    'sapphirerapids': ('Sapphire Rapids', 'Intel'),
    'zen2': ('Zen2', 'AMD'),
    'zen3': ('Zen3', 'AMD'),
    'zen4': ('Zen4', 'AMD'),
    'zen5': ('Zen5', 'AMD'),
    'neoverse_v1': ('Neoverse V1', 'Arm'),
    'neoverse_v2': ('Neoverse V2', 'Arm'),
    'grace': ('Grace', 'Arm'),
}

OS_NAMES = {'ubuntu': 'Ubuntu', 'rocky': 'Rocky', 'rhel': 'RHEL', 'centos': 'CentOS'}


# --------------------------------------------------------------------------
# collect
# --------------------------------------------------------------------------

def clean_text(text):
    """Remove control characters but keep the line breaks and indentation of the
    easyconfig description; trailing spaces and runs of blank lines are trimmed."""
    if isinstance(text, bytes):
        text = text.decode(errors='replace')
    text = (text or '').replace('\r\n', '\n').replace('\r', '\n').expandtabs(4)
    text = re.sub(r'[\x00-\x09\x0B-\x1F\x7F]', ' ', text)
    lines = [line.rstrip() for line in textwrap.dedent(text).split('\n')]
    return re.sub(r'\n{3,}', '\n\n', '\n'.join(lines)).strip('\n')


BULLET = re.compile(r'[-*•] ')


def reflow(text):
    """Turn hard-wrapped easyconfig text back into paragraphs.

    Descriptions are wrapped at ~100 characters, the following lines often
    indented by one space (or two, or none). That shared indent is removed;
    then a line indented by at most one space continues the paragraph above
    it, while blank lines, bullets ("- item") and lines indented two or more
    spaces (commands) keep their own line.
    """
    def is_prose(line):
        return bool(line.strip()) and len(line) - len(line.lstrip(' ')) <= 1

    lines = (text or '').split('\n')
    rest = [line for line in lines[1:] if line.strip()]
    hang = min((len(line) - len(line.lstrip(' ')) for line in rest), default=0)
    lines = lines[:1] + [line[hang:] for line in lines[1:]]
    out = []
    for line in lines:
        if (out and is_prose(out[-1]) and is_prose(line)
                and not BULLET.match(line.lstrip(' '))):
            out[-1] = f'{out[-1]} {line.strip()}'
        else:
            out.append(line)
    return '\n'.join(out)


def one_line(text):
    """Collapse all white space, for search text and other single-line uses."""
    return re.sub(r'\s+', ' ', text or '').strip()


def card_text(text):
    """Card version of a description: line breaks kept, blank lines and indentation dropped."""
    return '\n'.join(re.sub(r'[ \t]+', ' ', line).strip()
                     for line in (text or '').split('\n') if line.strip())


def slim_spider(spider):
    """Reduce spider-json {name: {path: {...}}} to a list of module records."""
    records = []
    for name, paths in spider.items():
        for path, mod in paths.items():
            full_name = mod.get('fullName', '')
            version = mod.get('Version', full_name.split('/', 1)[-1])
            if mod.get('hidden') or version.startswith('.'):
                continue
            records.append({
                'name': name,
                'version': version,
                'fullName': full_name,
                'description': clean_text(mod.get('Description', '')),
                'url': mod.get('URL', ''),
                'props': {k: ','.join(sorted(v)) for k, v in (mod.get('propT') or {}).items()
                          if k in ('cpu_type', 'micro_arch', 'host_os')},
            })
    records.sort(key=lambda r: (r['name'].lower(), r['version']))
    return records


def cmd_collect(args):
    if args.spider_json == '-':
        spider = json.load(sys.stdin)
    else:
        with open(args.spider_json) as fh:
            spider = json.load(fh)
    records = slim_spider(spider)
    os.makedirs(INVENTORY_DIR, exist_ok=True)
    out = os.path.join(INVENTORY_DIR, f'{args.arch.lower()}-{args.os.lower()}.json')
    with open(out, 'w') as fh:
        json.dump({'arch': args.arch, 'os': args.os,
                   'collected': datetime.date.today().isoformat(),
                   'modules': records}, fh, indent=1)
    print(f'Wrote {len(records)} modules to {out}')


# --------------------------------------------------------------------------
# build
# --------------------------------------------------------------------------

def platform_from_filename(path):
    """'zen4-ubuntu_24.04.json' -> dict(arch, arch_name, vendor, os, key)."""
    stem = os.path.basename(path)[:-len('.json')]
    label, _, os_part = stem.partition('-')
    arch = LABEL_ALIASES.get(label.lower(), label.lower())
    arch_name, vendor = ARCHES.get(arch, (label, 'Other'))
    if arch not in ARCHES:
        print(f'warning: {stem}: unknown arch "{label}"; add it to ARCHES '
              f'or LABEL_ALIASES in {os.path.basename(__file__)}', file=sys.stderr)
    os_id, _, os_ver = os_part.rpartition('_')
    os_id = os_id or 'ubuntu'        # legacy names carry only VERSION_ID
    os_name = f'{OS_NAMES.get(os_id.lower(), os_id)} {os_ver}'.strip()
    return {'arch': arch, 'arch_name': arch_name, 'vendor': vendor,
            'os': os_name, 'key': f'{arch_name} · {os_name}'}


def platform_from_props(props, fallback):
    """Platform from a module's Lmod properties; missing fields use fallback."""
    if not props.get('micro_arch') and not props.get('host_os'):
        return fallback
    arch = props.get('micro_arch', '').lower() or fallback['arch']
    arch_name, vendor = ARCHES.get(arch, (props.get('micro_arch') or fallback['arch_name'],
                                          props.get('cpu_type') or fallback['vendor']))
    os_name = props.get('host_os', '').replace('_', ' ') or fallback['os']
    return {'arch': arch, 'arch_name': arch_name, 'vendor': vendor,
            'os': os_name, 'key': f'{arch_name} · {os_name}'}


def load_host(path):
    """Read a collected file, or a raw spider-json dump, for one host."""
    with open(path) as fh:
        data = json.load(fh)
    if isinstance(data, dict) and 'modules' in data:
        return data['modules']
    return slim_spider(data)


def version_key(version):
    """Sort key: numeric parts compare as numbers, text parts as text."""
    key = []
    for tok in re.findall(r'\d+|[A-Za-z]+', version):
        key.append((1, int(tok), '') if tok.isdigit() else (0, 0, tok.lower()))
    return key


def merge(files):
    """Return {name: {'versions': {version: {...}}, 'url', 'description'}}."""
    packages = {}
    platforms = {}
    for path in files:
        host_plat = platform_from_filename(path)
        for mod in load_host(path):
            plat = platform_from_props(mod.get('props') or {}, host_plat)
            platforms[plat['key']] = plat
            if '-2015' in mod['fullName']:
                continue
            pkg = packages.setdefault(mod['name'], {'versions': {}, 'url': '', 'description': ''})
            ver = pkg['versions'].setdefault(mod['version'], {
                'fullName': mod['fullName'], 'platforms': set()})
            ver['platforms'].add(plat['key'])
            # keep url/description of the newest version that has one
            newest = max(pkg['versions'], key=version_key)
            if mod['version'] == newest or not pkg['description']:
                pkg['description'] = reflow(mod['description']) or pkg['description']
                pkg['url'] = mod['url'] or pkg['url']
    return packages, platforms


def esc(text):
    """HTML-escape, and hide Liquid delimiters from Jekyll."""
    return html.escape(text or '').replace('{', '&#123;').replace('}', '&#125;')


def slugify(name, used):
    slug = re.sub(r'[^a-z0-9._+-]+', '-', name.lower()).strip('-') or 'pkg'
    base, n = slug, 2
    while slug in used:            # 'R' vs 'r' on case-insensitive disks
        slug, n = f'{base}-{n}', n + 1
    used.add(slug)
    return slug


def short_description(text, limit=280):
    if len(text) <= limit:
        return text
    cut = re.split(r'\s(?=\S*$)', text[:limit])[0]
    return cut + '…'


def plat_sort_key(plat):
    return (plat['vendor'], plat['arch_name'], plat['os'])



def badge(plat, extra=''):
    return (f'<span class="sw-badge sw-{plat["vendor"].lower()}"{extra}>'
            f'{esc(plat["arch_name"])}<small>{esc(plat["os"])}</small></span>')


def css_version(filename: str) -> str:
    """Return the first 8 hex characters of the file's SHA-1 digest."""
    with open(filename, "rb") as css_file:
        return hashlib.sha1(css_file.read()).hexdigest()[:8]


CSS_VERSION = css_version(CSS_PATH)

# ?v= changes only when CSS does, so browsers refetch it after a style change
STYLE = ('<link rel="stylesheet" href="{{ \'' + CSS_LINK + '\' | relative_url }}'
         f'?v={CSS_VERSION}">')

def front_matter(title, permalink, extra=''):
    return ('---\n'
            f'title: "{title}"\n'
            'layout: single\n'
            f'permalink: {permalink}\n'
            'classes: wide\n'
            'sidebar:\n'
            '  nav: "docs"\n'
            f'{extra}'
            '---\n')


def write_index(packages, slugs, platforms, today):
    all_plats = sorted(platforms.values(), key=plat_sort_key)
    n_versions = sum(len(p['versions']) for p in packages.values())
    arches = sorted({(p['vendor'], p['arch'], p['arch_name']) for p in all_plats})
    out = [front_matter('Software Inventory', PERMALINK, f'created: {today}\n'), STYLE]
    out.append(f'<p>{len(packages)} packages ({n_versions} module versions) built with '
               f'EasyBuild, across {len(all_plats)} platforms. Updated {today}.</p>')
    out.append('<div class="sw-toolbar"><input id="sw-q" type="search" '
               'placeholder="Filter software…" aria-label="Filter software"></div>')
    out.append('<div class="sw-chips" aria-label="Filter by CPU architecture">')
    for vendor, arch, name in arches:
        out.append(f'<button type="button" class="sw-chip" aria-pressed="false" '
                   f'data-arch="{esc(arch)}">{esc(vendor)} {esc(name)}</button>')
    out.append('</div><div id="sw-count" class="sw-count"></div><div class="sw-grid">')

    for name in sorted(packages, key=str.lower):
        pkg = packages[name]
        versions = sorted(pkg['versions'], key=version_key, reverse=True)
        plat_keys = set().union(*(v['platforms'] for v in pkg['versions'].values()))
        plats = sorted((platforms[k] for k in plat_keys), key=plat_sort_key)
        arch_tags = ' '.join(sorted({p['arch'] for p in plats}))
        search = esc(one_line(f'{name} {pkg["description"]}').lower())
        out.append(f'<div class="sw-card" data-arch="{esc(arch_tags)}" data-search="{search}">')
        out.append(f'<h3><a href="software/{slugs[name]}/">{esc(name)}</a>'
                   f'<a class="sw-more" href="software/{slugs[name]}/">(more details)</a></h3>')
        if pkg['url'] and pkg['url'] != 'none':
            out.append(f'<a class="sw-url" href="{esc(pkg["url"])}">{esc(pkg["url"])}</a>')
        out.append(f'<p>{esc(short_description(card_text(pkg["description"])))}</p>')
        out.append(f'<div class="sw-meta">Latest: <code>{esc(versions[0])}</code> · '
                   f'{len(versions)} version{"s" if len(versions) != 1 else ""}</div>')
        out.append('<div class="sw-badges">' + ''.join(badge(p) for p in plats) + '</div></div>')

    out.append('</div>')
    out.append('<script src="sw_filter.js" defer></script>')
    with open(os.path.join(DOCS_DIR, 'index.html'), 'w') as fh:
        fh.write('\n'.join(out) + '\n')


def write_package(name, pkg, slug, platforms):
    """ write the LMOD package page One page per LMOD package name """
    # No date in the page itself: it only changes when its own versions change,
    # so a rebuild that adds one module touches only that package's page.
    versions = sorted(pkg['versions'], key=version_key, reverse=True)
    out = [front_matter(name.replace('"', ''), f'{PERMALINK}software/{slug}/'), STYLE]
    out.append('<p><a href="../../">← All software</a></p>')
    if pkg['url'] and pkg['url'] != 'none':
        out.append(f'<p>Homepage: <a href="{esc(pkg["url"])}">{esc(pkg["url"])}</a></p>')
    out.append(f'<p class="sw-desc">{esc(pkg["description"])}</p>')
    out.append('<h2>Available versions</h2>')
    out.append('<table class="sw-table"><thead><tr><th>Version</th><th>Module Name</th>'
               '<th>Platforms</th></tr></thead><tbody>')
    for ver in versions:
        info = pkg['versions'][ver]
        plats = sorted((platforms[k] for k in info['platforms']), key=plat_sort_key)
        out.append(f'<tr><td>{esc(ver)}</td><td><code>{esc(info["fullName"])}</code></td>'
                   f'<td><div class="sw-badges">{"".join(badge(p) for p in plats)}</div></td></tr>')
    out.append('</tbody></table>')
    # Jekyll fills this in from the one shared date file written by cmd_build
    with open(os.path.join(PKG_DIR, f'{slug}.html'), 'w') as fh:
        fh.write('\n'.join(out) + '\n')


def cmd_build(args):
    global DOCS_DIR, PKG_DIR
    DOCS_DIR = args.docs_dir
    PKG_DIR = os.path.join(DOCS_DIR, 'software')
    files = sorted(glob.glob(os.path.join(args.inventory_dir, '*.json')))
    if not files:
        sys.exit(f'No inventory files in {args.inventory_dir}')
    packages, platforms = merge(files)
    today = datetime.date.today().isoformat()

    shutil.rmtree(PKG_DIR, ignore_errors=True)   # drop pages of removed packages
    os.makedirs(PKG_DIR)
    used = set()
    slugs = {name: slugify(name, used) for name in sorted(packages, key=str.lower)}
    for name, pkg in packages.items():
        write_package(name, pkg, slugs[name], platforms)
    write_index(packages, slugs, platforms, today)
    # the single shared date, read by every package page as site.data.sw_inventory
    data_dir = os.path.join(os.path.dirname(os.path.abspath(DOCS_DIR)), '_data')
    os.makedirs(data_dir, exist_ok=True)
    with open(os.path.join(data_dir, 'sw_inventory.yml'), 'w') as fh:
        fh.write(f'updated: {today}\n')
    print(f'{len(files)} hosts, {len(packages)} packages -> {DOCS_DIR}')


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest='cmd')
    p = sub.add_parser('collect', help='slim one host\'s spider-json into scripts/inventory/')
    p.add_argument('arch', help='micro-architecture or host label, e.g. zen4')
    p.add_argument('os', help='OS id and version, e.g. ubuntu_24.04')
    p.add_argument('spider_json', nargs='?', default='-', help='spider-json file (default stdin)')
    p.set_defaults(func=cmd_collect)
    p = sub.add_parser('build', help='[default] merge all hosts and write the HTML pages')
    p.add_argument('--inventory-dir', default=INVENTORY_DIR)
    p.add_argument('--docs-dir', default=DOCS_DIR, help='output dir (default docs/sw_inventory)')
    p.set_defaults(func=cmd_build)
    args = parser.parse_args()
    if args.cmd is None:            # no command: merge everything in scripts/inventory/
        args = parser.parse_args(['build'])
    args.func(args)


if __name__ == '__main__':
    main()
