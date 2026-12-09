#!/bin/bash

# create_module_list.sh
#
# Collect this host's LMOD modules for the Software Inventory.
#
#   1. spider all modules -> scripts/inventory/<arch>-<os>.json
#   2. merge every host's file -> docs/sw_inventory/ (index + one page per package)
#
# The arch and OS come from host_config.sh (e.g. zen4-ubuntu_24.04.json).
# Pass a label to override the arch, e.g. a cluster name listed in
# LABEL_ALIASES in merge_inventory.py.

function usage {
   echo "usage: create_module_list.sh [label]"
   echo "   label defaults to this host's micro_arch from host_config.sh"
   exit 1
}

repo='easybuild-life-sciences'

if [[ ! -z "${PWD##*${repo}*}" ]]; then
    echo "Can not find github pages docs directory."
    echo "Run script from github repo: ${repo}"
    exit 1
fi

[[ $# -gt 1 || $1 == -h* ]] && usage

# remove the $repo from left everything else; add the $repo back
base_dir=${PWD%${repo}*}${repo}
scripts_dir=${base_dir}/scripts
OOD=/fh/working/_ADM/SciComp/ood/modules/

# Location of LMOD modules
spider=/app/lmod/lmod/libexec/spider
module_dir=/app/modules/all

# host_config.sh prints add_property("micro_arch", "Zen4") etc.
host_props=$(bash ${scripts_dir}/host_config.sh)
prop() { echo "$host_props" | sed -n "s/.*\"$1\", \"\(.*\)\").*/\1/p"; }
arch=${1:-$(prop micro_arch)}
host_os=$(prop host_os)
if [[ -z $arch || $host_os == unknown ]]; then
    echo "Could not detect arch/OS (got '$arch' / '$host_os'); pass a label."
    exit 1
fi
arch=${arch,,}          # Zen4 -> zen4
host_os=${host_os,,}    # Ubuntu_24.04 -> ubuntu_24.04
echo "Host: $arch $host_os"

echo Collecting Inventory from ${module_dir}
spider_json=$(mktemp)
$spider -o spider-json ${module_dir} > ${spider_json} || exit 1
[[ -d $OOD ]] && cp ${spider_json} ${OOD}${arch}.json

python3 ${scripts_dir}/merge_inventory.py collect ${arch} ${host_os} ${spider_json} || exit 1
rm -f ${spider_json}

echo Generating Software Inventory pages
python3 ${scripts_dir}/merge_inventory.py build

echo "Commit scripts/inventory/${arch}-${host_os}.json and docs/sw_inventory/"
