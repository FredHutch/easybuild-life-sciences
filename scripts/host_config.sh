#!/usr/bin/bash

# scripts/host_config.sh 
# usage: host_config.sh
#    write three add property statements to stdout
#    "cpu_type", "micro_arch", "host_os"
# The property values are added as a footer to the bottom of
# each LMOD modules created by EBcb

version_id=`grep VERSION_ID /etc/os-release`
case "$version_id" in
    *"18.04"*)
        os_version='Ubuntu_18.04'
        ;;
    *"24.04"*)
        os_version='Ubuntu_24.04'
        ;;
    *"26.04"*)
        os_version='Ubuntu_26.04'
        ;;
    *)
        os_version='unknown'
esac

# CPU this works from bare metal; Beware when using VMs
# This not comprehensive, and will not work everyplace
# AMD family 25 is Zen3 and Zen4, family 26 is Zen5
# AMD EPYC 9004 is Zen4 - EPYC 9005 is Zen5
# Xeon Gold 6146 is Skylake, and the Gold 6254 is Cascade Lake
# Intel E5 is Broadwell
cpu=`grep -m1 '^model name' /proc/cpuinfo`
cpu_family=`grep -m1 '^cpu family' /proc/cpuinfo`
avx512=`grep -m1 '^flags' /proc/cpuinfo | grep avx512`
if [[ $cpu == *"AMD EPYC"* ]]; then
    CPU_Model='AMD'
    if [[ $cpu == *"EPYC 7"* ]]; then
       CPU_Arch='Zen3'
    fi
    if [[ -n $avx512 && $cpu_family == *"25" ]] ; then
       CPU_Arch='Zen4'
    fi
    if [[ $cpu_family == *"26" ]]; then
       CPU_Arch='Zen5'
    fi
elif [[ $cpu == *" Intel"* ]]; then
    CPU_Model='Intel'
    [[ -z $avx512 ]] && CPU_Arch='Broadwell'
    [[ -n $avx512 ]] && CPU_Arch='Skylake'
fi

printf 'add_property("cpu_type", "%s")\n' $CPU_Model
printf 'add_property("micro_arch", "%s")\n' ${CPU_Arch}
printf 'add_property("host_os", "%s")\n' ${os_version}
