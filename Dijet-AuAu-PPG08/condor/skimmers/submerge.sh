#!/bin/bash
myhome=$(pwd)
input_path=$1
# get all subdirectories in the input path
subdirs=$(find "$input_path" -mindepth 1 -maxdepth 1 -type d)
logdir="$myhome/logs"
rm -rf "$logdir/*"
> condorargs.list
for subdir in $subdirs; do
    echo "${myhome}/$subdir" >> condorargs.list
done
condor_submit merger.job
 