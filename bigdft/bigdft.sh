#!/bin/bash
ORIGIN=$(dirname $(readlink -f $0))
source $ORIGIN/bigdftvars.sh
$BIGDFT_ROOT/bigdft $@

