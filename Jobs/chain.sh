#!/bin/bash
# Chain of Slurm jobs for runs longer than the time limit (Documentation/RestartPlan.md).
#
# usage: Jobs/chain.sh N RESTARTDIR ENDDAYS jobscript [sbatch options --] [driver options]
#
# Submits N jobs of `jobscript`, each after the one before has finished successfully
# (--dependency=afterok). All jobs get the driver options
#   --RestartDir=RESTARTDIR --EndDays=ENDDAYS
# and the run should also set --RestartHours and a SimDays of at least ENDDAYS. A job continues
# from the newest restart in RESTARTDIR (--RestartRead) if there is one when it starts, writes a
# restart and stops before the end of its time limit (--RestartWallMargin) and ends the run at
# ENDDAYS; then it writes RESTARTDIR/finished and the remaining jobs of the chain stop at once.
# A chain that was cut can be continued by the same call.
#
# jobscript: an sbatch script that passes its arguments ("$@") to the driver.
set -e
if [ $# -lt 4 ]; then
  sed -n '2,16p' "$0"; exit 1
fi
N=$1; RDIR=$2; ENDDAYS=$3; SCRIPT=$4; shift 4
SB=()
if [[ " $* " == *" -- "* ]]; then
  while [ "$1" != "--" ]; do SB+=("$1"); shift; done
  shift
fi
mkdir -p "$RDIR"
rm -f "$RDIR/finished"
# copy of the job script: stop at once when the run has ended, else continue from the newest
# restart (the driver reads RESTARTDIR/latest)
W="$RDIR/chain_$(basename "$SCRIPT")"
awk -v rdir="$RDIR" '
  !done && !/^#/ {
    print "# inserted by Jobs/chain.sh"
    print "if [ -f " rdir "/finished ]; then echo \"chain: run finished\"; exit 0; fi"
    print "CHAINREAD=\"\"; [ -f " rdir "/latest ] && CHAINREAD=--RestartRead=" rdir
    print "set -- \"$@\" $CHAINREAD"
    done = 1
  }
  { print }' "$SCRIPT" > "$W"
DEP=()
for i in $(seq 1 "$N"); do
  ID=$(sbatch --parsable "${SB[@]}" "${DEP[@]}" "$W" --RestartDir="$RDIR" --EndDays="$ENDDAYS" "$@")
  echo "chain job $i: $ID"
  DEP=(--dependency=afterok:$ID)
done
