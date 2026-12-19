#!/bin/bash
# How often each of your queued or running tasks has been requeued (ckpt
# preemptions), to spot a library worth moving to a lab allocation.
# Run on a klone login node:
#   bash code/00-requeues.sh                 # all your jobs
#   bash code/00-requeues.sh 04-trim-align   # one job name
# Moving a task: README, "Moving a task off ckpt".
printf '%-14s %-15s %-9s %-11s %s\n' task name state runtime restarts
for j in $(squeue -u "$USER" -h -r -o %i ${1:+-n "$1"}); do
  scontrol show job "$j" | tr ' ' '\n' |
    awk -v j="$j" -F= '$1=="JobName"{n=$2} $1=="JobState"{s=$2} $1=="RunTime"{r=$2} $1=="Restarts"{x=$2}
      END{printf "%-14s %-15s %-9s %-11s %s\n", j, n, s, r, x}'
done
