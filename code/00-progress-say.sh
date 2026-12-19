#!/bin/bash
# Spoken progress update for the v2 full run (04 trim-align-dedup, 05 extract).
# Runs on the Mac: asks klone over ssh, then speaks with `say` and shows a notification.
#   bash code/00-progress-say.sh            # one update
#   bash code/00-progress-say.sh --every 60 # every 60 minutes until Ctrl-C (or until everything is done)
# Needs an open klone session (the ssh to klone reuses it); without one it says so.
# VOICE=Samantha bash code/00-progress-say.sh to pick another voice (`say -v ?` lists them).

KLONE=${KLONE:-klone.hyak.uw.edu}
DIR=${DIR:-/gscratch/scrubbed/sr320/project-ssal-ipn}
every=0; [ "$1" = --every ] && every=${2:?minutes}

TO=$(command -v timeout >/dev/null && echo "timeout 120")
remote() {
  $TO ssh -o BatchMode=yes -o ConnectTimeout=20 "$KLONE" "DIR=$DIR bash -s" <<'EOF'
cd "$DIR/v2" || exit 1
libs=$(for g in G1 G2 G6; do for h in 1 2 3 4 5 6; do echo ${g}_HK$h; done; done)
aln_done=0 ext_done=0 chunks=0 chunks_total=0
for s in $libs; do
  if [ -f dedup/$s.done ]; then aln_done=$((aln_done+1))
  elif [ -d trim/chunks-$s ]; then
    t=$(ls trim/chunks-$s | grep -c '_1\.chunk'); a=$(ls bismark/$s.*chunk??.done 2>/dev/null | wc -l)
    chunks=$((chunks+a)); chunks_total=$((chunks_total+t))
  fi
  [ -f methylation/$s.done ] && ext_done=$((ext_done+1))
done
q() { squeue -u $USER -h -r -n "$1" -t "$2" | wc -l; }
restarts=0
for j in $(squeue -u $USER -h -r -n 04-trim-align,05-extract -o %i); do
  r=$(scontrol show job "$j" 2>/dev/null | grep -o 'Restarts=[0-9]*' | cut -d= -f2); restarts=$((restarts+${r:-0}))
done
failed=$(sacct -u $USER -X -n -S now-3days --name=04-trim-align,05-extract -s F,TO,OOM,NF,CA -o JobID | wc -l)
free=$(df -h /gscratch/scrubbed | awk 'NR==2{print $4}')
echo "$aln_done $(q 04-trim-align R) $(q 04-trim-align PD) $chunks $chunks_total $ext_done $(q 05-extract R) $(q 05-extract PD) $restarts $failed $free"
EOF
}

say_update() {
  local now msg
  now=$(date "+%-I:%M %p")
  if ! read -r ad ar ap ch ct ed er ep rs fl free < <(remote) || [ -z "$fl" ]; then
    msg="Salmon run update, $now. I can't reach klone. Open a klone session in the terminal and I'll try again."
  else
    msg="Salmon run update, $now. Alignment: $ad of 18 libraries finished"
    [ "$ar" -gt 0 ] && msg+=", $ar running"
    [ "$ct" -gt 0 ] && msg+=", with $ch of $ct chunks aligned among them"
    [ "$ap" -gt 0 ] && msg+=", $ap waiting"
    msg+=". Extraction: $ed of 18 finished"
    [ "$er" -gt 0 ] && msg+=", $er running"
    msg+=". "
    [ "$rs" = 1 ] && msg+="1 requeue so far on running tasks. "
    [ "$rs" -gt 1 ] && msg+="$rs requeues so far on running tasks. "
    [ "$fl" -gt 0 ] && msg+="Warning: $fl tasks failed or were cancelled. "
    msg+="Scratch has ${free/T/ terabytes} free."
    [ "$ed" -ge 18 ] && msg+=" All 18 libraries are aligned and extracted." && done=1
  fi
  echo "[$(date "+%F %T")] $msg"
  osascript -e "display notification \"${msg//\"/}\" with title \"project-ssal-ipn\"" 2>/dev/null
  say ${VOICE:+-v "$VOICE"} "$msg"
}

done=0
say_update
while [ "$every" -gt 0 ] && [ "$done" = 0 ]; do
  sleep $((every * 60))
  say_update
done
