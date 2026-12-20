#!/bin/bash
# Per-sample full-run envs (ticket 84). Memory from q85 full_common.env (pilot peaks + 50 %); times from the q84 mock rate.
set -euo pipefail
umask 027
S=/beegfs/scratch/ieo6129/scmseq/q84_restart/scripts
C=/beegfs/scratch/ieo6129/scmseq/q85_regen/scripts/full_common.env
cp $C $S/full_common.env
cat > $S/full_AML4.env <<EOF
source $S/full_common.env
export BLAZE_MIN=90 MM2_MIN=60   # 53.1M reads; mock BLAZE <= 16.5 s / 250k reads -> ~58 min; mock MM2 peak 12.5 GB
EOF
cat > $S/full_AML5.env <<EOF
source $S/full_common.env
export BLAZE_MIN=30 MM2_MIN=30   # 17.0M reads -> ~19 min BLAZE
EOF
cat > $S/full_sAML1.env <<EOF
source $S/full_common.env
export BLAZE_MIN=70 MM2_MIN=60   # 41.4M reads -> ~45 min BLAZE; mock MM2 peak 16.5 GB
EOF
grep -h export $S/full_common.env $S/full_*.env
