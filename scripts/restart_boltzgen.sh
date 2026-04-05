#!/bin/bash
# Clear BoltzGen output and restart for a new round
# Usage: bash scripts/restart_boltzgen.sh <host> <port> <num_designs>
# Example: bash scripts/restart_boltzgen.sh 81.183.231.113 41904 20000

set -euo pipefail

HOST="$1"
PORT="$2"
NUM_DESIGNS="${3:-20000}"
SSH_OPTS="-i ~/.ssh/id_vastai -o StrictHostKeyChecking=no -o UserKnownHostsFile=/dev/null -o ConnectTimeout=30"

echo "=== Restarting BoltzGen on $HOST:$PORT for $NUM_DESIGNS designs ==="

# Kill any running BoltzGen processes
echo "Step 1: Killing existing BoltzGen processes..."
ssh $SSH_OPTS -p "$PORT" "root@$HOST" 'pkill -f boltzgen || true'
sleep 5

# Clear old output
echo "Step 2: Clearing old output..."
ssh $SSH_OPTS -p "$PORT" "root@$HOST" 'rm -rf /workspace/output/intermediate_designs/* /workspace/output/lightning_logs /workspace/output/molecules_out_dir /workspace/boltzgen.log'

# Verify config files still present
echo "Step 3: Verifying config files..."
ssh $SSH_OPTS -p "$PORT" "root@$HOST" 'ls -la /workspace/design.yaml /workspace/4i77.cif'

# Start new round
echo "Step 4: Starting BoltzGen..."
ssh $SSH_OPTS -p "$PORT" "root@$HOST" \
  "nohup boltzgen run /workspace/design.yaml --output /workspace/output --protocol protein-anything --steps design --num_designs $NUM_DESIGNS > /workspace/boltzgen.log 2>&1 &"

sleep 10

# Verify it started
echo "Step 5: Verifying process..."
ssh $SSH_OPTS -p "$PORT" "root@$HOST" 'ps aux | grep boltzgen | grep -v grep | wc -l'

echo "=== BoltzGen restarted for $NUM_DESIGNS designs ==="
