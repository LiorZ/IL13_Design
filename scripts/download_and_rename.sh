#!/bin/bash
# Download BoltzGen designs from an instance and rename with batch prefix
# Usage: bash scripts/download_and_rename.sh <host> <port> <batch_prefix>
# Example: bash scripts/download_and_rename.sh 81.183.231.113 41904 batch3

set -euo pipefail

HOST="$1"
PORT="$2"
BATCH_PREFIX="$3"
SSH_OPTS="-i ~/.ssh/id_vastai -o StrictHostKeyChecking=no -o UserKnownHostsFile=/dev/null -o ConnectTimeout=30"
LOCAL_DIR="/Users/lior/Projects/exp2_length_80_20260225/Length_80/intermediate_designs"

echo "=== Downloading from $HOST:$PORT with prefix ${BATCH_PREFIX}_ ==="

# Step 1: Tar on the remote instance
echo "Step 1: Creating tar.gz on remote..."
ssh $SSH_OPTS -p "$PORT" "root@$HOST" \
  'cd /workspace/output && tar czf /workspace/designs.tar.gz intermediate_designs/'

# Step 2: Download the tar
echo "Step 2: Downloading tar.gz..."
scp $SSH_OPTS -P "$PORT" "root@$HOST:/workspace/designs.tar.gz" "/tmp/${BATCH_PREFIX}_designs.tar.gz"

FILESIZE=$(ls -lh "/tmp/${BATCH_PREFIX}_designs.tar.gz" | awk '{print $5}')
echo "Downloaded: /tmp/${BATCH_PREFIX}_designs.tar.gz ($FILESIZE)"

# Step 3: Extract to temp dir and rename with prefix
echo "Step 3: Extracting and renaming with prefix ${BATCH_PREFIX}_..."
TMPDIR=$(mktemp -d)
tar xzf "/tmp/${BATCH_PREFIX}_designs.tar.gz" -C "$TMPDIR"

COUNT=0
for f in "$TMPDIR"/intermediate_designs/*.cif; do
  BASENAME=$(basename "$f")
  cp "$f" "$LOCAL_DIR/${BATCH_PREFIX}_${BASENAME}"
  COUNT=$((COUNT + 1))
done

echo "Step 4: Cleanup temp dir..."
rm -rf "$TMPDIR"

echo "=== Done: $COUNT files copied to $LOCAL_DIR with prefix ${BATCH_PREFIX}_ ==="
