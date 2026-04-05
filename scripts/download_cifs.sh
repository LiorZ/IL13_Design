#!/bin/bash
# Download BoltzGen CIF designs from an instance (excludes .npz files)
# Usage: bash scripts/download_cifs.sh <host> <port> <batch_prefix>
# Example: bash scripts/download_cifs.sh 81.183.231.113 41904 batch3

set -euo pipefail

HOST="$1"
PORT="$2"
BATCH_PREFIX="$3"
SSH_OPTS="-i ~/.ssh/id_vastai -o StrictHostKeyChecking=no -o UserKnownHostsFile=/dev/null -o ConnectTimeout=30"
LOCAL_DIR="/Users/lior/Projects/exp2_length_80_20260225/Length_80/intermediate_designs"
TMP_TAR="/tmp/${BATCH_PREFIX}_designs.tar.gz"

echo "=== Downloading CIFs from $HOST:$PORT with prefix ${BATCH_PREFIX}_ ==="

# Step 1: Count CIFs on remote
echo "Step 1: Counting CIFs..."
REMOTE_COUNT=$(ssh $SSH_OPTS -p "$PORT" "root@$HOST" \
  'ls /workspace/output/intermediate_designs/*.cif 2>/dev/null | wc -l')
echo "  Remote CIF count: $REMOTE_COUNT"

# Step 2: Tar only CIF files on remote (skip .npz)
echo "Step 2: Creating tar.gz (CIFs only)..."
ssh $SSH_OPTS -p "$PORT" "root@$HOST" \
  'cd /workspace/output/intermediate_designs && tar czf /workspace/designs_cif.tar.gz *.cif'

# Step 3: Download
echo "Step 3: Downloading..."
scp $SSH_OPTS -P "$PORT" "root@$HOST:/workspace/designs_cif.tar.gz" "$TMP_TAR"
FILESIZE=$(ls -lh "$TMP_TAR" | awk '{print $5}')
echo "  Downloaded: $TMP_TAR ($FILESIZE)"

# Step 4: Extract and rename with prefix
echo "Step 4: Extracting with prefix ${BATCH_PREFIX}_..."
TMPDIR=$(mktemp -d)
tar xzf "$TMP_TAR" -C "$TMPDIR"

COUNT=0
for f in "$TMPDIR"/*.cif; do
  BASENAME=$(basename "$f")
  cp "$f" "$LOCAL_DIR/${BATCH_PREFIX}_${BASENAME}"
  COUNT=$((COUNT + 1))
done

# Step 5: Cleanup
rm -rf "$TMPDIR"
echo "=== Done: $COUNT CIF files copied to $LOCAL_DIR with prefix ${BATCH_PREFIX}_ ==="
