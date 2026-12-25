#!/bin/bash
# Connect this runner to the repository. The token is typed in, so that it does not end up in
# the shell history, the image or a log.
set -euo pipefail

if [ -f .runner ]; then
    echo "This runner is already registered."
    exit 0
fi
read -rsp "Registration token: " token
echo
./config.sh --unattended \
    --url https://github.com/kdoble48/moris \
    --name "${RUNNER_NAME:-moris-docker}" \
    --token "$token"
