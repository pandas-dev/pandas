#!/bin/bash
# The start-up script of the benchmark machine. run.sh sets the variables.
#
# It runs pull request code, and the only thing it is trusted with is UPLOAD_URL,
# which can create one file. If a step fails, it still uploads the log, so that
# the job that waits for it can stop.
mkdir /work && cd /work || exit
export HOME=/root

{
    # Ubuntu updates itself in the background, which would disturb the timings.
    systemctl mask --now apt-daily.timer apt-daily-upgrade.timer \
        apt-daily.service apt-daily-upgrade.service unattended-upgrades.service

    git clone "https://github.com/$REPOSITORY" tools &&
        git -C tools checkout --detach "$TOOLS" &&
        timeout --kill-after=60 "${MINUTES}m" tools/scripts/pr_benchmarks/benchmark.sh
    echo "Ended with status $? (124 means that it ran out of time)"
} >log.txt 2>&1

python3 - <<'PYTHON'
import json
from pathlib import Path

path = Path("results.json")
results = json.loads(path.read_text()) if path.exists() else {}
results["log"] = Path("log.txt").read_text(errors="replace")[-200_000:]
Path("upload.json").write_text(json.dumps(results))
PYTHON
curl --fail --silent --show-error --retry 5 --header "x-ms-blob-type: BlockBlob" \
    --upload-file upload.json "$UPLOAD_URL"
