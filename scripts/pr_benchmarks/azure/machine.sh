#!/bin/bash
# The start-up script of the benchmark machine. run.sh sets the variables.
#
# It runs pull request code, and the only thing it is trusted with is UPLOAD_URL,
# which can create one file. If a step fails, it still uploads the log, so that
# the job that waits for it can stop.
mkdir /work && cd /work || exit
export HOME=/root
# Give up on a download that stalls for a minute, instead of waiting for hours.
export GIT_HTTP_LOW_SPEED_LIMIT=1000 GIT_HTTP_LOW_SPEED_TIME=60

(
    PS4='+ $(date +%T) '  # Show when each step starts
    set -x
    # Ubuntu updates itself in the background, which would disturb the timings.
    systemctl mask --now apt-daily.timer apt-daily-upgrade.timer \
        apt-daily.service apt-daily-upgrade.service unattended-upgrades.service

    for _ in 1 2 3; do
        git clone "https://github.com/$REPOSITORY" tools && break
    done
    git -C tools checkout --quiet --detach "$TOOLS" &&
        timeout --kill-after=60 "${MINUTES}m" tools/scripts/pr_benchmarks/benchmark.sh
    echo "Ended with status $? (124 means that it ran out of time)"
) >log.txt 2>&1

# If this fails, for example because the clone did, send the end of the log alone.
python3 tools/scripts/pr_benchmarks/pack.py \
    --results results.json --log log.txt --out upload.json ||
    tail --bytes=250000 log.txt >upload.json
curl --fail --silent --show-error --retry 5 --header "x-ms-blob-type: BlockBlob" \
    --upload-file upload.json "$UPLOAD_URL"
