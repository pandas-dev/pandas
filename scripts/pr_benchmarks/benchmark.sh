#!/bin/bash
# Build two versions of pandas, and time the benchmarks on both.
#
# This runs pull request code, so it belongs on the benchmark machine. It works in
# the current folder, where "tools" is a clone of pandas with these scripts, and
# writes results.json.
PS4='+ $(date +%T) '  # Show when each step starts
set -eux

scripts=tools/scripts/pr_benchmarks
python=.pixi/envs/asv/bin/python

build() {
    # Not the build-pandas task: that is an editable install, which checks for
    # changed files on every import and would add to the timings.
    (
        cd "$1"
        pixi run --environment asv python -m pip uninstall --yes pandas
        pixi run --environment asv python -m pip install . \
            --no-build-isolation --no-deps --no-cache-dir
    )
}

git clone --quiet "https://github.com/$REPOSITORY" clone
# The version number comes from the tags, which a fork may not have.
git -C clone fetch --quiet --tags https://github.com/pandas-dev/pandas
# The commit itself, because the author may have pushed again since.
git -C clone fetch --quiet origin "$HEAD"
git -C clone checkout --quiet --detach "$HEAD"
# asv refuses to start without this branch
git -C clone branch --force main "$BASE"
git -C clone worktree add --quiet --detach "$PWD/base" "$BASE"
git -C clone worktree add --quiet --detach "$PWD/head" "$HEAD"

# The version of pixi that the other workflows use
PIXI_VERSION=$(sed -n '/^  pixi-version:/,/default:/s/.*default: *//p' \
    tools/.github/actions/setup-pixi/action.yml)
export PIXI_VERSION PATH="$HOME/.pixi/bin:$PATH"
curl -fsSL https://pixi.sh/install.sh | bash
build base
build head

if [ -n "$PATTERN" ]; then
    which=(--pattern="$PATTERN")
else
    "head/$python" $scripts/changed_code.py --repo clone \
        --base "$BASE" --head "$HEAD" --out changed.json
    which=(--changed changed.json)
fi
"head/$python" $scripts/related.py --repo clone "${which[@]}" --out related.json
# Use the time that is left, less a few minutes to stop.
"head/$python" $scripts/measure.py --related related.json --bench-dir clone/asv_bench \
    --base "$BASE" --base-python "base/$python" \
    --head "$HEAD" --head-python "head/$python" \
    --minutes "$((MINUTES - SECONDS / 60 - 5))" --machine "$MACHINE" --out results.json
