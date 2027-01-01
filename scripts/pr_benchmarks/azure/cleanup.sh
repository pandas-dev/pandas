#!/bin/bash
# Delete benchmark machines that a cancelled or failed run left behind.
set -euo pipefail

: "${AZURE_RESOURCE_GROUP:?}"
# shellcheck source=login.sh
source "$(dirname "$(readlink -f "$0")")/login.sh"
azure_login

before=$(date --utc --date '-4 hours' +%Y-%m-%dT%H:%M:%S)
names=$(az vm list --resource-group "$AZURE_RESOURCE_GROUP" --output tsv --query \
    "[?tags.purpose=='pull-request-benchmark' && timeCreated<'$before'].name")
failed=0
for name in $names; do
    echo "::warning::Deleting $name, which was left running"
    # One that cannot be deleted must not keep the others running.
    az vm delete --resource-group "$AZURE_RESOURCE_GROUP" --name "$name" --yes || {
        echo "::error::Could not delete $name"
        failed=1
    }
done
exit "$failed"
