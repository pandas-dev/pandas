#!/bin/bash
# Delete the machine of this run, also when the run failed or was cancelled.
set -euo pipefail

: "${AZURE_RESOURCE_GROUP:?}" "${RUN_NAME:?}"
# shellcheck source=login.sh
source "$(dirname "$(readlink -f "$0")")/login.sh"
azure_login

name="bench-$RUN_NAME"
# If the run was cancelled early, Azure may still be creating the machine.
az deployment group cancel --resource-group "$AZURE_RESOURCE_GROUP" --name "$name" \
    2>/dev/null || true
found=$(az vm list --resource-group "$AZURE_RESOURCE_GROUP" \
    --query "[?name=='$name'].name" --output tsv)
if [ -n "$found" ]; then
    az vm delete --resource-group "$AZURE_RESOURCE_GROUP" --name "$name" --yes
    echo "Deleted $name"
fi
