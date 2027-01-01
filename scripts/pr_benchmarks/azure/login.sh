# shellcheck shell=bash
# Sign in to Azure with a token that GitHub issues to this job.
#
# The sign-in lasts about an hour and cannot renew itself, so long jobs call
# this again. It returns an error if any step fails, also after || or if.
azure_login() {
    local token
    token=$(curl --fail --silent --show-error --retry 3 \
        --header "Authorization: bearer $ACTIONS_ID_TOKEN_REQUEST_TOKEN" \
        "$ACTIONS_ID_TOKEN_REQUEST_URL&audience=api://AzureADTokenExchange" |
        jq --exit-status --raw-output .value) || return
    echo "::add-mask::$token"
    az login --service-principal --username "$AZURE_CLIENT_ID" \
        --tenant "$AZURE_TENANT_ID" --federated-token "$token" --output none || return
    az account set --subscription "$AZURE_SUBSCRIPTION_ID"
}
