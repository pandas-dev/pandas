// Everything the benchmarks need to exist before the first run.
//
// Deploy it once into its own resource group: see README.md. Nothing here costs
// money while no benchmark is running, apart from cents of storage.

@description('GitHub repositories that may start benchmarks, as owner/name.')
param repositories string[]

@description('Where to send a warning when the budget is nearly used.')
param alertEmails string[]

@description('Monthly budget in the currency of the subscription.')
param monthlyBudget int = 500

@description('First day of the current month. Budgets have to start on one.')
param budgetStart string = utcNow('yyyy-MM-01')

param location string = resourceGroup().location

// Who the workflow signs in as. It has no password: Azure trusts tokens that
// GitHub issues to jobs in the azure-benchmarks environment of these repositories.
resource starter 'Microsoft.ManagedIdentity/userAssignedIdentities@2024-11-30' = {
  name: 'benchmark-starter'
  location: location
}

@batchSize(1)
resource trust 'Microsoft.ManagedIdentity/userAssignedIdentities/federatedIdentityCredentials@2024-11-30' = [
  for repository in repositories: {
    parent: starter
    name: replace(repository, '/', '-')
    properties: {
      issuer: 'https://token.actions.githubusercontent.com'
      subject: 'repo:${repository}:environment:azure-benchmarks'
      audiences: ['api://AzureADTokenExchange']
    }
  }
]

// The benchmark machine can reach the internet to download packages, and
// nothing can connect to it.
resource closed 'Microsoft.Network/networkSecurityGroups@2026-05-01' = {
  name: 'benchmark-closed'
  location: location
  properties: {
    securityRules: [
      {
        name: 'no-incoming'
        properties: {
          priority: 100
          direction: 'Inbound'
          access: 'Deny'
          protocol: '*'
          sourceAddressPrefix: '*'
          sourcePortRange: '*'
          destinationAddressPrefix: '*'
          destinationPortRange: '*'
        }
      }
    ]
  }
}

resource network 'Microsoft.Network/virtualNetworks@2026-05-01' = {
  name: 'benchmark-network'
  location: location
  properties: {
    addressSpace: { addressPrefixes: ['10.0.0.0/24'] }
    subnets: [
      {
        name: 'machines'
        properties: {
          addressPrefix: '10.0.0.0/24'
          networkSecurityGroup: { id: closed.id }
        }
      }
    ]
  }
}

resource storage 'Microsoft.Storage/storageAccounts@2026-09-01' = {
  name: 'bench${uniqueString(resourceGroup().id)}'
  location: location
  kind: 'StorageV2'
  sku: { name: 'Standard_LRS' }
  properties: {
    allowBlobPublicAccess: false
    allowSharedKeyAccess: false
    minimumTlsVersion: 'TLS1_2'
    supportsHttpsTrafficOnly: true
  }

  resource blobs 'blobServices' = {
    name: 'default'

    resource results 'containers' = {
      name: 'results'
    }
  }

  // GitHub keeps the results. These copies only carry them off the machine.
  resource cleanup 'managementPolicies' = {
    name: 'default'
    properties: {
      policy: {
        rules: [
          {
            name: 'delete-old-results'
            type: 'Lifecycle'
            definition: {
              filters: { blobTypes: ['blockBlob'] }
              actions: { baseBlob: { delete: { daysAfterCreationGreaterThan: 7 } } }
            }
          }
        ]
      }
    }
  }
}

// What the workflow may do, and only in this resource group: create and delete machines
// with their network cards and addresses, and read the results. The names are Azure's:
// a "contributor" here is not a person who contributes to pandas.
//
// Not the plain Contributor role, which could also let other repositories sign in.
var roles = {
  virtualMachineContributor: '9980e02c-c2be-4d73-94e8-173b1dc7cf3c'
  networkContributor: '4d97b98b-1d4f-4787-a291-c67834d212e7'
  storageBlobDataContributor: 'ba92f5b4-2d11-453d-a403-e96b0029c9fe'
}

resource access 'Microsoft.Authorization/roleAssignments@2022-04-01' = [
  for role in items(roles): {
    name: guid(resourceGroup().id, starter.id, role.value)
    properties: {
      principalId: starter.properties.principalId
      principalType: 'ServicePrincipal'
      roleDefinitionId: subscriptionResourceId('Microsoft.Authorization/roleDefinitions', role.value)
    }
  }
]

// A budget sends mail. It does not stop anything.
resource budget 'Microsoft.Consumption/budgets@2026-06-01' = {
  name: 'pull-request-benchmarks'
  properties: {
    category: 'Cost'
    amount: monthlyBudget
    timeGrain: 'Monthly'
    timePeriod: { startDate: budgetStart }
    notifications: {
      half: {
        enabled: true
        operator: 'GreaterThan'
        threshold: 50
        contactEmails: alertEmails
      }
      nearlyAll: {
        enabled: true
        operator: 'GreaterThan'
        threshold: 90
        contactEmails: alertEmails
      }
    }
  }
}

// Save these as variables of the azure-benchmarks environment on GitHub.
output AZURE_CLIENT_ID string = starter.properties.clientId
output AZURE_TENANT_ID string = tenant().tenantId
output AZURE_SUBSCRIPTION_ID string = subscription().subscriptionId
output AZURE_RESOURCE_GROUP string = resourceGroup().name
output AZURE_STORAGE_ACCOUNT string = storage.name
