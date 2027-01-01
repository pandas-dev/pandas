// One machine for one benchmark run. Deleting it deletes its disk, network card
// and address too.
//
// It runs pull request code, so it gets no Azure identity.

param name string
param size string

@description('Start-up script, base64 encoded.')
@secure()
param script string

@description('A key that is thrown away. Azure needs one, and no one can connect.')
param publicKey string

param location string = resourceGroup().location

resource subnet 'Microsoft.Network/virtualNetworks/subnets@2026-05-01' existing = {
  name: 'benchmark-network/machines'
}

resource machine 'Microsoft.Compute/virtualMachines@2026-04-01' = {
  name: name
  location: location
  tags: { purpose: 'pull-request-benchmark' }
  properties: {
    hardwareProfile: { vmSize: size }
    osProfile: {
      computerName: 'benchmark'
      #disable-next-line adminusername-should-not-be-literal
      adminUsername: 'unused'
      customData: script
      linuxConfiguration: {
        disablePasswordAuthentication: true
        ssh: {
          publicKeys: [
            { path: '/home/unused/.ssh/authorized_keys', keyData: publicKey }
          ]
        }
      }
    }
    storageProfile: {
      imageReference: {
        publisher: 'Canonical'
        offer: 'ubuntu-26_04-lts'
        sku: 'server'
        version: 'latest'
      }
      osDisk: {
        createOption: 'FromImage'
        deleteOption: 'Delete'
        diskSizeGB: 64
        managedDisk: { storageAccountType: 'Premium_LRS' }
      }
    }
    networkProfile: {
      networkApiVersion: '2022-11-01'
      networkInterfaceConfigurations: [
        {
          name: 'card'
          properties: {
            deleteOption: 'Delete'
            ipConfigurations: [
              {
                name: 'address'
                properties: {
                  subnet: { id: subnet.id }
                  publicIPAddressConfiguration: {
                    name: 'outgoing'
                    sku: { name: 'Standard' }
                    properties: {
                      deleteOption: 'Delete'
                      publicIPAllocationMethod: 'Static'
                    }
                  }
                }
              }
            ]
          }
        }
      ]
    }
  }
}
