# Benchmarks on pull requests

A maintainer comments on a pull request, and gets a comparison of the pull request
with the commit it started from:

| Comment | Benchmarks |
| --- | --- |
| `/benchmark` | those that run the code the pull request changes |
| `/benchmark rolling.Methods` | those that match a pattern, or contain it |
| `/benchmark cancel` | none: it stops the runs of this pull request |

The command has to be the first line of the comment. Only maintainers, meaning people
with write access, can start or cancel a run. A run times at most 200 benchmarks,
counting each set of parameters as one, and stops after two and a half hours. Several
requests on one pull request run one after another.

## How it works

1. `.github/workflows/pr-benchmarks.yml` runs `check.py`, which checks who commented and
   fixes the two commits.
2. `azure/run.sh` starts an Azure machine and waits for one results file.
3. On the machine, `azure/machine.sh` runs `benchmark.sh` and uploads what it wrote.
   `benchmark.sh` builds both versions, `changed_code.py` and `related.py` pick the
   benchmarks, and `measure.py` times them. `pack.py` puts the results and the log into
   the one file that the machine can upload.
4. `azure/delete.sh` deletes the machine, and `report.py` turns the results into a
   comment.

**Picking benchmarks.** `changed_code.py` finds the functions that differ between the
two commits, in Python and Cython. `related.py` runs every benchmark and watches for
those functions. It keeps the benchmarks that spend the largest share of their time in
them. The benchmarks that fail in changed code come first. What it cannot see:

- code compiled by Numba
- constants and class attributes that another Python file uses, if only their value
  changes
- statements at the top level of a Python file other than imports and assignments, such
  as a changed default in `cf.register_option(...)`
- the time to import pandas, which `/benchmark package.TimeImport` measures
- options in the build files, and the templates of `Styler`
- some combinations of parameters, for the few benchmarks that have more than 200. Each
  value is still tried.
- calls from Cython to a changed `def` function, if its name also appears in Python
  code. It counts only the calls from Python. The comment names these functions.
- objects that Cython code creates, if only a constructor in Cython changes
- changed Cython operators and properties, for which every benchmark that uses the
  module counts as related, after all others

Some changes cannot be traced to single functions. A changed C file counts for all
functions that its header declares, and a changed Cython template for all functions
in it, so these pick more benchmarks than needed.

**Comparing.** The two versions take turns after every ten benchmarks, and this is done
four times for all benchmarks. A cloud machine can get several percent faster or slower
within minutes, and this keeps that out of the comparison. A benchmark is reported only
if at least three runs worked in both, the middle values are more than 10% apart and
every run of one version is slower than every run of the other. If they are 5 to 10%
apart, it is listed as a possible small change, because noise can look like that too:
in a run of 200 unrelated timings, 2 did. Smaller changes are missed. The full timings, and why each benchmark was chosen, are in the
artifact of the workflow run.

## Security

Pull request code runs on the Azure machine and nowhere else. The machine has no Azure
identity, accepts no connections, and can create one results file. The jobs that hold
credentials never check out the pull request, and `report.py` treats the results as
untrusted. Keep it that way when changing these files.

## Set up

You need the Azure CLI, and the Owner role on the subscription. Some subscriptions
cannot use the machine in every region. This lists the regions where yours can:

```sh
az login
az account set --subscription "<subscription>"
az vm list-skus --size Standard_F8as_v7 --output table
```

Create everything in one of them:

```sh
az group create --name pandas-benchmarks --location westus3
az deployment group create --resource-group pandas-benchmarks \
  --template-file scripts/pr_benchmarks/azure/setup.bicep \
  --parameters repositories='["pandas-dev/pandas"]' alertEmails='["<you@example.com>"]' \
  --query properties.outputs
```

Then on GitHub, under Settings:

1. **Environments:** create `azure-benchmarks`. Limit its deployment branches to `main`.
   Add the five outputs of the last command as environment **variables**. None of them
   is a secret.
2. **Secrets and variables > Actions > Variables:** add `PR_BENCHMARKS` with the value
   `on`. Change it to `off` to stop new runs. Then `/benchmark cancel` does not work
   either, so cancel runs on the Actions page. Machines that were left behind are then
   still deleted, which would end if you removed the variable.

The variable `MACHINE_SIZE` in the environment changes the machine from the default
`Standard_F8as_v7`. A new subscription may need a quota increase for its size.

A pull request that started long ago can fail to build, because its base is built with
the settings of that time. Merge `main` into it first.

GitHub runs comment workflows from the default branch, so `/benchmark` works only once
these files are on it.

## Cost

A run costs about as much as the machine does for its length: $0.55 an hour in December
2026. Timing 49 benchmarks takes about 16 minutes, or $0.15. The longest possible run
costs about $1.90. The machine has a whole processor core for each of its CPUs, so that
nothing else shares the core that is timed. The budget in `setup.bicep` sends mail and
does not stop anything. A machine that is left behind is deleted within about seven
hours.

The Azure credit of pandas pays for this. It ends on October 2, 2027, and Azure bills
everything after that, or after the credit is used up. `/benchmark` therefore refuses to
start a run after `LAST_DAY` in `check.py`. Change that date if there is new credit. To
stop earlier, set the repository variable `PR_BENCHMARKS` to `off`.

To remove everything, delete the resource group:
`az group delete --name pandas-benchmarks`.
