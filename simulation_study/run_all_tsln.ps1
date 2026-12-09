[CmdletBinding()]
param(
    [ValidateRange(1, 500)]
    [int]$Repetitions = 10,
    [ValidateSet('1I', '2I', '3I', '4I', '5I', '6I')]
    [string[]]$Scenario = @('1I', '2I', '3I', '4I', '5I', '6I'),
    [ValidateRange(1, 4)]
    [int]$Workers = 2,
    [string]$OutputDirectory
)

$ErrorActionPreference = 'Stop'
. "$PSScriptRoot/setup-r.ps1"
if (-not $OutputDirectory) {
    $OutputDirectory = Join-Path $PSScriptRoot "r_src/data/tsln-all-$Repetitions"
}
$root = (New-Item -Path $OutputDirectory -ItemType Directory -Force).FullName
$lock = [IO.File]::Open((Join-Path $root 'run.lock'), 'OpenOrCreate', 'ReadWrite', 'None')
$total = [Diagnostics.Stopwatch]::StartNew()
try {
    foreach ($id in $Scenario) {
        $timer = [Diagnostics.Stopwatch]::StartNew()
        $directory = (New-Item -Path (Join-Path $root $id) -ItemType Directory -Force).FullName
        $inputFile = Join-Path $directory "$id.rds"
        if (-not (Test-Path -LiteralPath $inputFile)) {
            & $Rscript "$PSScriptRoot/createData.R" $directory $Repetitions $id
            if ($LASTEXITCODE -ne 0) { throw "Could not generate surveys for $id." }
        }
        $results = Join-Path $directory 'results'
        $workerCount = [Math]::Min($Workers, $Repetitions)
        Write-Host "$id fitting with $workerCount survey workers. See logs in $directory"
        $processes = @()
        try {
            for ($worker = 1; $worker -le $workerCount; $worker++) {
                $arguments = '"{0}" "{1}" "{2}" {3} {4}' -f `
                    "$PSScriptRoot/r_src/run_tsln.R", $inputFile, $results, $worker, $workerCount
                $process = Start-Process -FilePath $Rscript -ArgumentList $arguments `
                    -RedirectStandardOutput (Join-Path $directory "worker-$worker.out.log") `
                    -RedirectStandardError (Join-Path $directory "worker-$worker.err.log") `
                    -WindowStyle Hidden -PassThru
                $processes += $process
                # Keep a process handle so Windows PowerShell can read its exit code.
                $null = $process.Handle
            }
        }
        finally {
            foreach ($process in $processes) { $process.WaitForExit() }
        }
        for ($worker = 1; $worker -le $processes.Count; $worker++) {
            if ($processes[$worker - 1].ExitCode -ne 0) {
                throw "$id worker $worker failed. See $directory\worker-$worker.err.log"
            }
        }
        $checkpoints = @(Get-ChildItem -LiteralPath $results -File -Filter 'survey-*.rds')
        if ($checkpoints.Count -ne $Repetitions) {
            throw "$id has $($checkpoints.Count) checkpoints. Expected $Repetitions."
        }
        & $Rscript "$PSScriptRoot/plot_tsln.R" $results
        if ($LASTEXITCODE -ne 0) { throw "Could not plot $id." }
        Write-Host ("{0} finished in {1:g}. Results in {2}" -f $id, $timer.Elapsed, $results)
    }
    Write-Host ("Finished in {0:g}. Results in {1}" -f $total.Elapsed, $root)
}
finally {
    $lock.Dispose()
}
