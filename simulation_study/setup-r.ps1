$Rscript = (Get-Command Rscript.exe -CommandType Application -ErrorAction SilentlyContinue |
    Select-Object -First 1 -ExpandProperty Source)

if (-not $Rscript) {
    $Rscript = 'C:/Program Files/R/R-4.6.2/bin/Rscript.exe'
}
if (-not (Test-Path -LiteralPath $Rscript -PathType Leaf)) {
    throw 'Rscript.exe could not be found. Add it to PATH or update the fallback path in setup-r.ps1.'
}

$env:R_MAKEVARS_USER = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot 'Makevars.win')).Path
