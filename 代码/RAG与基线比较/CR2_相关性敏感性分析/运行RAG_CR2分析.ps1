param(
    [string]$Rscript = "C:\Program Files\R\R-4.4.2\bin\Rscript.exe"
)

$ErrorActionPreference = "Stop"
$scriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$sourceDir = Split-Path -Parent $scriptDir
$inputFile = Join-Path $sourceDir "轨道D.xlsx"
$analysisScript = Join-Path $scriptDir "RAG_CR2_rho_analysis.R"

if (-not (Test-Path -LiteralPath $inputFile)) {
    throw "Input workbook not found: $inputFile"
}
if (-not (Test-Path -LiteralPath $analysisScript)) {
    throw "R analysis script not found: $analysisScript"
}
if (-not (Test-Path -LiteralPath $Rscript)) {
    throw "Rscript not found: $Rscript"
}

# R on this Windows installation starts under a non-UTF-8 locale.
# Use an ASCII-only temporary working path, then copy outputs back.
$tempRoot = Join-Path $env:TEMP "rag_cr2_analysis"
$tempInput = Join-Path $tempRoot "trackD.xlsx"
$tempScript = Join-Path $tempRoot "analysis.R"
$tempOutput = Join-Path $tempRoot "output"

New-Item -ItemType Directory -Path $tempRoot -Force | Out-Null
New-Item -ItemType Directory -Path $tempOutput -Force | Out-Null
Copy-Item -LiteralPath $inputFile -Destination $tempInput -Force
Copy-Item -LiteralPath $analysisScript -Destination $tempScript -Force

& $Rscript --vanilla $tempScript $tempInput $tempOutput
if ($LASTEXITCODE -ne 0) {
    throw "R analysis failed with exit code $LASTEXITCODE"
}

Get-ChildItem -LiteralPath $tempOutput -File | ForEach-Object {
    Copy-Item -LiteralPath $_.FullName -Destination (Join-Path $scriptDir $_.Name) -Force
}

Write-Host "Analysis completed. Results saved in: $scriptDir"
