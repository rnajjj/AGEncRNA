param([switch]$VerifyAvailable)
$ErrorActionPreference = 'Stop'
$manifest = Get-Content -LiteralPath (Join-Path $PSScriptRoot 'parts.json') -Raw | ConvertFrom-Json
$missing = @()
$verified = 0
foreach ($part in $manifest.parts) {
    if ([IO.Path]::GetFileName($part.name) -ne $part.name) { throw 'Invalid part name' }
    $path = Join-Path $PSScriptRoot $part.name
    if (-not (Test-Path -LiteralPath $path -PathType Leaf)) { $missing += $part.name; continue }
    if ((Get-Item -LiteralPath $path).Length -ne $part.bytes) { throw "Wrong size: $($part.name)" }
    if ((Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash -ne $part.sha256) { throw "Hash mismatch: $($part.name)" }
    Write-Output "PASS: $($part.name)"
    $verified++
}
if ($VerifyAvailable) {
    if ($verified -eq 0) { throw 'No downloaded parts found' }
    if ($missing.Count) { Write-Output ('Not downloaded yet: ' + ($missing -join ', ')) }
    exit 0
}
if ($missing.Count) { throw ('Missing parts: ' + ($missing -join ', ')) }
if ([IO.Path]::GetFileName($manifest.archive) -ne $manifest.archive) { throw 'Invalid archive name' }
$target = Join-Path $PSScriptRoot $manifest.archive
$partial = $target + '.merging'
if ((Test-Path -LiteralPath $target) -or (Test-Path -LiteralPath $partial)) { throw 'Output already exists; refusing overwrite' }
$output = [IO.File]::Open($partial, [IO.FileMode]::CreateNew, [IO.FileAccess]::Write, [IO.FileShare]::None)
try {
    foreach ($part in $manifest.parts) {
        $inputStream = [IO.File]::OpenRead((Join-Path $PSScriptRoot $part.name))
        try { $inputStream.CopyTo($output, 1048576) } finally { $inputStream.Dispose() }
    }
} finally { $output.Dispose() }
if ((Get-Item -LiteralPath $partial).Length -ne $manifest.archive_bytes) { throw 'Merged archive size mismatch' }
if ((Get-FileHash -LiteralPath $partial -Algorithm SHA256).Hash -ne $manifest.archive_sha256) { throw 'Merged archive hash mismatch; original parts retained' }
[IO.File]::Move($partial, $target)
Write-Output "SUCCESS: $target"
Write-Output ('SHA256: ' + $manifest.archive_sha256)
