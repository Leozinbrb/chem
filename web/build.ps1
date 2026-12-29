# Compila o simulador para WebAssembly e junta tudo num arquivo só: web\dist\chem.html.
# Precisa do alvo uma vez: rustup target add wasm32-unknown-unknown
$ErrorActionPreference = 'Stop'
$root = Split-Path $PSScriptRoot -Parent
Push-Location $root
try {
    cargo build --release --package lab --target wasm32-unknown-unknown
    if ($LASTEXITCODE) { throw 'a compilação falhou' }
    $utf8 = New-Object Text.UTF8Encoding $false
    $read = { param($name) [IO.File]::ReadAllText((Join-Path $PSScriptRoot $name), $utf8) }
    $wasm = [IO.File]::ReadAllBytes((Join-Path $root 'target\wasm32-unknown-unknown\release\lab.wasm'))
    $js = ('engine.js', 'scene.js', 'app.js' | ForEach-Object { & $read $_ }) -join "`n"
    $page = & $read 'index.html'
    $page = $page.Replace('/*{{style.css}}*/', (& $read 'style.css'))
    $page = $page.Replace('{{scripts}}', $js).Replace('{{wasm}}', [Convert]::ToBase64String($wasm))
    $dist = Join-Path $PSScriptRoot 'dist'
    New-Item -ItemType Directory -Force $dist | Out-Null
    $out = Join-Path $dist 'chem.html'
    [IO.File]::WriteAllText($out, $page, $utf8)
    '{0}: {1:N0} KB ({2:N0} KB de WebAssembly)' -f $out, ($page.Length / 1KB), ($wasm.Length / 1KB)
}
finally { Pop-Location }
