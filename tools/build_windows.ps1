param([string]$BuildDir = "build_windows", [int]$Jobs = 8)
$ErrorActionPreference = 'Stop'
function Invoke-BuildTool {
    param([string]$Program, [string[]]$Options)
    & $Program @Options
    if ($LASTEXITCODE -ne 0) { throw "$Program failed with code $LASTEXITCODE" }
}

Push-Location (Split-Path $PSScriptRoot -Parent)
$oldPath, $oldCC, $oldCXX = $env:Path, $env:CC, $env:CXX
try {
    $build = [IO.Path]::GetFullPath((Join-Path (Get-Location) $BuildDir))
    $zig = python -c "import pathlib,ziglang; print(pathlib.Path(ziglang.__file__).parent)"
    if ($LASTEXITCODE) { throw "Install ziglang 0.13.0 first (docs/BUILDING.md)." }
    $shim = Join-Path $build 'toolchain'
    New-Item -ItemType Directory -Force -Path $shim | Out-Null
    Set-Content "$shim/ar.cmd" '@zig ar %*' -Encoding ASCII
    Set-Content "$shim/ranlib.cmd" '@zig ranlib %*' -Encoding ASCII
    $env:Path = "$zig;$shim;$oldPath"
    $env:CC = 'zig cc'
    $env:CXX = 'zig c++'
    $flags = '-Ufseeko -Uftello -D__USE_MINGW_ANSI_STDIO=0'
    Invoke-BuildTool cmake @(
        '-S', '.', '-B', $build, '-G', 'Ninja', '-DCMAKE_BUILD_TYPE=Release',
        '-DBUILD_HEADLESS=ON', "-DCMAKE_C_FLAGS=-Wno-incompatible-pointer-types $flags",
        "-DCMAKE_CXX_FLAGS=$flags", '-DCMAKE_TRY_COMPILE_TARGET_TYPE=STATIC_LIBRARY',
        "-DCMAKE_AR=$shim/ar.cmd", "-DCMAKE_RANLIB=$shim/ranlib.cmd",
        '-DCMAKE_C_FLAGS_RELEASE=-O2 -DNDEBUG', '-DCMAKE_CXX_FLAGS_RELEASE=-O2 -DNDEBUG',
        '-DCMAKE_HAVE_LIBC_PTHREAD=1'
    )
    $targets = python -c "from tools.package_windows import TOOLS; print(' '.join(TOOLS))"
    if ($LASTEXITCODE) { throw 'Unable to read the tool list' }
    Invoke-BuildTool ninja (@('-C', $build, '-j', "$Jobs") + $targets.Split(' '))
    Invoke-BuildTool python @(
        '-m', 'PyInstaller', '--noconfirm', '--onedir', '--noupx', '--name', 'eigcm',
        '--distpath', "$build/dist", '--workpath', "$build/freeze", '--specpath',
        $build, 'eigcm_scheduler.py'
    )
    Invoke-BuildTool python @('tools/package_windows.py', $build, "$build/EIGCM-Windows-x64.zip")
} finally {
    $env:Path, $env:CC, $env:CXX = $oldPath, $oldCC, $oldCXX
    Pop-Location
}
