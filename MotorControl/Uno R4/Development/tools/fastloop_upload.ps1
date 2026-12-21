# Build and upload the FastLoop sketch through the bootloader (1200-baud touch + dfu-util).
$cli = "$env:USERPROFILE\arduino-cli\arduino-cli.exe"
$root = Split-Path $PSScriptRoot -Parent
$out = Join-Path $root 'Arduino\FastLoop\build'
& $cli compile -b arduino:renesas_uno:minima --output-dir $out (Join-Path $root 'Arduino\FastLoop') | Select-Object -Last 2
if ($LASTEXITCODE -ne 0) { throw 'compile failed' }
python (Join-Path $PSScriptRoot 'r4serial.py') COM3 --touch
Start-Sleep 2
$d = "$env:LOCALAPPDATA\Arduino15\packages\arduino\tools\dfu-util\0.11.0-arduino5\dfu-util.exe"
$p = Start-Process -FilePath $d -ArgumentList '--device', '0x2341:0x0069,:0x0369', '-D', "$out\FastLoop.ino.bin", '-a0', '-Q' `
    -NoNewWindow -PassThru -RedirectStandardOutput "$env:TEMP\dfu_out.txt" -RedirectStandardError "$env:TEMP\dfu_err.txt"
if (-not $p.WaitForExit(90000)) { Stop-Process -Id $p.Id -Force; throw 'dfu-util timeout' }
Get-Content "$env:TEMP\dfu_out.txt" -Tail 1
Start-Sleep 3
[System.IO.Ports.SerialPort]::GetPortNames()
