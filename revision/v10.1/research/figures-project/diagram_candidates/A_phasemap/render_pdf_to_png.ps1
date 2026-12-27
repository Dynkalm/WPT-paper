param(
    [Parameter(Mandatory=$true)][string]$PdfPath,
    [Parameter(Mandatory=$true)][string]$PngPath,
    [int]$Dpi = 300
)

$ErrorActionPreference = 'Stop'
Add-Type -AssemblyName System.Runtime.WindowsRuntime

$asTaskGeneric = ([System.WindowsRuntimeSystemExtensions].GetMethods() | Where-Object {
    $_.Name -eq 'AsTask' -and $_.GetParameters().Count -eq 1 -and $_.GetParameters()[0].ParameterType.Name -eq 'IAsyncOperation`1'
})[0]

$asTaskAction = ([System.WindowsRuntimeSystemExtensions].GetMethods() | Where-Object {
    $_.Name -eq 'AsTask' -and $_.GetParameters().Count -eq 1 -and $_.GetParameters()[0].ParameterType.Name -eq 'IAsyncAction'
})[0]

function Await-Op($WinRtTask, $ResultType) {
    $netTask = $asTaskGeneric.MakeGenericMethod($ResultType).Invoke($null, @($WinRtTask))
    return $netTask.GetAwaiter().GetResult()
}

function Await-Act($WinRtTask) {
    $netTask = $asTaskAction.Invoke($null, @($WinRtTask))
    $netTask.GetAwaiter().GetResult()
}

$null = [Windows.Data.Pdf.PdfDocument, Windows.Data.Pdf, ContentType=WindowsRuntime]
$null = [Windows.Data.Pdf.PdfPageRenderOptions, Windows.Data.Pdf, ContentType=WindowsRuntime]
$null = [Windows.Storage.Streams.InMemoryRandomAccessStream, Windows.Storage.Streams, ContentType=WindowsRuntime]
$null = [Windows.Storage.Streams.DataWriter, Windows.Storage.Streams, ContentType=WindowsRuntime]
$null = [Windows.Storage.Streams.DataReader, Windows.Storage.Streams, ContentType=WindowsRuntime]
$null = [Windows.UI.Colors, Windows.UI, ContentType=WindowsRuntime]

$absPdf = (Resolve-Path $PdfPath).Path
$absPng = [System.IO.Path]::GetFullPath($PngPath)
$parent = [System.IO.Path]::GetDirectoryName($absPng)
if (-not (Test-Path $parent)) { New-Item -ItemType Directory -Path $parent -Force | Out-Null }

$pdfBytes = [System.IO.File]::ReadAllBytes($absPdf)
$inStream = New-Object Windows.Storage.Streams.InMemoryRandomAccessStream
$writer = New-Object Windows.Storage.Streams.DataWriter($inStream.GetOutputStreamAt(0))
$writer.WriteBytes($pdfBytes)
$null = Await-Op ($writer.StoreAsync()) ([uint32])
$null = Await-Op ($writer.FlushAsync()) ([bool])
$writer.DetachStream() | Out-Null
$inStream.Seek(0)

$pdfDoc = Await-Op ([Windows.Data.Pdf.PdfDocument]::LoadFromStreamAsync($inStream)) ([Windows.Data.Pdf.PdfDocument])
$page = $pdfDoc.GetPage(0)

$wIn = $page.Size.Width / 96.0
$hIn = $page.Size.Height / 96.0

# Render once at nominal target, inspect exact PNG IHDR width, and calibrate if WinRT applies OS display scale
function Render-At($destW, $destH) {
    $opts = New-Object Windows.Data.Pdf.PdfPageRenderOptions
    $opts.DestinationWidth = [uint32]$destW
    $opts.DestinationHeight = [uint32]$destH
    $opts.BackgroundColor = [Windows.UI.Colors]::White
    $outStream = New-Object Windows.Storage.Streams.InMemoryRandomAccessStream
    $null = Await-Act ($page.RenderToStreamAsync($outStream, $opts))
    $reader = New-Object Windows.Storage.Streams.DataReader($outStream.GetInputStreamAt(0))
    $size = [uint32]$outStream.Size
    $null = Await-Op ($reader.LoadAsync($size)) ([uint32])
    $bytes = New-Object byte[] $size
    $reader.ReadBytes($bytes)
    $outStream.Dispose()
    return ,$bytes
}

$wantW = [int][Math]::Round($wIn * $Dpi)
$wantH = [int][Math]::Round($hIn * $Dpi)

$pngBytes = Render-At $wantW $wantH
# Read big-endian IHDR width/height at bytes 16..23
$gotW = ([int]$pngBytes[16] -shl 24) -bor ([int]$pngBytes[17] -shl 16) -bor ([int]$pngBytes[18] -shl 8) -bor [int]$pngBytes[19]
$gotH = ([int]$pngBytes[20] -shl 24) -bor ([int]$pngBytes[21] -shl 16) -bor ([int]$pngBytes[22] -shl 8) -bor [int]$pngBytes[23]

if ([Math]::Abs($gotW - $wantW) -gt 4) {
    $osScale = $gotW / [double]$wantW
    $adjW = [int][Math]::Round($wantW / $osScale)
    $adjH = [int][Math]::Round($wantH / $osScale)
    $pngBytes = Render-At $adjW $adjH
    $gotW = ([int]$pngBytes[16] -shl 24) -bor ([int]$pngBytes[17] -shl 16) -bor ([int]$pngBytes[18] -shl 8) -bor [int]$pngBytes[19]
    $gotH = ([int]$pngBytes[20] -shl 24) -bor ([int]$pngBytes[21] -shl 16) -bor ([int]$pngBytes[22] -shl 8) -bor [int]$pngBytes[23]
}

[System.IO.File]::WriteAllBytes($absPng, $pngBytes)
$page.Dispose()
$inStream.Dispose()
Write-Output ("Rendered {0} ({1}x{2} px; PDF {3:F2}x{4:F2} in; effective {5:F0} DPI)" -f $absPng, $gotW, $gotH, $wIn, $hIn, ($gotW / $wIn))
