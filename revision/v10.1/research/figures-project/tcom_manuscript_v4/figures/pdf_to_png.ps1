param(
    [Parameter(Mandatory=$true)][string]$PdfPath,
    [Parameter(Mandatory=$true)][string]$PngPath,
    [int]$Dpi = 300
)

Add-Type -AssemblyName System.Runtime.WindowsRuntime
$asTaskGeneric = ([System.WindowsRuntimeSystemExtensions].GetMethods() | Where-Object {
    $_.Name -eq 'AsTask' -and $_.GetParameters().Count -eq 1 -and
    $_.GetParameters()[0].ParameterType.Name -eq 'IAsyncOperation`1'
})[0]
$asTaskAction = ([System.WindowsRuntimeSystemExtensions].GetMethods() | Where-Object {
    $_.Name -eq 'AsTask' -and $_.GetParameters().Count -eq 1 -and
    $_.GetParameters()[0].ParameterType.Name -eq 'IAsyncAction'
})[0]

function Await-Op($op, $resultType) {
    $netTask = $asTaskGeneric.MakeGenericMethod($resultType).Invoke($null, @($op))
    $netTask.Wait()
    return $netTask.Result
}
function Await-Act($act) {
    $netTask = $asTaskAction.Invoke($null, @($act))
    $netTask.Wait()
}

$null = [Windows.Storage.StorageFile, Windows.Storage, ContentType=WindowsRuntime]
$null = [Windows.Data.Pdf.PdfDocument, Windows.Data.Pdf, ContentType=WindowsRuntime]
$null = [Windows.Data.Pdf.PdfPageRenderOptions, Windows.Data.Pdf, ContentType=WindowsRuntime]
$null = [Windows.Storage.Streams.InMemoryRandomAccessStream, Windows.Storage.Streams, ContentType=WindowsRuntime]
$null = [Windows.Graphics.Imaging.BitmapEncoder, Windows.Graphics.Imaging, ContentType=WindowsRuntime]
$null = [Windows.Storage.FileAccessMode, Windows.Storage, ContentType=WindowsRuntime]

$absPdf = (Resolve-Path $PdfPath).Path
$absPng = [System.IO.Path]::GetFullPath($PngPath)
$parent = [System.IO.Path]::GetDirectoryName($absPng)
if (-not (Test-Path $parent)) { New-Item -ItemType Directory -Path $parent -Force | Out-Null }

$fs = [System.IO.File]::OpenRead($absPdf)
$ras = [System.IO.WindowsRuntimeStreamExtensions]::AsRandomAccessStream($fs)
$pdf  = Await-Op ([Windows.Data.Pdf.PdfDocument]::LoadFromStreamAsync($ras)) ([Windows.Data.Pdf.PdfDocument])
$page = $pdf.GetPage(0)

# PDF points are 1/72 inch; WinRT page.Size is in DIPs (1/96 inch)
$scale = $Dpi / 96.0
$opts = New-Object Windows.Data.Pdf.PdfPageRenderOptions
$opts.DestinationWidth  = [uint32][Math]::Round($page.Size.Width * $scale)
$opts.DestinationHeight = [uint32][Math]::Round($page.Size.Height * $scale)
$opts.BackgroundColor   = [Windows.UI.Colors, Windows.UI, ContentType=WindowsRuntime]::White

$stream = New-Object Windows.Storage.Streams.InMemoryRandomAccessStream
Await-Act ($page.RenderToStreamAsync($stream, $opts))

$stream.Seek(0)
$reader = New-Object System.IO.BinaryReader([System.IO.WindowsRuntimeStreamExtensions]::AsStreamForRead($stream))
$bytes = $reader.ReadBytes([int]$stream.Size)
[System.IO.File]::WriteAllBytes($absPng, $bytes)
$reader.Close()
$stream.Dispose()
$page.Dispose()
$ras.Dispose()
$fs.Dispose()

Write-Host ("Rendered {0} -> {1} ({2}x{3} px @ {4} DPI)" -f $absPdf, $absPng, $opts.DestinationWidth, $opts.DestinationHeight, $Dpi)
